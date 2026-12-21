"""Three attitude estimators on the same samples, so the difference between them is a number.

`gyro_only` integrates the rate and nothing else: it is the baseline every filter is judged against,
and it is the one that shows what a bias costs. `complementary` blends the integrated rate with the
tilt the accelerometer reports, with a single time constant. `mahony` is the same idea as a nonlinear
observer: the accelerometer's disagreement with the predicted gravity gives an error vector, and that
error both nudges the attitude (proportional) and is integrated into the rate (integral), which is the
part that estimates the gyro's bias instead of only fighting it.

Every estimator returns the attitude at every sample and the error against the trajectory's own
closed form, in degrees.
"""

from __future__ import annotations

import math

from . import motion, quat


def _gravity_from(q):
    return motion.gravity_body(q)


def _error_axis(q, accel, field=None):
    """The rotation that would bring the predicted gravity onto the measured one, as an axis-angle.

    With ``field`` given, the prediction is that reference field rotated into the body frame instead
    of gravity, which is what a magnetometer's correction needs.
    """
    pred = _gravity_from(q) if field is None else motion.field_body(q, field)
    pn = math.sqrt(sum(c * c for c in pred))
    an = math.sqrt(sum(c * c for c in accel))
    if pn == 0.0 or an == 0.0:
        return (0.0, 0.0, 0.0)
    p = tuple(c / pn for c in pred)
    a = tuple(c / an for c in accel)
    # measured crossed into predicted: zero when they agree, and the sign that turns the estimate
    # towards the measurement when it is added to the body rate (checked in the tests, not assumed)
    return (a[1] * p[2] - a[2] * p[1], a[2] * p[0] - a[0] * p[2], a[0] * p[1] - a[1] * p[0])


def _dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _horizontal(v, up):
    d = _dot(v, up)
    return tuple(v[i] - d * up[i] for i in range(3))


def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return (0.0, 0.0, 0.0) if n == 0.0 else tuple(c / n for c in v)


def run(samples, kind="complementary", tau_s=1.0, kp=1.0, ki=0.05, use_accel=True,
        tau_mag_s=2.0, field_ref=motion.EARTH_FIELD_UT, mag_sign=-1.0, keep_bias=False,
        accel_gate=None):
    """Filter one sample stream. Returns the error at every sample, degrees."""
    rows = samples["rows"]
    dt = samples["dt"]
    # ``accel_gate`` is the magnitude gate a real estimator uses: the accelerometer's correction is
    # only believed when its own magnitude is within this many m/s^2 of g, because a specific force
    # that is not g is not gravity and the tilt it implies is not the platform's. The gyro carries the
    # attitude while the gate is shut, which is the whole trade: a bias error becomes a drift error.
    g_mps2 = 9.80665
    gate_fired = 0
    q = quat.from_euler(0.0, 0.0, 0.0)
    # seed the estimate from the first accelerometer sample, which is what a real estimator does
    if use_accel:
        q = _tilt_from_accel(rows[0]["accel"])
    bias = [0.0, 0.0, 0.0]
    errs = []
    bias_trace = []
    for r in rows:
        step_dt = r.get("dt", dt)
        w = list(r["gyro"])
        believes_accel = True
        if accel_gate is not None:
            a = r["accel"]
            believes_accel = abs(math.sqrt(_dot(a, a)) - g_mps2) <= accel_gate
            if not believes_accel:
                gate_fired += 1
        if kind == "mag":
            # the accelerometer levels the estimate, the magnetometer only turns it. The heading is
            # the angle between the two fields' horizontal parts, measured about the body's own up
            # axis, so a field with a large vertical component cannot pull the tilt the accelerometer
            # has already set - which a plain cross product of the whole vectors would.
            e_acc = _error_axis(q, r["accel"]) if believes_accel else (0.0, 0.0, 0.0)
            up = _unit(_gravity_from(q))
            p = motion.field_body(q, field_ref)
            mp = _horizontal(p, up)
            mm = _horizontal(r["mag"], up)
            cr = _cross(mp, mm)
            mag_cr = math.sqrt(_dot(cr, cr))
            yaw_err = math.atan2(mag_cr, _dot(mp, mm))
            if _dot(cr, up) < 0.0:
                yaw_err = -yaw_err
            k_acc = 1.0 / max(tau_s, 1e-9)
            k_mag = mag_sign / max(tau_mag_s, 1e-9)
            w = [w[i] + k_acc * e_acc[i] + k_mag * yaw_err * up[i] for i in range(3)]
        elif use_accel and believes_accel and kind in ("complementary", "mahony"):
            e = _error_axis(q, r["accel"])
            if kind == "complementary":
                # one time constant: the accelerometer pulls the tilt back with gain 1/tau
                k = 1.0 / max(tau_s, 1e-9)
                w = [w[i] + k * e[i] for i in range(3)]
            else:
                for i in range(3):
                    bias[i] -= ki * e[i] * step_dt
                    w[i] = w[i] - bias[i] + kp * e[i]
        q = quat.integrate_body_rate(q, w, step_dt)
        errs.append(quat.angle_between_deg(q, r["q"]))
        if keep_bias:
            bias_trace.append(tuple(bias))
    if keep_bias:
        return {"errs": errs, "bias": bias_trace, "dt": dt, "gate_fired": gate_fired}
    return errs


def _tilt_from_accel(accel):
    """The attitude that gravity alone is consistent with: pitch and roll, yaw taken as zero."""
    ax, ay, az = accel
    norm = math.sqrt(ax * ax + ay * ay + az * az)
    if norm == 0.0:
        return quat.identity()
    ax, ay, az = ax / norm, ay / norm, az / norm
    roll = math.atan2(ay, az)
    pitch = math.atan2(-ax, math.sqrt(ay * ay + az * az))
    return quat.from_euler(0.0, pitch, roll)


def summarise(errs):
    n = len(errs)
    mean = sum(errs) / n
    rms = math.sqrt(sum(e * e for e in errs) / n)
    return {"samples": n, "mean_deg": mean, "rms_deg": rms, "max_deg": max(errs),
            "final_deg": errs[-1]}
