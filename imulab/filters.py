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


def _error_axis(q, accel):
    """The rotation that would bring the predicted gravity onto the measured one, as an axis-angle."""
    pred = _gravity_from(q)
    pn = math.sqrt(sum(c * c for c in pred))
    an = math.sqrt(sum(c * c for c in accel))
    if pn == 0.0 or an == 0.0:
        return (0.0, 0.0, 0.0)
    p = tuple(c / pn for c in pred)
    a = tuple(c / an for c in accel)
    # measured crossed into predicted: zero when they agree, and the sign that turns the estimate
    # towards the measurement when it is added to the body rate (checked in the tests, not assumed)
    return (a[1] * p[2] - a[2] * p[1], a[2] * p[0] - a[0] * p[2], a[0] * p[1] - a[1] * p[0])


def run(samples, kind="complementary", tau_s=1.0, kp=1.0, ki=0.05, use_accel=True):
    """Filter one sample stream. Returns the error at every sample, degrees."""
    rows = samples["rows"]
    dt = samples["dt"]
    q = quat.from_euler(0.0, 0.0, 0.0)
    # seed the estimate from the first accelerometer sample, which is what a real estimator does
    if use_accel:
        q = _tilt_from_accel(rows[0]["accel"])
    bias = [0.0, 0.0, 0.0]
    errs = []
    for r in rows:
        w = list(r["gyro"])
        if use_accel and kind in ("complementary", "mahony"):
            e = _error_axis(q, r["accel"])
            if kind == "complementary":
                # one time constant: the accelerometer pulls the tilt back with gain 1/tau
                k = 1.0 / max(tau_s, 1e-9)
                w = [w[i] + k * e[i] for i in range(3)]
            else:
                for i in range(3):
                    bias[i] -= ki * e[i] * dt
                    w[i] = w[i] - bias[i] + kp * e[i]
        q = quat.integrate_body_rate(q, w, dt)
        errs.append(quat.angle_between_deg(q, r["q"]))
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
