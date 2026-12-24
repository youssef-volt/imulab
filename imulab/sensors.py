"""The two sensors, with the imperfections the filters have to survive.

The gyro reports the body rate with a constant bias and white noise whose size is a density: a
noise density in deg/s/sqrt(Hz) is multiplied by 1/sqrt(dt) to give the per-sample standard
deviation. The accelerometer reports specific force with white noise in mg, and nothing else: no
scale factor, no misalignment, no vibration, which is the limit this package states. A scale factor
and a mounting misalignment are both priced now, and so is a clock wrong by a constant factor
(`clock_scale`); the vibration and the temperature are not.
"""

from __future__ import annotations

import math
import random

from . import motion, quat


def misalignment_matrix(angles_deg=(0.0, 0.0, 0.0)):
    """The rotation from body axes to sensor axes, as a 3x3 tuple of rows.

    A sensor block is bolted to a platform, and it is never bolted on straight. Three mounting angles
    describe it exactly: the block is rotated by ``Rz(rz) Ry(ry) Rx(rx)`` with respect to the body, so
    a vector in body axes is ``R v`` in the sensor's own axes. Every sensor on the block shares the
    matrix, which is what makes it different from a per-sensor error.
    """
    rx, ry, rz = (math.radians(a) for a in angles_deg)
    cx, sx, cy, sy, cz, sz = (math.cos(rx), math.sin(rx), math.cos(ry), math.sin(ry),
                              math.cos(rz), math.sin(rz))
    return (
        (cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx),
        (sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx),
        (-sy, cy * sx, cy * cx),
    )


def calibration_matrix(scale_pct: float = 0.0, skew_deg=(0.0, 0.0, 0.0)):
    """A gyro's 3x3 calibration: per-axis scale on the diagonal, cross-axis terms above it.

    A real triaxial gyro's axes are not orthogonal and do not have the same sensitivity, so the
    calibration that undoes it is a full upper-triangular matrix rather than one number. The diagonal
    is the per-axis scale, ``1 + scale_pct``, and the three entries above it are the tangents of the
    angles between the axes - which is what makes the matrix non-orthogonal rather than a rotation.
    """
    s = 1.0 + scale_pct
    a, b, c = (math.tan(math.radians(x)) for x in skew_deg)
    return ((s, a, b), (0.0, s, c), (0.0, 0.0, s))


def polar_parts(matrix):
    """Split a calibration into the rotation it contains and the stretch that is left.

    Any invertible matrix is ``R S`` with ``R`` a rotation and ``S`` symmetric positive-definite.
    The rotation is a mounting error: it turns the whole measurement and the attitude estimate with
    it, which the misalignment section already prices as costing nothing once the frame is chosen.
    The stretch is the part no rotation can absorb, and it is the part that costs.
    """
    import numpy as np
    m = np.array(matrix, dtype=float)
    u, sv, vt = np.linalg.svd(m)
    r = u @ vt
    if np.linalg.det(r) < 0.0:
        u[:, -1] *= -1.0
        r = u @ vt
    stretch = r.T @ m
    angle = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(r) - 1.0) / 2.0))))
    return {"rotation": tuple(tuple(float(x) for x in row) for row in r),
            "rotation_deg": angle,
            "stretch": tuple(tuple(float(x) for x in row) for row in stretch),
            "stretch_eigs": tuple(float(x) for x in np.linalg.eigvalsh(stretch)),
            "stretch_pct": tuple(float(100.0 * (x - 1.0)) for x in np.linalg.eigvalsh(stretch))}


def _apply(m, v):
    return tuple(m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2] for i in range(3))


def sample(traj, hz=200.0, gyro_bias_dps=(0.5, -0.3, 0.2), gyro_noise_dps_sqrt_hz=0.2,
           accel_noise_mg=3.0, seed=1, mag_noise_ut=0.5, hard_iron_ut=(0.0, 0.0, 0.0),
           gyro_bias_walk_dps_sqrt_s=0.0, gyro_scale_error_pct=0.0,
           misalignment_deg=(0.0, 0.0, 0.0), accel_delay_s=0.0, drop_prob=0.0,
           jitter_frac=0.0, accel_delay_jitter_s=0.0, gyro_calibration=None,
           misalignment_drift_dps=(0.0, 0.0, 0.0), jitter_correlated_frac=0.0,
           jitter_omega_ref_rad_s=None, clock_scale=1.0, stamp_lag_s=0.0):
    """Sample a trajectory into the two sensor streams a filter sees."""
    rng = random.Random(seed)
    # the magnetometer gets its own stream: sharing one would shift every gyro and accelerometer draw
    # after the first sample, which would change numbers this repository already publishes
    rng_mag = random.Random(seed * 7919 + 17)
    #: the drop decision gets its own stream too: drawing it from ``rng`` would shift every gyro and
    #: accelerometer draw after the first drop, which would change numbers this repository publishes
    rng_drop = random.Random(seed * 104729 + 7)
    #: and the jitter its own, for the same reason: a jittered clock that shared a stream would
    #: shift every draw after it and change numbers this repository already publishes
    rng_jitter = random.Random(seed * 15485863 + 3)
    #: the delay jitter gets its own stream as well, for the same reason: a varying delay that shared
    #: a stream would shift every draw after it and change numbers this repository already publishes
    rng_delay = random.Random(seed * 32452843 + 11)
    dt = 1.0 / hz
    n = int(round(traj["duration_s"] * hz)) + 1
    bias = list(math.radians(b) for b in gyro_bias_dps)
    #: a real gyro's bias is not a constant: it walks. The walk is a random walk whose steps scale
    #: with sqrt(dt), given as a density in deg/s per sqrt(second), and it is off by default so the
    #: sensor streams every other table in this repository was built from are untouched - including
    #: their random draws, which is why the extra gauss() calls only happen when the walk is on.
    walk_sigma = math.radians(gyro_bias_walk_dps_sqrt_s) * math.sqrt(dt)
    bias_trace = []
    gyro_sigma = math.radians(gyro_noise_dps_sqrt_hz) / math.sqrt(dt)
    accel_sigma = accel_noise_mg * 1e-3 * motion.G
    # a mounting error rotates every sensor on the block into the frame it is actually bolted in.
    # Zero is the identity and then nothing is multiplied, so the draws and the numbers every other
    # table here was built from are untouched.
    mount = misalignment_matrix(misalignment_deg)
    # a mounting angle that is not constant: the block is bolted to something that warms up and
    # creeps, so the angle it sits at is ``base + drift * t``. Zero drift leaves the mount matrix
    # computed once above, so every other table here is untouched, draws included.
    drift = tuple(misalignment_drift_dps)
    drifting = any(abs(a) > 0.0 for a in drift)
    square = any(abs(a) > 0.0 for a in misalignment_deg) or drifting
    #: a clock that wanders with the trajectory rather than uniformly: the interval stretches with
    #: the rotation rate, which is what a driver whose bus is busy with the motion does. It is
    #: normalised by the trajectory's own peak rate, so ``1.0`` means the interval doubles at the
    #: fastest point of the motion. Zero leaves every draw above untouched.
    correlated = float(jitter_correlated_frac)
    #: a clock wrong by a constant factor: every sample is tagged with an interval ``clock_scale``
    #: times the true one, which is what a filter reading its own clock sees when that clock runs
    #: fast or slow. The rate is right and the time base is not, so the integrated angle - and the
    #: bias and the noise integrated with it - is scaled by the same factor. It is priced on its own
    #: rather than on top of a clock that wanders, because the two faults together would be one
    #: number with two causes and neither could be read off the table.
    clock = float(clock_scale)
    if clock <= 0.0:
        raise ValueError("a clock scale must be positive")
    if clock != 1.0 and (drop_prob > 0.0 or jitter_frac > 0.0 or correlated > 0.0):
        raise ValueError("a clock wrong by a constant factor is priced on its own, not on top of a "
                         "clock that wanders or a sample that is dropped")
    if jitter_omega_ref_rad_s is None:
        _ts = [k / hz for k in range(n)]
        jitter_omega_ref_rad_s = max(math.sqrt(sum(c * c for c in traj["omega"](_t))) for _t in _ts) or 1.0
    w_prev = (0.0, 0.0, 0.0)
    rows = []
    t = 0.0
    for k in range(n):
        if correlated > 0.0 and k > 0:
            _wp = math.sqrt(sum(c * c for c in w_prev))
            t += dt * (1.0 + correlated * _wp / jitter_omega_ref_rad_s)
        elif jitter_frac > 0.0:
            # a real bus does not deliver on the nominal clock: the interval wanders, and the filter
            # is not told - it integrates every sample as if it were ``dt``. The rows carry no dt in
            # this mode, so the filter uses the nominal one, and the truth is sampled where the
            # sample actually fell. At zero this is ``k * dt`` exactly and every existing table is
            # untouched, draws included.
            if k > 0:
                t += dt * (1.0 + rng_jitter.uniform(-jitter_frac, jitter_frac))
        else:
            t = k * dt
        q = traj["attitude"](t)
        w = traj["omega"](t)
        w_prev = w
        if drifting:
            mount = misalignment_matrix(tuple(misalignment_deg[i] + drift[i] * t for i in range(3)))
        if walk_sigma > 0.0:
            bias = [b + walk_sigma * rng.gauss(0.0, 1.0) for b in bias]
            bias_trace.append(tuple(bias))
        # a scale factor error multiplies the rate, so it is invisible when the platform is still and
        # proportional to how fast it turns - the opposite of a bias, and the reason an integral
        # term cannot learn it away. Off at zero, and then the draws are exactly as they were.
        rate = w
        if gyro_calibration is not None:
            # a non-orthogonal calibration: the axes are not square to each other and do not have the
            # same sensitivity, so each reported rate is a mix of the three true ones
            rate = _apply(gyro_calibration, w)
        gyro = tuple(rate[i] * (1.0 + gyro_scale_error_pct) + bias[i] + rng.gauss(0.0, gyro_sigma)
                     for i in range(3))
        # a transport delay on the accelerometer alone: the gyro reports the rate now and the
        # accelerometer reports the gravity it saw ``accel_delay_s`` ago, which is what a filter
        # that reads the two on different buses sees. Zero is the same attitude and the same draws,
        # so every other table here is untouched.
        # the delay itself can wander: a bus with a queue delivers each sample a little earlier or
        # later than the last one. The mean is ``accel_delay_s`` and ``accel_delay_jitter_s`` is the
        # half-width of a uniform draw about it, from its own stream, so a zero half-width leaves the
        # delay - and every table here - exactly as it was.
        delay = accel_delay_s
        if accel_delay_jitter_s > 0.0:
            delay = max(0.0, accel_delay_s
                        + rng_delay.uniform(-accel_delay_jitter_s, accel_delay_jitter_s))
        if delay > 0.0:
            specific = motion.gravity_body(traj["attitude"](max(0.0, t - delay)))
        else:
            specific = motion.gravity_body(q)
        extra = traj.get("specific_force_extra_mps2")
        if extra is not None:
            # a moving platform: the accelerometer cannot tell this from gravity, which is the point
            add = quat.rotate(quat.conjugate(q), extra)
            specific = tuple(specific[i] + add[i] for i in range(3))
        acc = tuple(c + rng.gauss(0.0, accel_sigma) for c in specific)
        mag = tuple(c + hard_iron_ut[i] + rng_mag.gauss(0.0, mag_noise_ut)
                    for i, c in enumerate(motion.field_body(q)))
        if square:
            gyro = _apply(mount, gyro)
            acc = _apply(mount, acc)
            mag = _apply(mount, mag)
        if drop_prob > 0.0 and rows and rng_drop.random() < drop_prob:
            # a dropped sample: the driver reports the previous reading again and the elapsed time
            # it covers, which is what a filter with a sample counter but no new data sees. The row
            # carries its own dt so the integration is still the true elapsed time - what is stale is
            # the measurement, not the clock.
            prev = rows[-1]
            rows.append({"t": t, "q": q, "gyro": prev["gyro"], "accel": prev["accel"],
                         "mag": prev["mag"], "dt": t - prev["t"], "dropped": True})
            continue
        rows.append({"t": t, "q": q, "gyro": gyro, "accel": acc, "mag": mag})
    if clock != 1.0:
        #: the row carries the interval the filter is given, the same mechanism a dropped sample
        #: uses: the truth is sampled where it actually was, and what is wrong is the time the
        #: filter believes each sample covers. At one this key is not written at all, so every other
        #: table in this repository is built from rows that are exactly what they were.
        for row in rows:
            row["dt"] = dt * clock
    if stamp_lag_s:
        #: a timestamp with a lag of its own: every sample is stamped ``stamp_lag_s`` later than it
        #: was taken, and the measurements are untouched. The filter reads intervals, not stamps, and
        #: a lag shared by the whole stream leaves every interval exactly where it was - which is why
        #: this fault is priced as the one timing fault that costs nothing, and why the same lag on
        #: one sensor's data (``accel_delay_s``) costs a great deal. The rows keep their own ``t``
        #: otherwise, so no other table is touched.
        for row in rows:
            row["t"] = row["t"] + float(stamp_lag_s)
    out = {"hz": hz, "dt": dt, "rows": rows, "bias_dps": tuple(gyro_bias_dps)}
    if bias_trace:
        out["bias_trace_rad"] = bias_trace
    return out


#: the inclinations a compass is swept over, degrees: the equator, where the field is level, out to the
#: arctic, where it is nearly all vertical. The repository's own site is 60 degrees.
HEADING_DIPS_DEG = (0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 80.0)

#: the tilt errors a heading is asked about, degrees: what an accelerometer's own error leaves behind
HEADING_TILT_ERRORS_DEG = (0.5, 1.0, 2.0, 5.0)


def heading_tilt_rows(dips_deg=HEADING_DIPS_DEG, tilt_errors_deg=HEADING_TILT_ERRORS_DEG,
                      horizontal_ut=22.0, yaw_deg=30.0, pitch_deg=10.0):
    """How much of a tilt error a heading keeps, which the Limits say is not modelled.

    The magnetometer section takes its heading from the field's direction after the tilt estimate has
    turned the reading into the earth frame, so the heading inherits the tilt estimate's error - and
    how much of it depends on where the compass is. With the field at inclination ``I``, the vertical
    component is ``H sin I`` and the horizontal one ``H cos I``, so a tilt error of ``eps`` rotates
    ``H sin I eps`` of field into the horizontal plane and the heading moves by

        dpsi = eps * tan(I)

    which is a closed form and the whole point: at the equator the field is level, a tilt error turns
    the field about the vertical and leaves the heading alone; at 80 degrees the same tilt error is
    5.7 times the number a reader would guess from the tilt.

    This computes it from the same quaternion algebra the filter uses rather than from the formula:
    the true attitude is built, the field is rotated into the body, and the compass is then handed the
    attitude with a tilt error of ``eps`` about the axis perpendicular to the horizontal field - the
    worst axis, and the one a pitch error is. The heading is the angle of the resulting horizontal
    projection, and the error is measured against the true yaw.

    The control is the zero-inclination row: every tilt error there has to leave the heading at zero,
    because a field with no vertical component cannot leak one into the horizontal plane.
    """
    import math
    rows = []
    for dip in dips_deg:
        inc = math.radians(dip)
        field = (horizontal_ut * math.cos(inc), 0.0, horizontal_ut * math.sin(inc))
        q_true = quat.from_euler(math.radians(yaw_deg), math.radians(pitch_deg), 0.0)
        body = motion.field_body(q_true, field)
        for eps in tilt_errors_deg:
            #: the tilt error is applied in the earth frame, about the axis across the horizontal
            #: field, and then the compass reads the heading it would report
            q_wrong = quat.multiply(quat.from_axis_angle((1.0, 0.0, 0.0), math.radians(eps)), q_true)
            back = quat.rotate(q_wrong, body)
            #: the heading the compass reports is the azimuth of the field it thinks it has, and with
            #: the true attitude that is zero because the field is the reference - so the number that
            #: comes out of the wrong attitude is the heading error and nothing else
            err = math.degrees(math.atan2(back[1], back[0]))
            rows.append({"dip_deg": dip, "tilt_error_deg": eps, "heading_error_deg": err,
                         "closed_form_deg": -math.degrees(
                             math.atan(math.tan(inc) * math.sin(math.radians(eps))))})
    return rows


def heading_tilt_markdown(rows) -> str:
    import textwrap
    out = ["| the field's inclination | the tilt error | the heading it costs | tan(dip) x the tilt |",
           "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f deg | %.1f deg | %.2f deg | %.2f deg |" % (
            r["dip_deg"], r["tilt_error_deg"], r["heading_error_deg"], r["closed_form_deg"]))
    out.append("")
    by = {(r["dip_deg"], r["tilt_error_deg"]): r for r in rows}
    worst = max(r["dip_deg"] for r in rows)
    out.append(textwrap.fill(
        "The equator row is the control and it is zero to every decimal: with no vertical component "
        "there is nothing for a tilt error to leak into the horizontal plane, so a compass at the "
        "equator does not care how level it is. Every other row follows tan(dip) - at the repository's "
        "own 60 degree site a %.1f degree tilt error costs %.2f degrees of heading, and at %.0f degrees "
        "it costs %.2f, which is %.1f times the tilt error itself. The closed form is within %.3f "
        "degrees of the simulation at every row, because it is the same rotation written down twice."
        % (2.0, abs(by[(60.0, 2.0)]["heading_error_deg"]), worst,
           abs(by[(worst, 2.0)]["heading_error_deg"]),
           abs(by[(worst, 2.0)]["heading_error_deg"]) / 2.0,
           max(abs(r["heading_error_deg"] - r["closed_form_deg"]) for r in rows)), width=92))
    out.append("")
    out.append(textwrap.fill(
        "What it changes: a heading error quoted without an inclination is not a number. The tilt "
        "estimate this repository's filters reach is 1.06 degrees with a magnetometer and 2.60 "
        "without, and at 60 degrees of dip those are 1.8 and 4.5 degrees of heading - so the "
        "accelerometer's tilt error is multiplied by the site before it reaches the compass, and a "
        "site at 80 degrees is where that matters.", width=92))
    return "\n".join(out)


#: soft-iron distortions the calibration is tested against: a symmetric gain matrix, unitless. A real
#: one comes from what is bolted near the magnetometer, and it is not a number a datasheet gives.
SOFT_IRON_CASES = (
    ("none", (1.0, 1.0, 1.0)),
    ("5% on one axis", (1.05, 1.0, 1.0)),
    ("5% the other way", (1.05, 0.95, 1.0)),
    ("10% and a skew", (1.10, 0.95, 1.0)),
)


def calibrate_ellipsoid(samples):
    """Fit the ellipsoid a magnetometer traces and return the transform that makes it a sphere.

    A magnetometer in a rotating field traces a sphere; a hard-iron offset moves the sphere and a
    soft-iron gain makes it an ellipsoid. Both are the same object: the quadric
    ``m' M m + 2 v' m = 1``, which is linear in its nine coefficients and therefore a least-squares
    fit rather than a search. The centre is ``-M^-1 v``, and the correction that turns the ellipsoid
    back into a unit sphere is ``sqrt(k) M^(1/2)`` about that centre.

    Returns ``(offset, matrix)``: subtract the offset, multiply by the matrix, and the field has unit
    magnitude in every direction - which is all a filter needs, since it only uses the direction.
    """
    import numpy as np
    m = np.asarray(samples, dtype=float)
    if m.shape[0] < 9:
        raise ValueError("an ellipsoid fit needs at least nine samples")
    x, y, z = m[:, 0], m[:, 1], m[:, 2]
    design = np.stack([x * x, y * y, z * z, 2.0 * x * y, 2.0 * x * z, 2.0 * y * z,
                       2.0 * x, 2.0 * y, 2.0 * z], axis=1)
    coef, *_ = np.linalg.lstsq(design, np.ones(len(m)), rcond=None)
    mtx = np.array([[coef[0], coef[3], coef[4]],
                    [coef[3], coef[1], coef[5]],
                    [coef[4], coef[5], coef[2]]])
    vec = np.array(coef[6:9])
    offset = -np.linalg.solve(mtx, vec)
    k = 1.0 + float(offset @ mtx @ offset)
    vals, vecs = np.linalg.eigh(mtx)
    if np.any(vals <= 0.0):
        raise ValueError("the fit is not an ellipsoid")
    root = vecs @ np.diag(np.sqrt(vals)) @ vecs.T
    return offset, math.sqrt(k) * root


def soft_iron_rows(cases=SOFT_IRON_CASES, hard_iron_ut=(10.0, -4.0, 6.0), mag_noise_ut=0.5,
                   seed=3, duration_s=20.0, hz=200.0):
    """How far the field's direction is off, before and after an ellipsoid calibration.

    The Limits say the magnetometer section does not calibrate the hard-iron offset, does not model
    soft iron, and is handed its reference rather than estimating it. This fits both from the data:
    the platform tumbles, the samples trace an ellipsoid, and the fit turns it back into a sphere.
    What is measured is the angle between the direction the magnetometer reports and the direction
    the field actually had in the body frame, which is the quantity a heading estimate uses.
    """
    import numpy as np
    traj = motion.tumble(duration_s=duration_s)
    rows = []
    for name, gain in cases:
        g = np.diag(np.asarray(gain, dtype=float))
        raw, truth = [], []
        for row in sample(traj, hz=hz, mag_noise_ut=mag_noise_ut, hard_iron_ut=(0.0, 0.0, 0.0),
                          seed=seed)["rows"]:
            q = row["q"]
            true_body = np.asarray(motion.field_body(q), dtype=float)
            measured = g @ true_body + np.asarray(hard_iron_ut, dtype=float)
            raw.append(measured)
            truth.append(true_body)
        raw = np.asarray(raw)
        truth = np.asarray(truth)
        offset, mtx = calibrate_ellipsoid(raw)
        fixed = (raw - offset) @ mtx.T

        def angle_deg(a, b):
            a = a / np.linalg.norm(a, axis=1)[:, None]
            b = b / np.linalg.norm(b, axis=1)[:, None]
            return np.degrees(np.arccos(np.clip((a * b).sum(axis=1), -1.0, 1.0)))

        before = angle_deg(raw, truth)
        after = angle_deg(fixed, truth)
        rows.append({"case": name, "gain": tuple(float(v) for v in gain),
                     "median_before_deg": float(np.median(before)),
                     "max_before_deg": float(before.max()),
                     "median_after_deg": float(np.median(after)),
                     "max_after_deg": float(after.max()),
                     "offset_ut": tuple(float(v) for v in offset),
                     "soft_iron_estimate": tuple(float(v) for v in np.diag(mtx))})
    return rows


def soft_iron_markdown(rows) -> str:
    out = ["| distortion | median direction error, raw | worst | after the fit | worst |",
           "| --- | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %s | %.1f deg | %.1f deg | %.2f deg | %.2f deg |" % (
            r["case"], r["median_before_deg"], r["max_before_deg"],
            r["median_after_deg"], r["max_after_deg"]))
    return "\n".join(out)


#: the rotations a calibration is taken over. A tumble covers the sphere; a yaw-only twist traces a
#: flat circle, which is what a hand-held calibration on a desk actually is.
ROTATION_CASES = (
    ("a tumble", lambda: motion.tumble(amplitude_rad=0.4, duration_s=20.0)),
    ("a small tumble, 0.05 rad", lambda: motion.tumble(amplitude_rad=0.05, duration_s=20.0)),
    ("yaw only, the desk test", lambda: motion.yaw_sweep()),
)


def soft_iron_rotation_rows(cases=ROTATION_CASES, hard_iron_ut=(10.0, -4.0, 6.0),
                            gain=(1.10, 0.95, 1.0), mag_noise_ut=0.5, seed=3, hz=200.0):
    """What the rotation the calibration was taken over decides, which is the whole of it.

    The ellipsoid has nine coefficients and a rotation decides which of them the data can see. A yaw
    traces a circle: the samples constrain a circle's centre and radius and say nothing about the
    third direction, so the fit is free to put an ellipsoid through them that is wrong everywhere
    else - and the correction built on it is worse than the raw field it was meant to fix.
    """
    import numpy as np
    rows = []
    for name, build in cases:
        traj = build()
        g = np.diag(np.asarray(gain, dtype=float))
        raw, truth = [], []
        for row in sample(traj, hz=hz, mag_noise_ut=mag_noise_ut, hard_iron_ut=(0.0, 0.0, 0.0),
                          seed=seed)["rows"]:
            true_body = np.asarray(motion.field_body(row["q"]), dtype=float)
            raw.append(g @ true_body + np.asarray(hard_iron_ut, dtype=float))
            truth.append(true_body)
        raw = np.asarray(raw)
        truth = np.asarray(truth)
        offset, mtx = calibrate_ellipsoid(raw)
        fixed = (raw - offset) @ mtx.T

        def angle_deg(a, b):
            a = a / np.linalg.norm(a, axis=1)[:, None]
            b = b / np.linalg.norm(b, axis=1)[:, None]
            return np.degrees(np.arccos(np.clip((a * b).sum(axis=1), -1.0, 1.0)))

        before = angle_deg(raw, truth)
        after = angle_deg(fixed, truth)
        rows.append({"rotation": name,
                     "median_before_deg": float(np.median(before)),
                     "median_after_deg": float(np.median(after)),
                     "offset_error_ut": float(np.linalg.norm(offset - np.asarray(hard_iron_ut)))})
    return rows


def soft_iron_rotation_markdown(rows) -> str:
    out = ["| rotation the calibration saw | median error, raw | after the fit | hard-iron offset it found |",
           "| --- | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %s | %.1f deg | %.2f deg | %.1f uT off |" % (
            r["rotation"], r["median_before_deg"], r["median_after_deg"], r["offset_error_ut"]))
    return "\n".join(out)


#: the field's magnitude the disturbance detector compares against, uT - a supplied reference, which
#: is the point of the section: a detector is only as good as the number it was handed
FIELD_REFERENCE_UT = 50.0

#: how far the measured magnitude may sit from the reference before the reading is called disturbed
DETECTOR_THRESHOLDS = (0.03, 0.05, 0.10)

#: the reference's own error, and the distortion a real field might carry, both as fractions
REFERENCE_ERRORS = (0.0, 0.02, 0.05, 0.10)
FIELD_DISTORTIONS = (-0.20, -0.10, -0.05, 0.0, 0.05, 0.10, 0.20)


def detector_ratio(distortion: float, reference_error: float) -> float:
    """What a magnitude detector reads when the field is distorted and the reference is wrong.

    The field is ``(1 + distortion)`` of the true one and the reference is ``(1 + reference_error)`` of
    it, so the ratio the detector forms is ``(1 + k) / (1 + r) - 1``. Written out because it is the
    whole section: the reference's error does not multiply the detector's reading, it *shifts* it, and
    a distortion equal to the reference error reads as no distortion at all.
    """
    if distortion <= -1.0 or reference_error <= -1.0:
        raise ValueError("a field cannot be all of nothing")
    return (1.0 + distortion) / (1.0 + reference_error) - 1.0


def detector_flags(distortion: float, reference_error: float, threshold: float) -> bool:
    """Whether a detector with that threshold calls the reading disturbed."""
    if threshold <= 0.0:
        raise ValueError("a threshold is positive")
    #: inclusive: a detector that flags at its threshold makes the blind band the open interval the
    #: table prints, and a reading exactly on the threshold is not a place to hang a claim
    return abs(detector_ratio(distortion, reference_error)) >= threshold


def reference_error_rows(distortions=FIELD_DISTORTIONS, reference_errors=REFERENCE_ERRORS,
                         threshold: float = 0.05) -> list:
    """The detector's blind band, one row per reference error.

    The band is where a real distortion goes unflagged: ``r - t < k < r + t``. At a correct reference
    it is the threshold, as designed; a reference that is ``r`` high moves the whole band by ``r``, so
    a distortion on the reference's side of the truth is invisible and the same distortion against it
    is not.
    """
    rows = []
    for r in reference_errors:
        missed = [k for k in distortions if not detector_flags(k, r, threshold)]
        rows.append({"reference_error": r, "threshold": threshold,
                     "band_low": r - threshold, "band_high": r + threshold,
                     "missed": missed,
                     "missed_pct": [100.0 * k for k in missed],
                     "reads_clean_at": r})
    return rows


def reference_error_markdown(rows) -> str:
    import textwrap
    out = ["| reference error | the detector's blind band | real distortions it calls clean |",
           "| ---: | ---: | --- |"]
    for r in rows:
        band = "%.0f%% to %.0f%%" % (100.0 * r["band_low"], 100.0 * r["band_high"])
        missed = ", ".join("%+.0f%%" % v for v in r["missed_pct"]) or "none"
        out.append("| %.0f%% | %s | %s |" % (100.0 * r["reference_error"], band, missed))
    out.append("")
    worst = rows[-1]
    out.append(textwrap.fill(
        "The reference's error does not scale the detector's reading, it shifts it: the blind band is "
        "the threshold moved by the reference's own error, %.0f%% to %.0f%% at a %.0f%% reference with "
        "a %.0f%% threshold. The sharp case is the middle of that band - a field distorted by exactly "
        "the reference's error reads as perfect, because the two errors cancel in the ratio. So a "
        "detector built on a supplied magnitude cannot see a distortion of the size that magnitude is "
        "wrong by, and a reference quoted to two figures is a detector quoted to two figures."
        % (100.0 * worst["band_low"], 100.0 * worst["band_high"],
           100.0 * worst["reference_error"], 100.0 * worst["threshold"]), width=92))
    return "\n".join(out)


#: how far a reference's direction can be wrong, degrees - a declination taken from a model for the
#: wrong place or the wrong year, and the two tilts and inclinations it has to be checked against
DECLINATION_ERRORS_DEG = (1.0, 5.0, 15.0)
DECLINATION_TILTS_DEG = (0.0, 10.0, 30.0)
DECLINATION_DIPS_DEG = (0.0, 60.0)


def declination_rows(errors_deg=DECLINATION_ERRORS_DEG, tilts_deg=DECLINATION_TILTS_DEG,
                     dips_deg=DECLINATION_DIPS_DEG, horizontal_ut: float = 22.0,
                     yaw_deg: float = 30.0) -> list:
    """What a wrong reference direction costs a heading, at every tilt and inclination.

    A declination error is a rotation about the vertical, and that is the whole of it: the field's
    magnitude and its inclination are unchanged, so nothing the magnetometer can measure about itself
    moves, and every heading is offset by the same angle. The table is therefore constant in the tilt
    and the dip - which is the opposite of what a constant row means everywhere else in this file. The
    tilt error's heading cost is ``eps tan(I)`` and depends on where the compass is; this one does not
    depend on anything, and that is the difference between a reference that is rotated and an attitude
    that is wrong.

    The check is that it holds to the last bit at every tilt and every dip: if a rotation about the
    vertical produced anything else, it would not be a rotation about the vertical.
    """
    rows = []
    for dip in dips_deg:
        inc = math.radians(dip)
        for tilt in tilts_deg:
            q_true = quat.from_euler(math.radians(yaw_deg), math.radians(tilt), 0.0)
            for err in errors_deg:
                #: the field the compass sees is the true one rotated by the error about the vertical
                rot = math.radians(err)
                field = (horizontal_ut * math.cos(inc) * math.cos(rot),
                         horizontal_ut * math.cos(inc) * math.sin(rot),
                         horizontal_ut * math.sin(inc))
                body = motion.field_body(q_true, field)
                back = quat.rotate(q_true, body)
                heading = math.degrees(math.atan2(back[1], back[0]))
                rows.append({"dip_deg": dip, "tilt_deg": tilt, "declination_error_deg": err,
                             "heading_error_deg": heading,
                             "magnitude_ut": math.sqrt(sum(c * c for c in back)),
                             "dip_seen_deg": math.degrees(
                                 math.asin(back[2] / math.sqrt(sum(c * c for c in back))))})
    return rows


def declination_markdown(rows) -> str:
    import textwrap
    errors = sorted({r["declination_error_deg"] for r in rows})
    pairs = sorted({(r["dip_deg"], r["tilt_deg"]) for r in rows})
    by = {(r["dip_deg"], r["tilt_deg"], r["declination_error_deg"]): r for r in rows}
    out = ["| the field's inclination | the tilt | " + " | ".join("%.0f deg" % e for e in errors) + " |",
           "| ---: | ---: | " + " | ".join("---:" for _ in errors) + " |"]
    for dip, tilt in pairs:
        cells = ["%.3f deg" % by[(dip, tilt, e)]["heading_error_deg"] for e in errors]
        out.append("| %.0f deg | %.0f deg | " % (dip, tilt) + " | ".join(cells) + " |")
    out.append("")
    spread = max(max(r["heading_error_deg"] for r in rows if r["declination_error_deg"] == e)
                 - min(r["heading_error_deg"] for r in rows if r["declination_error_deg"] == e)
                 for e in errors)
    magnitudes = {round(r["magnitude_ut"], 9) for r in rows}
    dip_err = max(abs(r["dip_seen_deg"] - r["dip_deg"]) for r in rows)
    out.append(textwrap.fill(
        "Every column is constant down the table, to the last bit: the error is the rotation and nothing "
        "else, so a one degree wrong reference is one degree of heading at the equator and at sixty "
        "degrees of inclination, level or tilted thirty degrees - the spread within a column is %.1e "
        "degrees. The field the compass sees keeps its magnitude (%.6f uT, one value across every row) "
        "and its inclination (within %.1e degrees of the one it was given), which is why no consistency "
        "test on the reading can find this: there is nothing in the reading to find. It is the opposite "
        "of the tilt error two sections above, whose heading cost is tan(dip) times the error and is "
        "zero at the equator - so a constant row here is the physics and not a broken control, and the "
        "way to catch a declination error is a known heading, not a cleverer filter." % (
            spread, magnitudes.pop(), dip_err), width=92))
    return chr(10).join(out)
