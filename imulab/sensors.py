"""The two sensors, with the imperfections the filters have to survive.

The gyro reports the body rate with a constant bias and white noise whose size is a density: a
noise density in deg/s/sqrt(Hz) is multiplied by 1/sqrt(dt) to give the per-sample standard
deviation. The accelerometer reports specific force with white noise in mg, and nothing else: no
scale factor, no misalignment, no vibration, which is the limit this package states.
"""

from __future__ import annotations

import math
import random

from . import motion, quat


def sample(traj, hz=200.0, gyro_bias_dps=(0.5, -0.3, 0.2), gyro_noise_dps_sqrt_hz=0.2,
           accel_noise_mg=3.0, seed=1, mag_noise_ut=0.5, hard_iron_ut=(0.0, 0.0, 0.0),
           gyro_bias_walk_dps_sqrt_s=0.0, gyro_scale_error_pct=0.0):
    """Sample a trajectory into the two sensor streams a filter sees."""
    rng = random.Random(seed)
    # the magnetometer gets its own stream: sharing one would shift every gyro and accelerometer draw
    # after the first sample, which would change numbers this repository already publishes
    rng_mag = random.Random(seed * 7919 + 17)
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
    rows = []
    for k in range(n):
        t = k * dt
        q = traj["attitude"](t)
        w = traj["omega"](t)
        if walk_sigma > 0.0:
            bias = [b + walk_sigma * rng.gauss(0.0, 1.0) for b in bias]
            bias_trace.append(tuple(bias))
        # a scale factor error multiplies the rate, so it is invisible when the platform is still and
        # proportional to how fast it turns - the opposite of a bias, and the reason an integral
        # term cannot learn it away. Off at zero, and then the draws are exactly as they were.
        gyro = tuple(w[i] * (1.0 + gyro_scale_error_pct) + bias[i] + rng.gauss(0.0, gyro_sigma)
                     for i in range(3))
        specific = motion.gravity_body(q)
        extra = traj.get("specific_force_extra_mps2")
        if extra is not None:
            # a moving platform: the accelerometer cannot tell this from gravity, which is the point
            add = quat.rotate(quat.conjugate(q), extra)
            specific = tuple(specific[i] + add[i] for i in range(3))
        acc = tuple(c + rng.gauss(0.0, accel_sigma) for c in specific)
        mag = tuple(c + hard_iron_ut[i] + rng_mag.gauss(0.0, mag_noise_ut)
                    for i, c in enumerate(motion.field_body(q)))
        rows.append({"t": t, "q": q, "gyro": gyro, "accel": acc, "mag": mag})
    out = {"hz": hz, "dt": dt, "rows": rows, "bias_dps": tuple(gyro_bias_dps)}
    if bias_trace:
        out["bias_trace_rad"] = bias_trace
    return out
