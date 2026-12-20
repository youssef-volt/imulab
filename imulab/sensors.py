"""The two sensors, with the imperfections the filters have to survive.

The gyro reports the body rate with a constant bias and white noise whose size is a density: a
noise density in deg/s/sqrt(Hz) is multiplied by 1/sqrt(dt) to give the per-sample standard
deviation. The accelerometer reports specific force with white noise in mg, and nothing else: no
scale factor, no misalignment, no vibration, which is the limit this package states.
"""

from __future__ import annotations

import math
import random

from . import motion


def sample(traj, hz=200.0, gyro_bias_dps=(0.5, -0.3, 0.2), gyro_noise_dps_sqrt_hz=0.2,
           accel_noise_mg=3.0, seed=1, mag_noise_ut=0.5, hard_iron_ut=(0.0, 0.0, 0.0)):
    """Sample a trajectory into the two sensor streams a filter sees."""
    rng = random.Random(seed)
    # the magnetometer gets its own stream: sharing one would shift every gyro and accelerometer draw
    # after the first sample, which would change numbers this repository already publishes
    rng_mag = random.Random(seed * 7919 + 17)
    dt = 1.0 / hz
    n = int(round(traj["duration_s"] * hz)) + 1
    bias = tuple(math.radians(b) for b in gyro_bias_dps)
    gyro_sigma = math.radians(gyro_noise_dps_sqrt_hz) / math.sqrt(dt)
    accel_sigma = accel_noise_mg * 1e-3 * motion.G
    rows = []
    for k in range(n):
        t = k * dt
        q = traj["attitude"](t)
        w = traj["omega"](t)
        gyro = tuple(w[i] + bias[i] + rng.gauss(0.0, gyro_sigma) for i in range(3))
        acc = tuple(c + rng.gauss(0.0, accel_sigma) for c in motion.gravity_body(q))
        mag = tuple(c + hard_iron_ut[i] + rng_mag.gauss(0.0, mag_noise_ut)
                    for i, c in enumerate(motion.field_body(q)))
        rows.append({"t": t, "q": q, "gyro": gyro, "accel": acc, "mag": mag})
    return {"hz": hz, "dt": dt, "rows": rows, "bias_dps": tuple(gyro_bias_dps)}
