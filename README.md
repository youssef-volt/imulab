# IMULab

Attitude estimation, checked against a truth it cannot fake. Three estimators - a gyro integrated on
its own, a complementary filter, and a Mahony nonlinear observer - run on the same synthetic sensor
stream, and every number below is their error against a trajectory whose attitude is a closed form.

```sh
python3 -m pip install -r requirements.txt   # numpy, matplotlib
python3 bench.py                             # tables, results/bench.json, docs/index.html
python3 tests/test_imulab.py                 # the checks
```

The check that these are the numbers the current code produces: clone the repository, run
`python3 bench.py`, and require `git status` empty. Nothing is cached, so that re-simulates every
number rather than replaying a saved file.

## What is in it

| Module | What it does |
| --- | --- |
| `imulab/quat.py` | quaternions: multiply, conjugate, axis-angle, Z-Y-X euler, rotate, angle between attitudes |
| `imulab/motion.py` | trajectories whose attitude is analytic: a held tilt, a yaw sweep, a tumble |
| `imulab/sensors.py` | the gyro and accelerometer streams: constant bias, white noise at a stated density |
| `imulab/filters.py` | gyro-only, complementary, and Mahony with a bias integral |

![Error against the closed form, and what a gyro bias costs](figures/error.png)

## Error against the closed form

Three trajectories at 200 Hz, gyro bias 0.5 deg/s on each axis, gyro noise 0.2 deg/s/sqrt(Hz),
accelerometer noise 3 mg. Error is the rotation angle between the estimate and the truth, in degrees.

<!-- errors:start -->
| trajectory | estimator | rms | max | final |
| --- | --- | ---: | ---: | ---: |
| static | gyro only | 19.68 deg | 24.98 deg | 24.93 deg |
| static | complementary, tau = 1 s | 1.73 deg | 2.70 deg | 2.60 deg |
| static | Mahony, kp = 2, ki = 0.5 | 1.64 deg | 2.64 deg | 2.54 deg |
| yaw | gyro only | 11.83 deg | 14.95 deg | 14.76 deg |
| yaw | complementary, tau = 1 s | 7.21 deg | 10.82 deg | 10.77 deg |
| yaw | Mahony, kp = 2, ki = 0.5 | 7.54 deg | 13.47 deg | 13.46 deg |
| tumble | gyro only | 16.25 deg | 23.04 deg | 11.88 deg |
| tumble | complementary, tau = 1 s | 3.44 deg | 6.12 deg | 6.10 deg |
| tumble | Mahony, kp = 2, ki = 0.5 | 1.27 deg | 2.13 deg | 0.58 deg |
<!-- errors:end -->

The gyro alone drifts to 25 degrees on a held tilt in 20 seconds, which is exactly what a 0.5 deg/s
bias is worth when nothing corrects it, and it is the reason the other two exist. The complementary
filter holds the tilt to 1.7 degrees, because the accelerometer sees gravity and gravity is a
direction. Neither filter can do as much for yaw: gravity says nothing about rotation about itself, so
the yaw error is the bias integrated and only partly pulled back, 7.2 degrees over 40 s against 14.8
for the gyro alone. Mahony's integral pays off where the motion excites all three axes: on the tumble
it is the best of the three at 1.27 degrees, and on yaw it is slightly worse than the complementary
filter, because the bias estimate it learns is only as good as the tilt error that taught it.

## What the sensors' noise costs

<!-- noise:start -->
| gyro noise (deg/s/sqrt(Hz)) | rms error | | accelerometer noise (mg) | rms error |
| ---: | ---: | --- | ---: | ---: |
| 0.05 | 1.47 deg | | 1 | 1.21 deg |
| 0.20 | 1.27 deg | | 3 | 1.27 deg |
| 0.50 | 2.16 deg | | 10 | 1.51 deg |
<!-- noise:end -->

## What a gyro bias costs, and what the integral buys back

<!-- bias:start -->
| gyro bias (deg/s) | complementary rms | Mahony rms |
| ---: | ---: | ---: |
| 0.0 | 0.87 deg | 2.25 deg |
| 0.2 | 0.98 deg | 1.43 deg |
| 0.5 | 3.44 deg | 1.27 deg |
| 1.0 | 7.62 deg | 3.46 deg |
| 2.0 | 16.00 deg | 8.60 deg |
<!-- bias:end -->

The integral is a cost as well as a gain, and the first row says so: with no bias to learn, Mahony is
2.25 deg against the complementary filter's 0.87, because it is integrating noise. It breaks even
somewhere between 0.2 and 0.5 deg/s and is worth more the larger the bias gets - at 2 deg/s it is
8.60 against 16.00, still growing but at half the rate. A bias estimator is only worth having when
there is a bias, which is the kind of thing a single-row table hides.

## Limits

- **Synthetic sensors, no hardware.** The bias is constant, the noise is white and Gaussian, and
  there is no scale factor, misalignment, vibration, or temperature. A real gyro's bias walks, which
  is the one thing an integral term cannot follow.
- **The truth is analytic, the plant is not.** The filters integrate at the same rate the sensors are
  sampled, so there is no timing jitter, no dropped sample, and no delay between the two sensors.
- **Yaw is unobservable from gravity.** Nothing here uses a magnetometer, so the yaw figures are a
  statement about what a gyro and an accelerometer can do alone, not about a full attitude solution.
- **The accelerometer is assumed to see gravity only.** A moving platform's linear acceleration lands
  in the same channel, and nothing here distinguishes the two.

## Reproduce the checks

```sh
python3 tests/test_imulab.py     # 40 checks
```

Every table in this file is compared line by line against the generator's own output by a check, so a
number that changes in the code and not in the README fails the suite rather than drifting.
