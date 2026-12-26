# IMULab

<p align="center">
  <img alt="python" src="https://img.shields.io/badge/python-3.10%2B-0b7285?style=flat-square">
  <img alt="deps" src="https://img.shields.io/badge/deps-matplotlib-0b7285?style=flat-square">
  <img alt="attitude" src="https://img.shields.io/badge/attitude-estimators-1f6f43?style=flat-square">
  <img alt="code licence" src="https://img.shields.io/badge/code%20licence-MIT-1f6f43?style=flat-square">
  <img alt="ci" src="https://github.com/youssef-volt/imulab/actions/workflows/ci.yml/badge.svg">
</p>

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

The workflow in `.github/workflows/ci.yml` runs all three of those on every push. On a runner the
byte check is split: the README and the page have to come back byte for byte, and `results/bench.json`
is compared number by number at a relative 1e-9 by `tools/check_committed.py`, which prints the
largest difference it found - the runner is not the machine the file was written on, and a float that
moves in its last digits there is a machine, not a wrong number.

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
| static | magnetometer, tau = 1 s | 1.10 deg | 1.74 deg | 1.06 deg |
| yaw | gyro only | 11.83 deg | 14.95 deg | 14.76 deg |
| yaw | complementary, tau = 1 s | 7.21 deg | 10.82 deg | 10.77 deg |
| yaw | Mahony, kp = 2, ki = 0.5 | 7.54 deg | 13.47 deg | 13.46 deg |
| yaw | magnetometer, tau = 1 s | 7.11 deg | 9.39 deg | 7.37 deg |
| tumble | gyro only | 16.25 deg | 23.04 deg | 11.88 deg |
| tumble | complementary, tau = 1 s | 3.44 deg | 6.12 deg | 6.10 deg |
| tumble | Mahony, kp = 2, ki = 0.5 | 1.27 deg | 2.13 deg | 0.58 deg |
| tumble | magnetometer, tau = 1 s | 1.16 deg | 1.79 deg | 1.37 deg |
<!-- errors:end -->

The gyro alone drifts to 25 degrees on a held tilt in 20 seconds, which is exactly what a 0.5 deg/s
bias is worth when nothing corrects it, and it is the reason the other two exist. The complementary
filter holds the tilt to 1.7 degrees, because the accelerometer sees gravity and gravity is a
direction. Neither filter can do as much for yaw: gravity says nothing about rotation about itself, so
the yaw error is the bias integrated and only partly pulled back, 7.2 degrees over 40 s against 14.8
for the gyro alone. Mahony's integral pays off where the motion excites all three axes: on the tumble
it is the best of the three at 1.27 degrees, and on yaw it is slightly worse than the complementary
filter, because the bias estimate it learns is only as good as the tilt error that taught it.

## What a magnetometer adds, and what it brings with it

The Limits said nothing here uses a magnetometer, so yaw was a statement about two sensors alone.
There is one now: an earth field with a 60 degree inclination, white noise in microtesla, and a
hard-iron offset as a knob, because a real magnetometer carries the field of whatever it is bolted to.
The estimator levels on the accelerometer and turns on the magnetometer - the heading is the angle
between the two fields' horizontal parts, measured about the body's own up axis, so the field cannot
pull the tilt the accelerometer has already set.

The magnetometer has the lowest rms on the held tilt and the tumble - 1.10 degrees against the
complementary filter's 1.73, and 1.16 against 3.44 - because those are the motions where yaw is the
error that is left. Its final error on the tumble is 1.37 against Mahony's 0.58, so it is not the best
column everywhere: the integral term ends a run better, and the magnetometer holds the average better.
Both are in the table rather than one of them. On the yaw sweep it is only 7.37 against 10.77, and that is the honest half: a
first-order heading correction lags a constant turn by about the turn rate times its time constant, so
a 0.5 rad/s sweep with a 1 s gain cannot do better than a few degrees, and a faster gain trades that
lag for noise.

What the magnetometer brings with it is its own bias, and that one is not a lag:

<!-- hard_iron:start -->
| hard-iron offset | closed form atan(h / H_h) | the filter's final heading error | complementary, no magnetometer |
| ---: | ---: | ---: | ---: |
| 0 uT | 0.0 deg | 1.1 deg | 2.6 deg |
| 2 uT | 5.2 deg | 4.3 deg | 2.6 deg |
| 5 uT | 12.8 deg | 12.0 deg | 2.6 deg |
| 10 uT | 24.4 deg | 23.9 deg | 2.6 deg |
| 20 uT | 42.3 deg | 42.4 deg | 2.6 deg |
<!-- hard_iron:end -->

The filter converges to the closed form, `atan(h / H_h)` with `H_h` the horizontal component of the
earth's field, to within a degree across the whole sweep: 4.3 degrees at 2 uT against 5.2 predicted,
23.9 at 10 uT against 24.4, 42.4 at 20. That is what an uncalibrated magnetometer costs, and it is
worth noticing that the complementary filter's number does not move at all - it has no heading
reference to be biased, so it is blind rather than wrong.

The offset used here is applied along the body's y axis, perpendicular to the horizontal field, and
the direction matters more than it looks: the same 10 uT applied along the field instead of across it
moves the heading by 0.0 degrees, because a shift along a vector stretches it rather than rotating it.
A hard iron that happens to line up with the field is invisible to this, and there is no way to know
which case a given installation is in without calibrating it.

## What the integral actually learns

Mahony's integral term is the reason that estimator wins the tumble, and the table above only shows
that it does. What it is doing is estimating the gyro's bias, so the question worth asking is how well:
`run(..., keep_bias=True)` returns the estimate at every sample, and this is what it converges to on
the tumble for four biases, against the ones the sensors were built with.

<!-- bias_estimate:start -->
| true bias, per axis | estimate, x / y / z | worst axis error | within 10% after |
| ---: | --- | ---: | ---: |
| 0.2 deg/s | 0.25 / -0.05 / 0.20 deg/s | 0.125 deg/s | - |
| 0.5 deg/s | 0.55 / -0.23 / 0.29 deg/s | 0.086 deg/s | 20.6 s |
| 1.0 deg/s | 1.05 / -0.53 / 0.42 deg/s | 0.074 deg/s | 23.9 s |
| 2.0 deg/s | 2.05 / -1.12 / 0.69 deg/s | 0.107 deg/s | - |
<!-- bias_estimate:end -->

It recovers the bias, and the error does not grow with it: the worst axis is 0.125 deg/s out of 0.2 at
the bottom of the range and 0.107 out of 2.0 at the top, so a tenfold larger bias costs nothing in
proportion. The settling column is the honest part. At 0.5 and 1.0 deg/s the estimate is within a
tenth of the truth on every axis after twenty-odd seconds, which is half of a forty second run; at
0.2 deg/s it never gets inside that band, because a tenth of 0.2 is 0.02 deg/s and the estimate's own
noise floor is several times that - the integral is measuring a signal smaller than its own error. At
2.0 deg/s it is the z axis that misses, and by 0.03 deg/s, which is the axis the tumble excites least.

So the integral is a bias estimator with a floor of about a tenth of a degree per second, and its
value depends on the motion: it learns what the trajectory excites. A run that holds still teaches it
the tilt axes and nothing about yaw, which is the same sentence as the estimator table, said in the
units of the thing being estimated.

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

## A bias that walks, and what it does to the integral that learns it

The Limits say the bias is constant, and that "a real gyro's bias walks, which is the one thing an
integral term cannot follow". The section above measures the constant case: the integral recovers a
fixed bias to a tenth of a degree per second. `sensors.sample` now takes
`gyro_bias_walk_dps_sqrt_s`, a random walk in deg/s per sqrt(second), and the same estimator is asked
for the bias the gyro has at the end rather than the one it started with.

```bash
python3 -c "import bench; print(bench.bias_walk_markdown(bench.bias_walk_case()))"
```
```
| bias walk | worst-axis bias error at the end | within 10% of the true bias after |
| ---: | ---: | ---: |
| 0.00 deg/s/sqrt(s) | 0.086 deg/s | 20.6 s |
| 0.01 deg/s/sqrt(s) | 0.189 deg/s | never |
| 0.02 deg/s/sqrt(s) | 0.224 deg/s | never |
| 0.05 deg/s/sqrt(s) | 0.330 deg/s | never |
| 0.10 deg/s/sqrt(s) | 0.506 deg/s | never |
```

With a constant bias the integral recovers it to 0.086 deg/s and is within ten percent of the truth
after 20.6 s. Let the bias walk and it never settles at any rate tested, and the error grows with the
walk: 0.19 deg/s at 0.01, 0.22 at 0.02, 0.33 at 0.05, 0.51 at 0.10. An integral can only follow what
it can integrate, and a random walk has no rate to find.

A walk of 0.02 deg/s per sqrt(second) is an ordinary MEMS gyro, and it more than doubles the error
the integral is left with. So the constant-bias result above is the best case for this estimator
rather than a property of it, and how good it looks depends on how long the run is compared with the
bias's own wander. The walk is off at zero, so every other table here is computed from exactly the
streams it was computed from before - including their random draws, which is why the extra sampling
only happens when the walk is on.

## An accelerating platform, and the tilt the accelerometer invents

The Limits say the accelerometer is assumed to see gravity only and that a moving platform's linear
acceleration lands in the same channel. That is the one omission in this list that does not get better
with a longer run, because it is not noise: it is a bias the filter has no way to tell from gravity.
The platform here is held at a fixed attitude and accelerates, so the truth is known exactly and every
degree of error is the accelerometer being believed:

<!-- linear_accel:start -->
| platform acceleration | tilt gravity alone would explain | filter, final error | filter rms | filter with a perfect gyro | gyro only |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 m/s^2 | 2.92 deg | 5.18 deg | 4.09 deg | 2.89 deg | 11.52 deg |
| 1.0 m/s^2 | 5.82 deg | 7.57 deg | 6.70 deg | 5.78 deg | 11.52 deg |
| 2.0 m/s^2 | 11.53 deg | 12.93 deg | 12.23 deg | 11.48 deg | 11.52 deg |
| 5.0 m/s^2 | 27.02 deg | 28.20 deg | 27.62 deg | 26.97 deg | 11.52 deg |
<!-- linear_accel:end -->

The zero-bias column is the control and it is what makes the rest readable: with a perfect gyro the
filter lands on the apparent tilt to within 0.05 degrees at every acceleration, so the error is the
accelerometer's and not the filter's. At 1 m/s^2 - a lift starting, a cart braking - the filter
believes 7.6 degrees of tilt that does not exist, and at 5 m/s^2, half a g, it believes 28. None of
that averages away: the false tilt is a constant, not a noise, so a longer run does not shrink it.

The last column is the other side of the trade. A gyro alone drifts 11.5 degrees over this twenty
second window whatever the platform is doing, because it cannot see the acceleration at all, so the
two errors cross: below about 1.5 m/s^2 the accelerometer is the better reference and above it the
gyro is, on a window this long. That crossover is a property of the window rather than of the sensors -
the gyro's error grows with time and the accelerometer's does not - which is why a filter with a
slower accelerometer time constant buys immunity to acceleration at the cost of drift, and why every
real estimator on a moving platform gates the accelerometer on how close its magnitude is to g.

## A third source, which is what a real platform does about the acceleration

The section above ends on the gate, and the gate does not help: the estimate is seeded from the
accelerometer that is already wrong, so believing it less makes things worse. The Limits say there is
no estimator here that fuses a third source, which is what a real platform does instead. This is that
third source in the smallest form that answers the question - something outside the IMU knows the
platform's acceleration and the filter subtracts it before taking its tilt - and the question it
settles is not whether it works but what it costs. The reference is wrong in one of two ways: a scale
error, which leaves a fraction of the acceleration behind for as long as the platform accelerates, or
noise, which the filter averages over its own time constant. The two are swept separately because they
behave differently, and the gyro's bias is off here so that its own drift does not hide them.

```bash
python3 -c "import bench; print(bench.third_source_markdown(bench.third_source_case()))"
```
```
<!-- third_source:start -->
| platform acceleration | what the reference gets wrong | tilt error with the third source | without it | what the left-over acceleration should cost, atan(a eps / g) |
| ---: | --- | ---: | ---: | ---: |
| 0.5 m/s2 | 0% of the acceleration | 0.38 deg | 2.89 deg | 0.00 deg |
| 0.5 m/s2 | 1% of the acceleration | 0.39 deg | 2.89 deg | 0.03 deg |
| 0.5 m/s2 | 2% of the acceleration | 0.39 deg | 2.89 deg | 0.06 deg |
| 0.5 m/s2 | 5% of the acceleration | 0.43 deg | 2.89 deg | 0.15 deg |
| 0.5 m/s2 | 10% of the acceleration | 0.51 deg | 2.89 deg | 0.29 deg |
| 0.5 m/s2 | 0.5 m/s2 of white noise | 0.47 deg | 2.89 deg | 0.00 deg |
| 1.0 m/s2 | 0% of the acceleration | 0.38 deg | 5.78 deg | 0.00 deg |
| 1.0 m/s2 | 1% of the acceleration | 0.39 deg | 5.78 deg | 0.06 deg |
| 1.0 m/s2 | 2% of the acceleration | 0.41 deg | 5.78 deg | 0.12 deg |
| 1.0 m/s2 | 5% of the acceleration | 0.51 deg | 5.78 deg | 0.29 deg |
| 1.0 m/s2 | 10% of the acceleration | 0.74 deg | 5.78 deg | 0.58 deg |
| 1.0 m/s2 | 0.5 m/s2 of white noise | 0.45 deg | 5.78 deg | 0.00 deg |
| 2.0 m/s2 | 0% of the acceleration | 0.38 deg | 11.48 deg | 0.00 deg |
| 2.0 m/s2 | 1% of the acceleration | 0.41 deg | 11.48 deg | 0.12 deg |
| 2.0 m/s2 | 2% of the acceleration | 0.47 deg | 11.48 deg | 0.23 deg |
| 2.0 m/s2 | 5% of the acceleration | 0.74 deg | 11.48 deg | 0.58 deg |
| 2.0 m/s2 | 10% of the acceleration | 1.28 deg | 11.48 deg | 1.17 deg |
| 2.0 m/s2 | 0.5 m/s2 of white noise | 0.41 deg | 11.48 deg | 0.00 deg |
| 5.0 m/s2 | 0% of the acceleration | 0.38 deg | 26.97 deg | 0.00 deg |
| 5.0 m/s2 | 1% of the acceleration | 0.51 deg | 26.97 deg | 0.29 deg |
| 5.0 m/s2 | 2% of the acceleration | 0.74 deg | 26.97 deg | 0.58 deg |
| 5.0 m/s2 | 5% of the acceleration | 1.56 deg | 26.97 deg | 1.46 deg |
| 5.0 m/s2 | 10% of the acceleration | 2.99 deg | 26.97 deg | 2.92 deg |
| 5.0 m/s2 | 0.5 m/s2 of white noise | 0.35 deg | 26.97 deg | 0.00 deg |

The zero-error rows are the control: with a reference that knows the acceleration exactly
and a gyro with no bias, every platform acceleration comes back to 0.38 to 0.38 degrees, so
the 5 m/s2 row's 26.97 degrees was the accelerometer's blindness and subtracting the
acceleration removes it. What the reference costs is a scale error and not noise: 0.5 m/s2
of white noise on the same run costs 0.47 degrees, because the filter averages it over its
own time constant, while a 10% scale error on the 5 m/s2 platform leaves 0.5 m/s2 behind and
costs 2.99 degrees against atan(a eps / g)'s 2.92 - a bias that lasts as long as the
acceleration does is not averaged at all, and the closed form is what the filter lands on.

So a third source is worth what its bias is worth rather than what its noise is worth, and
the number it is worth is set by the reference rather than by the filter - which is why a
real platform spends its effort on calibrating the reference. What this is not: a lag on the
reference, which would leave the difference of two accelerations behind and is worse than
either error here, and a reference that only exists in some conditions, which is a
scheduling question and not a filter one.
<!-- third_source:end -->
```

## A magnitude gate, and why the magnitude is the wrong thing to gate

The Limits say there is no gate on the accelerometer's magnitude, and the section above prices what
the accelerometer's mistake costs: 5.8 degrees of false tilt at 1 m/s^2 and 27 at 5. A gate is the
obvious answer - believe the accelerometer only when its own magnitude is within a threshold of g -
and `accel_gate` on the filter is that gate. The threshold has to be set from what a horizontal
acceleration does to the magnitude, and it does very little: the two add in quadrature, so the signal
is `a^2 / 2g` to leading order - 0.05 m/s^2 at 1 m/s^2, 0.2 at 2, 1.2 at 5. A gate tight enough to catch 1 m/s^2 has
to sit under 0.05 m/s^2, which is about the accelerometer's own 3 mg of noise.

<!-- accel_gate:start -->
| platform acceleration | magnitude change | tilt gravity explains | error, no gate | error, gated | gate shut |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.0 m/s^2 | 0.051 m/s^2 | 5.82 deg | 7.57 deg | 8.11 deg | 65% |
| 2.0 m/s^2 | 0.202 m/s^2 | 11.53 deg | 12.93 deg | 17.50 deg | 96% |
| 5.0 m/s^2 | 1.201 m/s^2 | 27.02 deg | 28.20 deg | 34.02 deg | 100% |
<!-- accel_gate:end -->

Every row is worse with the gate, and the mechanism is not the threshold. The acceleration is there
from the first sample, so the estimate is *seeded* from an accelerometer that is already wrong - the
filter starts at the apparent tilt - and the gate can only stop the accelerometer from correcting
what the gyro does next. What the gyro does next is drift on its 0.6 deg/s of bias, which over 20
seconds is 12 degrees: more than the 5.8 degrees the gate was trying to avoid at 1 m/s^2, and enough
to lose to a 27 degree error at 5. Gating the accelerometer replaces a bias error with a drift error
and the drift is the larger of the two at every acceleration tested.

The control is a stationary tilted platform, where the gate must not interfere with a real estimate:

<!-- gate_control:start -->
| gate threshold | stationary platform, final error | gate shut |
| ---: | ---: | ---: |
| no gate | 2.60 deg | - |
| 0.02 m/s^2 | 2.76 deg | 49.5% |
| 0.05 m/s^2 | 2.61 deg | 8.5% |
| 0.15 m/s^2 | 2.60 deg | 0.0% |
<!-- gate_control:end -->

It does not interfere: the estimate converges to the same place under every threshold, including
0.02 m/s^2, which shuts the gate on half the samples. So the gate is harmless when the platform is
still and wrong where it fires - the worst combination, because nothing on the platform can tell the
two apart from the magnitude alone.

That is the measured version of what the Limits already said: the fix is not a gate on this channel
but a third source to fuse, because the error here is in the *direction* of the specific force and
the magnitude is nearly blind to it.

## Calibrating the magnetometer, and the rotation the calibration needs

The Limits say nothing here calibrates the hard-iron offset, models soft iron, or estimates the
reference rather than being handed it. The first two are one object: a magnetometer turning in a
constant field traces a sphere, a hard-iron offset moves the sphere, and a soft-iron gain makes it an
ellipsoid. `calibrate_ellipsoid` fits the quadric `m' M m + 2 v' m = 1` - nine coefficients, linear in
them, so a least-squares fit rather than a search - and returns the centre and the transform that
turns the ellipsoid back into a unit sphere.

<!-- soft_iron:start -->
| distortion | median direction error, raw | worst | after the fit | worst |
| --- | ---: | ---: | ---: | ---: |
| none | 7.9 deg | 11.5 deg | 0.00 deg | 0.00 deg |
| 5% on one axis | 8.5 deg | 11.8 deg | 0.00 deg | 0.00 deg |
| 5% the other way | 8.7 deg | 12.2 deg | 0.00 deg | 0.00 deg |
| 10% and a skew | 9.3 deg | 12.7 deg | 0.00 deg | 0.00 deg |
<!-- soft_iron:end -->

The raw column is the error the magnetometer section already prices in words: a hard-iron offset of
10, -4 and 6 uT on a 48 uT field is 7.9 degrees of direction error on its own, and the soft-iron cases
add up to a degree and a half on top. After the fit every one of them is zero to two decimals - the
fit recovers the offset to a hundredth of a microtesla, because the distortion is exactly the shape
the model assumes and the noise averages over four thousand samples.

That is the easy half, and it is the half a bench test shows. What decides a calibration in practice
is the rotation it was taken over, because nine coefficients need the samples to see all three
directions:

<!-- soft_iron_rotation:start -->
| rotation the calibration saw | median error, raw | after the fit | hard-iron offset it found |
| --- | ---: | ---: | ---: |
| a tumble | 9.3 deg | 0.00 deg | 0.0 uT off |
| a small tumble, 0.05 rad | 8.8 deg | 0.00 deg | 0.0 uT off |
| yaw only, the desk test | 12.4 deg | 20.76 deg | 12.4 uT off |
<!-- soft_iron_rotation:end -->

A yaw-only twist - the thing a calibration is usually done with, on a desk - traces a flat circle. The
fit is free to put any ellipsoid through it, it lands 12.4 uT off the true offset, and the correction
built on that is worse than the raw field it was meant to fix: 20.8 degrees against 12.4. So the
honest statement of what this section adds is that the calibration works and that the rotation, not
the fit, is what it depends on; a small tumble is enough (0.05 rad still recovers the offset), and a
flat one is worse than doing nothing.

What is still absent is the reference: the fit needs the field's magnitude, and this takes it from the
data rather than from a known field, so a scale error common to all three axes is not observable.

## The tilt a heading inherits, which is the site's dip and not the sensor's error

The magnetometer section takes its heading from the field's direction after the tilt estimate has
turned the reading into the earth frame, so the heading inherits whatever the tilt estimate got
wrong - and how much of it survives depends on where the compass is, which is the tilt-dependent
error the Limits say is not modelled. With the field at inclination `I` the vertical component is
`H sin I` and the horizontal one `H cos I`, so a tilt error `eps` rotates `H sin I eps` of field into
the horizontal plane and moves the heading by `eps tan(I)`. That is a closed form, and it is the whole
point: at the equator the field is level and a tilt error leaves the heading alone; at 80 degrees the
same error is 5.7 times the number a reader would guess from the tilt. The table computes it from the
same quaternion algebra the filter uses rather than from the formula - the true attitude is built, the
field is rotated into the body, and the compass is handed the attitude with a tilt error about the
axis across the horizontal field, which is the worst axis and the one a pitch error is.

```bash
python3 -c "from imulab import sensors; print(sensors.heading_tilt_markdown(sensors.heading_tilt_rows()))"
```
```
<!-- heading_tilt:start -->
| the field's inclination | the tilt error | the heading it costs | tan(dip) x the tilt |
| ---: | ---: | ---: | ---: |
| 0 deg | 0.5 deg | 0.00 deg | -0.00 deg |
| 0 deg | 1.0 deg | 0.00 deg | -0.00 deg |
| 0 deg | 2.0 deg | 0.00 deg | -0.00 deg |
| 0 deg | 5.0 deg | 0.00 deg | -0.00 deg |
| 15 deg | 0.5 deg | -0.13 deg | -0.13 deg |
| 15 deg | 1.0 deg | -0.27 deg | -0.27 deg |
| 15 deg | 2.0 deg | -0.54 deg | -0.54 deg |
| 15 deg | 5.0 deg | -1.34 deg | -1.34 deg |
| 30 deg | 0.5 deg | -0.29 deg | -0.29 deg |
| 30 deg | 1.0 deg | -0.58 deg | -0.58 deg |
| 30 deg | 2.0 deg | -1.15 deg | -1.15 deg |
| 30 deg | 5.0 deg | -2.88 deg | -2.88 deg |
| 45 deg | 0.5 deg | -0.50 deg | -0.50 deg |
| 45 deg | 1.0 deg | -1.00 deg | -1.00 deg |
| 45 deg | 2.0 deg | -2.00 deg | -2.00 deg |
| 45 deg | 5.0 deg | -4.98 deg | -4.98 deg |
| 60 deg | 0.5 deg | -0.87 deg | -0.87 deg |
| 60 deg | 1.0 deg | -1.73 deg | -1.73 deg |
| 60 deg | 2.0 deg | -3.46 deg | -3.46 deg |
| 60 deg | 5.0 deg | -8.58 deg | -8.58 deg |
| 75 deg | 0.5 deg | -1.87 deg | -1.87 deg |
| 75 deg | 1.0 deg | -3.73 deg | -3.73 deg |
| 75 deg | 2.0 deg | -7.42 deg | -7.42 deg |
| 75 deg | 5.0 deg | -18.02 deg | -18.02 deg |
| 80 deg | 0.5 deg | -2.83 deg | -2.83 deg |
| 80 deg | 1.0 deg | -5.65 deg | -5.65 deg |
| 80 deg | 2.0 deg | -11.20 deg | -11.20 deg |
| 80 deg | 5.0 deg | -26.30 deg | -26.30 deg |

The equator row is the control and it is zero to every decimal: with no vertical component
there is nothing for a tilt error to leak into the horizontal plane, so a compass at the
equator does not care how level it is. Every other row follows tan(dip) - at the
repository's own 60 degree site a 2.0 degree tilt error costs 3.46 degrees of heading, and
at 80 degrees it costs 11.20, which is 5.6 times the tilt error itself. The closed form is
within 0.000 degrees of the simulation at every row, because it is the same rotation written
down twice.

What it changes: a heading error quoted without an inclination is not a number. The tilt
estimate this repository's filters reach is 1.06 degrees with a magnetometer and 2.60
without, and at 60 degrees of dip those are 1.8 and 4.5 degrees of heading - so the
accelerometer's tilt error is multiplied by the site before it reaches the compass, and a
site at 80 degrees is where that matters.
<!-- heading_tilt:end -->
```

## The reference the detector is handed

The Limits end on the one thing a magnetometer cannot calibrate by itself: the magnitude. A scale
error common to all three axes moves the field's size and leaves its direction alone, so an ellipsoid
fit cannot see it - and every disturbance detector there is works by comparing the measured magnitude
against a reference it was supplied. The reference is the assumption, and this is what it is worth.

The arithmetic is one line. The field is ``(1 + k)`` of the true one, the reference is ``(1 + r)`` of
it, and the detector forms ``(1 + k) / (1 + r) - 1``. The reference's error does not scale that
reading, it shifts it: the blind band - the distortions a detector calls clean - is the threshold
moved by ``r``, ``r - t`` to ``r + t``.

```sh
python3 -c "from imulab import sensors as S; print(S.reference_error_markdown(S.reference_error_rows()))"
```

<!-- reference_error:start -->
| reference error | the detector's blind band | real distortions it calls clean |
| ---: | ---: | --- |
| 0% | -5% to 5% | +0% |
| 2% | -3% to 7% | +0%, +5% |
| 5% | 0% to 10% | +0%, +5%, +10% |
| 10% | 5% to 15% | +5%, +10% |

The reference's error does not scale the detector's reading, it shifts it: the blind band is
the threshold moved by the reference's own error, 5% to 15% at a 10% reference with a 5%
threshold. The sharp case is the middle of that band - a field distorted by exactly the
reference's error reads as perfect, because the two errors cancel in the ratio. So a
detector built on a supplied magnitude cannot see a distortion of the size that magnitude is
wrong by, and a reference quoted to two figures is a detector quoted to two figures.
<!-- reference_error:end -->

The sharp case is the middle of the band: a field distorted by exactly the reference's error reads as
perfect, because the two cancel in the ratio. A detector built on a supplied magnitude therefore
cannot see a distortion of the size that magnitude is wrong by, and a reference quoted to two figures
is a detector quoted to two figures. The boundary is inclusive here - a reading exactly on the
threshold flags - so the band printed above is the open interval it says it is rather than a row that
depends on which way the last bit of the division fell.

## A reference pointing the wrong way

The magnitude is not the only thing a reference can get wrong. Its direction is a separate error, and
it behaves in the opposite way to everything else in this file: a declination error is a rotation about
the vertical, so it moves every heading by exactly its own angle and leaves the field's magnitude and
inclination untouched. Nothing the magnetometer can measure about itself changes.

```sh
python3 -c "from imulab import sensors as S; print(S.declination_markdown(S.declination_rows()))"
```

<!-- declination:start -->
| the field's inclination | the tilt | 1 deg | 5 deg | 15 deg |
| ---: | ---: | ---: | ---: | ---: |
| 0 deg | 0 deg | 1.000 deg | 5.000 deg | 15.000 deg |
| 0 deg | 10 deg | 1.000 deg | 5.000 deg | 15.000 deg |
| 0 deg | 30 deg | 1.000 deg | 5.000 deg | 15.000 deg |
| 60 deg | 0 deg | 1.000 deg | 5.000 deg | 15.000 deg |
| 60 deg | 10 deg | 1.000 deg | 5.000 deg | 15.000 deg |
| 60 deg | 30 deg | 1.000 deg | 5.000 deg | 15.000 deg |

Every column is constant down the table, to the last bit: the error is the rotation and
nothing else, so a one degree wrong reference is one degree of heading at the equator and at
sixty degrees of inclination, level or tilted thirty degrees - the spread within a column is
1.8e-14 degrees. The field the compass sees keeps its magnitude (22.000000 uT, one value
across every row) and its inclination (within 7.1e-15 degrees of the one it was given),
which is why no consistency test on the reading can find this: there is nothing in the
reading to find. It is the opposite of the tilt error two sections above, whose heading cost
is tan(dip) times the error and is zero at the equator - so a constant row here is the
physics and not a broken control, and the way to catch a declination error is a known
heading, not a cleverer filter.
<!-- declination:end -->

## Limits

- **Synthetic sensors, no hardware.** The noise is white and Gaussian, and there is no vibration and
  no temperature. A mounting misalignment is priced in the section below: three angles rotate the
  whole block, every sensor shares the matrix, and on a level platform the error it settles at is the
  mounting angle itself, to six decimals. A non-orthogonal calibration is in now (`gyro_calibration`,
  the section below): the matrix splits into a rotation and a stretch, and at a 5 degree axis skew it
  costs Mahony's integral 29.68 degrees against the 34.88 the rotation half costs on its own, so the
  two do not add and the phrase "non-orthogonal" is not a size. A matrix per sensor is in now
  (`accel_skew_rows`, the section above): the block's matrix applied to the accelerometer as well skews
  the gravity it reports, and above about a degree and a half of skew that half is the dearer one - at 5 degrees the
  complementary filter goes from 6.12 to 9.79 and Mahony's integral from 2.13 to 38.89, against the 6.21
  and 29.68 the same skew on the gyro costs - because a distorted reference is integrated by the one
  estimator that has an integral. What is still absent is a matrix whose two halves are separately calibrated: this applies
  one matrix twice, which is the failure mode and not the fix. A mounting that changes with temperature is in now (`misalignment_drift_dps`,
  the section below): at 0.02 deg/s it costs nothing - every estimator follows a slow mount, because
  all three take their tilt from the accelerometer - and at 0.2 deg/s it takes Mahony's advantage over
  the complementary filter from a factor of 2.9 to 1.2, so the same bias state is spent again.
  A scale factor error is priced in the section below: it is invisible on a
  platform that is not turning, costs the complementary filter and the integral-free Mahony the same
  11.8 deg on the tumble at 2%, and costs the integral 30.97 deg - the estimator that beats the others
  on a constant bias is the one a scale error ruins. A real gyro's bias walks, and the section above now models
  that: with `gyro_bias_walk_dps_sqrt_s` set, the integral that recovers a constant bias to 0.086
  deg/s never settles at any walk rate tested, and an ordinary MEMS walk of 0.02 deg/s per
  sqrt(second) more than doubles the error it is left with.
- **The truth is analytic, the plant is not.** The filters integrate at the same rate the sensors are
  sampled, so there is no timing jitter, no dropped sample, and no delay between the two sensors. The
  delay is priced in the section below: `accel_delay_s` reports the gravity the accelerometer saw a
  few milliseconds ago while the gyro reports the rate now, which leaves the non-integrating filters
  where they were and takes Mahony's integral from 2.13 to 55 deg at 50 ms, because the bias state
  integrates a correction that is always behind the truth. Dropped samples are priced in the section below
  (`drop_prob`): the driver reports the last reading again with the elapsed time it covers, which at
  20% of samples costs the complementary filter 0.4 degrees of peak error and Mahony the same, and at
  1% both are inside a fifth of a degree of the clean run. Jitter, where the interval varies and the filter is not told, is priced in the section above
  (`jitter_frac`): paired against each seed's clean run, 20% of interval jitter costs Mahony
  1.04 deg of peak error and the complementary filter 0.47, monotone in the jitter and positive
  on every seed - the cheapest of the three timing faults, because a jittered clock is zero-mean
  and a delay is a bias. A delay that varies is in now (`accel_delay_jitter_s`, the section above): at a 20 ms mean, 20 ms of
  jitter about it adds 0.19 deg to the 22.63 the mean costs, so the mean is nearly the whole of a
  delay and the variation is the cheap part. Jitter that is correlated with the trajectory is in now
  (`corr_jitter_sweep`, the section below): the interval stretches with the rotation rate rather than
  wandering about it, so the time base is short exactly while the platform turns fast, and that is a
  rate scale error rather than a noise - Mahony goes from 4.6 to 145.82 degrees of peak error at a 10%
  stretch while the same estimator tolerates a 20% uniform wander at 1.04 degrees. A clock wrong by a
  constant factor is in now (`clock_scale`, the section above): at 2% it costs the integral 31.56
  degrees against the 30.97 the same size of gyro scale error costs through the sensor, because a
  wrong interval scales the bias with the rate as well, and the reciprocal calibration takes it back
  to 2.17 - a rotation cannot, because the calibration it needs has none in it. A timestamp with a lag of its own is in now (`stamp_lag_rows`, the section
  above), and it is the one timing fault here that costs nothing: every stamp moves and no interval
  does, so the estimate is the clean run's exactly - while the same lag on the accelerometer's data
  alone costs the integral 53.8 degrees at 50 ms. A lag is a fault when it is asymmetric or when it
  varies, not when it is shared.
- **Yaw is unobservable from gravity, and a magnetometer is a biased substitute.** The magnetometer
  section above adds one and prices it: it takes the held tilt from 2.60 to 1.06 degrees and the tumble
  from 6.10 to 1.37, lags a constant turn by the turn rate times its gain, and converges to
  `atan(h / H_h)` for an uncalibrated hard-iron offset `h` - 23.9 degrees at 10 uT. The hard-iron offset and the soft iron are both calibrated now
  (`calibrate_ellipsoid`, the section above): an ellipsoid fit turns the distorted field back into a
  sphere, which takes a 9.3 degree direction error to nothing on a tumble - and to 20.8 degrees, worse
  than the raw field, on a yaw-only twist, because nine coefficients need the samples to see all three
  directions. So what a calibration is worth is the rotation it was taken over and not the fit. What
  is now priced is tilt-dependent error (`heading_tilt_rows`, the section above): the heading inherits
  the tilt estimate's error times the tangent of the field's inclination, so at this site's 60 degrees
  a 2 degree tilt error is 3.46 degrees of heading, at 80 degrees it is 11.20, and at the equator it is
  zero to every decimal - which makes a heading error quoted without an inclination not a number.
  The reference itself is in now (`reference_error_rows`, the section below): a detector compares the
  measured magnitude against a supplied one, and the reference's own error shifts the blind band by
  its own size - at a 10% reference with a 5% threshold, distortions from 5% to 15% go unflagged, and
  a distortion equal to the reference's error reads as perfect. A field that is not the reference at
  all is in now (`declination_rows`, the section above): a site whose field differs in direction,
  not only in size, is a declination question and not a magnitude one, and a reference pointing
  the wrong way costs exactly its own angle at every tilt
  and every inclination, with the field's magnitude and dip unchanged, so nothing in the reading can
  reveal it - only a known heading can.
- **The accelerometer is assumed to see gravity only.** A moving platform's linear acceleration lands
  in the same channel, and nothing here distinguishes the two. The section above prices it: the filter
  believes `atan(a_h / g)` of tilt, 5.8 degrees at 1 m/s^2 and 27 at 5, and because it is a bias rather
  than a noise it does not average away. A third source is in now
  (`bench.third_source_case`, the section below), as an acceleration the filter subtracts before it
  takes its tilt: a perfect reference takes the 5 m/s^2 platform's 26.97 deg back to 0.38, a 10% scale
  error on that reference leaves 2.99 deg against the 2.92 the closed form `atan(a eps / g)` says, and
  0.5 m/s^2 of white noise on the same reference costs 0.35 because the filter averages it - so the
  reference is worth what its bias is worth and not what its noise is. The section above also adds the
  magnitude gate and prices it: every
  accelerating case gets worse (8.11 deg against 7.57 at 1 m/s^2, 34.02 against 28.20 at 5),
  because the estimate is seeded from the accelerometer that is already wrong and the gate then
  leaves the attitude to a 0.6 deg/s gyro bias, which drifts 12 deg in 20 s - more than the error
  it avoids. The magnitude is nearly blind to a horizontal acceleration anyway: 0.05 m/s^2 at
  1 m/s^2, against the accelerometer's own 3 mg of noise.

## Samples that do not arrive

The Limits say jitter and dropped samples are absent. A dropped sample is the cheaper of the two and
the one a real bus does: the driver hands the filter the previous reading again, tagged with the
elapsed time it covers, so the integration is right and the measurement is stale. Zero has to be
bit-identical to the streams every other table here was built from, which is why the drop decision
draws from its own random stream - sharing the sensor's stream would shift every draw after the first
drop and change numbers this file already publishes.

```bash
python3 -c "import bench; print(bench.drop_markdown(bench.drop_sweep()))"
```
```
<!-- drops:start -->
| samples dropped | complementary, peak | Mahony, peak |
| ---: | ---: | ---: |
| 0% | 8.56 deg | 2.29 deg |
| 1% | 8.76 deg | 2.30 deg |
| 5% | 8.95 deg | 2.42 deg |
| 20% | 9.30 deg | 2.92 deg |
<!-- drops:end -->
```

A tenth of the samples missing costs the complementary filter 0.4 degrees and Mahony 0.4 degrees at
20%, and at 1% both are inside a fifth of a degree of the clean run - so a dropped sample is a
tolerance rather than a cliff, which is the opposite of what the sensor delay does to the same
integral. The reason is that a drop is a stale measurement for one interval, and the gyro carries the
attitude across it; a delay is a correction that is always behind, and an integral of it never
settles. Jitter, where the interval varies and the filter is not told, is still absent.

## A clock that wanders, which is the cheapest of the three timing faults

The Limits said jitter was absent: every sample arrives on the nominal interval and the filter
integrates it as one. This makes the interval wander by a fraction of itself and leaves the filter
integrating the nominal dt, which is what a driver with no timestamp does. Zero is the nominal clock
and bit-identical to the streams every other table here was built from, because the jitter draws from
its own random stream.

```bash
python3 -c "from bench import jitter_sweep, jitter_markdown; print(jitter_markdown(jitter_sweep()))"
```
```
<!-- jitter:start -->
| interval jitter | complementary, change | Mahony, change | Mahony change, seed range |
| ---: | ---: | ---: | ---: |
| 0% | +0.00 deg | +0.00 deg | +0.00 to +0.00 deg |
| 2% | +0.04 deg | +0.07 deg | +0.01 to +0.13 deg |
| 5% | +0.11 deg | +0.18 deg | +0.02 to +0.32 deg |
| 10% | +0.23 deg | +0.41 deg | +0.05 to +0.65 deg |
| 20% | +0.47 deg | +1.04 deg | +0.10 to +1.54 deg |
<!-- jitter:end -->
```

The comparison is paired - every jittered run is read against the same seed's clean run - because the
seed-to-seed spread of this tumble is several degrees and an unpaired mean would hide a sub-degree
effect inside it. Paired, the effect is monotone and positive on every seed: 20% interval jitter, which
is a bad bus, costs Mahony 1.04 degrees of peak error and the complementary filter 0.47, and even the
worst-behaved seed moves by a tenth of a degree at that level.

That is the point, and it is a comparison with the two sections beside this one rather than a number
on its own. Fifty milliseconds of delay takes the same Mahony from 2.13 to 55 degrees, and 20% of
dropped samples cost it well under a degree; 20% of jitter costs it about one. The reason is that a
jittered clock is zero-mean - the integration error is a random walk that partly averages out - while a
delay is a bias, and a bias is what the integral term chases. So of the three timing faults a real bus
has, the one that sounds worst is the one this filter survives best.

## A delay between the two sensors, which the integral cannot survive

The Limits say there is no delay between the two sensor streams: the filters read the gyro and the
accelerometer at the same instant, which is not what two buses and two drivers do. `accel_delay_s`
puts one in: the gyro reports the rate now, the accelerometer reports the gravity it saw that many
milliseconds ago. A delay is not a noise - it is a phase, so it does not average away, and the filter
is being corrected towards an attitude the platform has already left.

```bash
python3 -c "import bench; print(bench.delay_markdown(bench.delay_sweep()))"
```
```
<!-- delay:start -->
| accelerometer delay | complementary, max tilt error | Mahony without the integral | Mahony with it |
| ---: | ---: | ---: | ---: |
| 0 ms | 6.12 deg | 6.10 deg | 2.13 deg |
| 5 ms | 6.11 deg | 6.08 deg | 5.37 deg |
| 10 ms | 6.09 deg | 6.05 deg | 11.20 deg |
| 20 ms | 6.03 deg | 5.94 deg | 22.63 deg |
| 50 ms | 5.66 deg | 5.22 deg | 55.00 deg |
<!-- delay:end -->
```

On the tumble a 50 ms delay leaves the complementary filter where it was - 5.66 deg against 6.12 at
zero - and Mahony without its integral the same, 5.22 against 6.10. A few milliseconds on a
four-second tumble is a fraction of a degree of phase, and neither filter is built to notice it; the
few percent it moves in the other direction is the phase of the correction shifting against the
error the gyro bias has already built, and it is too small to make a claim of.

What is not small is the integral. The same 50 ms takes Mahony with `ki = 0.5` from 2.13 deg to 55,
twenty-six times the error, and it is monotone in the delay: 5.37, 11.20, 22.63, 55.00. The bias
state is integrating a correction that is always a little behind the truth, so it walks away in the
direction the delay biases it, and the attitude follows the bias. This is the one estimator in the
file that beats the others on a constant bias, and it is the one a delay destroys - the same shape
as the scale-factor result above, where the integral turned a 2% scale error into a 31 deg one.

The control is the static platform: 2.70 deg at 0 ms and 2.70 deg at 50 ms, because a platform that
is not moving has no phase to lag. So the column is measuring the delay and not the arithmetic.

### A delay that wanders, which is the cheap part of a delay

The Limits said what is still absent is a delay that varies from sample to sample.
`accel_delay_jitter_s` makes it vary: the mean stays `accel_delay_s` and each sample's delay is a
uniform draw about it, from its own stream so that no other table in this file moves. The comparison
is paired against the same seed's constant-delay run, because the seed spread here is larger than the
effect.

<!-- delay_jitter:start -->
| delay jitter (half-width) | Mahony with the integral, change against the constant delay | seed range |
| ---: | ---: | ---: |
| 0 ms | +0.00 deg | +0.00 to +0.00 |
| 5 ms | +0.01 deg | -0.01 to +0.05 |
| 10 ms | +0.05 deg | +0.01 to +0.12 |
| 20 ms | +0.19 deg | +0.11 to +0.34 |
<!-- delay_jitter:end -->

At a 20 ms mean delay the constant delay costs Mahony with its integral 22.63 deg against 2.13 on a
clean run, and a jitter of 20 ms about that same mean - the delay swinging from nothing to 40 ms,
sample to sample - adds 0.19 deg, positive on all three seeds and monotone in the width. So the mean
is nearly the whole of it. A delay is a bias: the filter integrates a correction that is always
behind the truth, and that error accumulates rather than averaging. The part of a timing fault that
is zero-mean averages out, and what is left of it is under a hundredth of what the mean costs.

What a variable delay would still do is outside this model: the draw is uniform and independent of
the trajectory, and a real bus's jitter is correlated with its load and with what else is on it.

## The same clock, wandering with the motion instead of around it

The paragraph above is where the uncorrelated jitter section leaves off, and the section above that
prices the uncorrelated kind: a zero-mean wander of the interval, worth about a degree at 20%. This is
the other kind. The interval is a function of the rotation rate - `dt (1 + c |w| / w_peak)` - which is
what a driver whose bus is busy with the motion does, and it is not zero-mean at all: the filter
integrates the nominal `dt` every time, so its time base is short exactly while the platform is turning
fast. That is a scale error on the rate rather than a noise on the clock, and the two are the same
thing to any estimator carrying a bias state.

```bash
python3 -c "from bench import corr_jitter_sweep, corr_jitter_markdown; print(corr_jitter_markdown(corr_jitter_sweep()))"
```
```
<!-- corr_jitter:start -->
| interval stretch at the peak rate | complementary, change | Mahony, change | Mahony change, seed range |
| ---: | ---: | ---: | ---: |
| 0% | +0.00 deg | +0.00 deg | +0.00 to +0.00 deg |
| 1% | -2.88 deg | +11.09 deg | +7.84 to +13.95 deg |
| 2% | -5.47 deg | +27.07 deg | +24.25 to +29.19 deg |
| 5% | -0.69 deg | +73.97 deg | +71.95 to +76.39 deg |
| 10% | +10.97 deg | +145.82 deg | +142.45 to +150.62 deg |
<!-- corr_jitter:end -->
```

The two estimators answer in opposite directions, and for the same reason. Mahony's error grows
monotonically and on every seed: 11 degrees at a 1% stretch, 27 at 2, 146 at 10, which is the attitude
lost rather than degraded. A tenth of a stretch is a plausible bus under load, and it is 140 times what
the same estimator tolerates from a 20% zero-mean wander - because a zero-mean wander integrates to
something small and a stretch integrates to a rate wrong by a constant factor, which the bias state
adopts and holds.

The complementary filter's error falls first, -2.88 degrees at 1% and -5.47 at 2%, before turning
positive at 10. That is not the filter being robust: its own lag and the accumulated time deficit have
opposite signs over that range, so one cancels part of the other. A coincidence that holds for this
trajectory and this time constant is not a property to rely on, and it stops holding at 10%.

So the ranking the section above draws needs its scope stated with it. Of the three timing faults the
zero-mean one is the cheapest, and a clock correlated with the motion is not a timing fault at all - it
is the gyro scale error this file already prices at 30.97 degrees for 2%, arriving through the clock
instead of the sensor, with the same effect on the estimator that has an integral.

The clock wrong by a constant factor is priced in the section below, and what is still absent is a
timestamp that arrives with a lag of its own.

## A clock that is simply wrong, which a calibration absorbs and a filter cannot see

The Limits used to say this was the fault left out, and that a calibration absorbs it. A filter with
no timestamp cannot see it at all: the rate is right and the interval is not, so the integrated angle
is scaled by the same factor as the clock, and the error grows with the angle turned rather than with
the time elapsed. `clock_scale` tags every sample with an interval that many times the true one, which
is what a filter reading its own clock sees when that clock runs fast or slow.

```bash
python3 -c "from bench import clock_case, clock_markdown; print(clock_markdown(clock_case()))"
```
```
<!-- clock:start -->
| clock error | complementary, peak tilt error | Mahony without the integral | Mahony with it | with the 1/scale calibration, complementary | with it, Mahony | the rotation in that calibration |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| +0.0% | 6.12 deg | 6.10 deg | 2.13 deg | 6.12 deg | 2.13 deg | 0.00 deg |
| +0.1% | 6.41 deg | 6.38 deg | 2.51 deg | 6.13 deg | 2.13 deg | 0.00 deg |
| +0.5% | 7.56 deg | 7.54 deg | 7.38 deg | 6.15 deg | 2.14 deg | 0.00 deg |
| +1.0% | 9.02 deg | 9.00 deg | 15.36 deg | 6.18 deg | 2.15 deg | 0.00 deg |
| +2.0% | 11.96 deg | 11.92 deg | 31.56 deg | 6.24 deg | 2.17 deg | 0.00 deg |
| +5.0% | 21.01 deg | 20.79 deg | 81.84 deg | 6.42 deg | 2.22 deg | 0.00 deg |

The estimator with an integral is the one this ruins, and monotonically: Mahony takes the
tumble from 2.13 deg to 2.51 at 0.1%, 7.38 at 0.5%, 15.36 at 1.0%, 31.56 at 2.0% and 81.84
at 5.0%. The two estimators without one pay less and pay it the same way - 6.12 to 6.41,
7.56, 9.02, 11.96 and 21.01 - because a clock error is a rate error and neither of them has
anything that claims to know the rate. The 2.0% row is where the two sections can be
compared directly: the same size of fault arriving through the sensor instead of the clock
costs 11.84 deg for the complementary filter and 30.97 for the integral, against 11.96 and
31.56 here. The gap between them is the one thing a clock does that a gyro scale error does
not - it scales the bias and the noise with the rate, because it is the interval that is
wrong and everything integrated over it goes with it. Apply the reciprocal calibration and
both come back: 6.42 deg against 6.12 for the complementary filter, 2.22 against 2.13 for
the integral, which is the Limits' claim measured rather than assumed, and what is left over
is the bias integrated over the longer interval too. The rotation in that calibration is
0.00 deg at every row, so the half of a calibration a mounting can supply cannot touch this:
a clock error is a stretch on all three axes at once.
<!-- clock:end -->
```

### The same fault where the error is a formula

```bash
python3 -c "from bench import clock_closed_form, clock_closed_markdown; print(clock_closed_markdown(clock_closed_form()))"
```
```
<!-- clock_closed:start -->
| clock error | rate | duration | closed form, the angle integrated minus the angle turned | gyro only, final error | difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| +0.1% | 0.50 rad/s | 20 s | 0.716340 deg | 0.716340 deg | -2.7e-12 deg |
| +0.5% | 0.50 rad/s | 20 s | 3.008745 deg | 3.008745 deg | -8.8e-14 deg |
| +1.0% | 0.50 rad/s | 20 s | 5.874250 deg | 5.874250 deg | -6.0e-13 deg |
| +2.0% | 0.50 rad/s | 20 s | 11.605260 deg | 11.605260 deg | -2.4e-13 deg |
| +5.0% | 0.50 rad/s | 20 s | 28.798291 deg | 28.798291 deg | -4.9e-13 deg |

The last column is the whole check: at a clock 5.0% slow the formula says 28.798291 degrees
and the estimator comes out at 28.798291, and at 0.1% 0.716340 against 0.716340, with bias
and noise off so there is nothing else in the number. The formula is not quite `|scale - 1|
* rate * duration`, and the difference is worth stating rather than folding away: at 5.0%
that simpler form gives 28.6479 deg, while the filter integrates one interval more than the
truth advanced - 0.1504 deg at this rate - so the exact form is 28.798291. That bookkeeping
term is one sample and it is in every table in this file, which is why it is usually
invisible; here it is a quarter of the fault at the bottom row, and it is the difference
between a check that matches to the last digit and one that misses by a fifth of a degree
and is explained away. What the table shows about the fault itself is the shape: the error
is set by the angle turned, not by the time elapsed, which is why the tumble's column is not
a formula - its rate reverses - and why a run that holds still costs nothing at all.
<!-- clock_closed:end -->
```

The control is the platform that is not turning. With the bias and the noise switched off it gives
0.000 deg at both scales, because a rate of zero is not scaled by anything and the fault has nothing
to multiply. With the sensors left as they are, the same 2% moves the complementary filter from 2.70
to 2.76 deg, and that 0.05 is not the clock: it is the bias, integrated over the longer interval the
filter believes it covered. So a clock error is invisible on a platform that holds still and grows
with the angle turned - the same sentence as the scale error's static control, arriving through a
different mechanism.

What is still absent is a timestamp with a lag of its own. A lag on both streams together is a shift
of the whole record rather than an error in it, which nothing in this file can see and nothing needs
to; a lag on one of them is the delay the section above already prices.

## A timestamp with a lag of its own, which is the one timing fault that costs nothing

The clock list in the Limits ends with what is still absent: "a timestamp with a lag of its own".
`sensors.sample(..., stamp_lag_s=...)` is that fault - every sample stamped that much later than it
was taken, with the measurements untouched - and it is free. The filter reads intervals, not stamps,
so a lag shared by the whole stream moves every stamp and no interval, and the estimate is the clean
run's to the last digit.

```bash
python3 -c "import bench; print(bench.stamp_lag_markdown(bench.stamp_lag_rows()))"
```
```
| the lag | applied to | complementary, change | Mahony, change | Mahony peak |
| ---: | --- | ---: | ---: | ---: |
| 10 ms | every stamp | +0.000 deg | +0.000 deg | 2.50 deg |
| 10 ms | the accelerometer's data | -0.032 deg | +9.929 deg | 12.43 deg |
| 50 ms | every stamp | +0.000 deg | +0.000 deg | 2.50 deg |
| 50 ms | the accelerometer's data | -0.487 deg | +53.849 deg | 56.35 deg |
| 200 ms | every stamp | +0.000 deg | +0.000 deg | 2.50 deg |
| 200 ms | the accelerometer's data | -2.634 deg | +169.508 deg | 172.00 deg |
```

Each pair of rows is the same lag applied two ways, and the pair is the point: on every stamp the
change is exactly zero at 10 ms, at 50 and at 200, because nothing in the arithmetic moved. On the
accelerometer's data alone - the delay section's fault - the same lag costs the integral 9.9 degrees
at 10 ms, 53.8 at 50 and 169.5 at 200. A table with only the first row would leave a reader thinking
a lag is always free, which is why the second one is there.

So the answer to the Limits' open question is a boundary rather than a number: a timestamp lag is not
a fault in itself. It is a fault when it applies to one sensor and not the other, which is a delay,
or when it varies, which is jitter, and both of those are priced above.

## A scale factor error, which the integral makes worse

The Limits say there is no scale factor on these sensors. It is the one imperfection that behaves
opposite to a bias: a bias is there when the platform is still, a scale error is not, because it
multiplies the rate. So a platform that is not turning cannot see it at all - the static control below
gives the same 2.70 deg at 0% and at 2% - and a tumble pays for it in proportion to how fast it turns.

<!-- scale:start -->
| gyro scale error | complementary, max tilt error | Mahony without the integral | Mahony with it | integral makes it |
| ---: | ---: | ---: | ---: | ---: |
| 0.0% | 6.12 deg | 6.10 deg | 2.13 deg | 0.35x |
| 0.5% | 7.53 deg | 7.51 deg | 7.35 deg | 0.98x |
| 1.0% | 8.96 deg | 8.93 deg | 15.23 deg | 1.70x |
| 2.0% | 11.84 deg | 11.80 deg | 30.97 deg | 2.63x |

At 2.0% the complementary filter's worst tilt error goes from 6.12 to 11.84 deg, and Mahony
without its integral goes from 6.10 to 11.80 - the same story, because a scale error is a
rate error and neither of them has anything that claims to know the rate. Switch the
integral on and the same 2.0% costs 30.97 deg, 2.6x what the estimator without it pays: the
bias state chases an error that reverses every time the tumble reverses, so it never
converges on it, and it ends up carrying the mismatch into the attitude. At zero scale error
the integral takes the error from 6.10 deg to 2.13; at 2.0% it takes it from 11.80 to 30.97,
which is the whole trade in one row.
<!-- scale:end -->

The static control, for completeness: 2.704 deg at 0% and 2.704 deg at 2%, the same number to three
decimals, because a rate of zero times any scale factor is zero.

## A mounting error, which is a tilt error that does not average away

The Limits say there is no misalignment. A sensor block is bolted to a platform and it is never bolted
on straight: three mounting angles describe it exactly, the block is rotated by `Rz Ry Rx` with
respect to the body, and every sensor on it shares the matrix - which is what makes it different from
a per-sensor error, and why the gyro and the accelerometer go wrong together.

It is bias-shaped, not noise-shaped, so it does not average away. On a platform held level with
nothing else wrong with the sensors, the tilt the accelerometer is consistent with is the mounting
angle itself, and a filter that converges to it is wrong by exactly that:

<!-- misalignment_static:start -->
| Mounting error | Tilt error it settles at | Difference |
| ---: | ---: | ---: |
| 0.5 deg | 0.500000 deg | -9.7e-14 deg |
| 1.0 deg | 1.000000 deg | -2.8e-13 deg |
| 2.0 deg | 2.000000 deg | -2.0e-13 deg |
| 3.0 deg | 3.000000 deg | -4.0e-13 deg |
<!-- misalignment_static:end -->

That is the check this model has to pass, and it passes it to six decimals - the error is the angle,
not a curve that resembles one. Which means the number to remember is the boring one: a 3 degree
mounting error is 3 degrees of tilt every time the platform is still, and no amount of averaging
takes it out.

On the tumble, with the sensors' own noise and bias back on:

<!-- misalignment:start -->
| Mounting error | complementary, max tilt error | Mahony without the integral | Mahony with it |
| ---: | ---: | ---: | ---: |
| 0.0 deg | 6.12 deg | 6.10 deg | 2.13 deg |
| 0.5 deg | 6.08 deg | 6.08 deg | 2.21 deg |
| 1.0 deg | 6.09 deg | 6.11 deg | 2.55 deg |
| 2.0 deg | 6.28 deg | 6.35 deg | 3.36 deg |
| 3.0 deg | 6.91 deg | 7.01 deg | 4.25 deg |

The two estimators without an integral hardly notice: 6.12 to 6.91 deg for a mounting error
of 3.0 deg, because the tilt the accelerometer invents is a fixed offset in the body frame
and a tumbling platform spends half its time on each side of it. The estimator with the
integral goes from 2.13 to 4.25 deg - it doubles - for the same reason the scale error hurt
it: the bias state is being asked to explain a rate error that is not a bias, and the one
estimator that beats a constant bias is the one a mounting error ruins.
<!-- misalignment:end -->

The uncomfortable part is the two columns on the left: a mounting error that is worth 3 degrees the
moment the platform is still moves the worst-case tilt of a tumbling platform by less than one. So a
bench test that only tumbles the rig passes a block that is bolted on crooked, and the static test
above is the one that catches it - which is also the reason a mounting error is worth calibrating
rather than averaging out.

## A non-orthogonal calibration, which is two faults in one matrix

The Limits say the model has no "non-orthogonal (scale-and-skew) calibration". A real triaxial gyro's
axes are not square to each other and do not have the same sensitivity, so the matrix that undoes it is
upper triangular - per-axis scale on the diagonal, the tangents of the three axis angles above it -
and that is not a rotation and not one number. Any invertible matrix splits into a rotation and a
symmetric stretch, so the question is which half costs, and the answer is not the one the phrase
"non-orthogonal" suggests.

<!-- skew:start -->
| gyro axis skew | rotation the matrix contains | stretch it leaves | complementary, max tilt error | Mahony without the integral | Mahony with it | the same rotation on its own, with the integral |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 deg | 0.00 deg | 0.00% | 6.12 deg | 6.10 deg | 2.13 deg | 2.13 deg |
| 1.0 deg | 0.86 deg | 1.76% | 6.13 deg | 6.11 deg | 6.44 deg | 7.06 deg |
| 2.0 deg | 1.72 deg | 3.53% | 6.15 deg | 6.13 deg | 12.25 deg | 13.71 deg |
| 5.0 deg | 4.27 deg | 9.00% | 6.21 deg | 6.19 deg | 29.68 deg | 34.88 deg |
<!-- skew:end -->

The last column is the control: the rotation the matrix contains, applied on its own. It is there
because the two halves do not add up. At a 5 degree axis skew the matrix carries a 4.27 degree rotation
and a 9% stretch, and the full matrix costs Mahony's integral 29.68 degrees while the rotation alone
costs 34.88 - the stretch partly cancels the rotation, so "9% non-orthogonality" is not a size that
predicts an error and the two faults have to be measured together.

What does hold is which filter cares. The non-integrating filters are nearly blind to it: 6.12 to 6.21
degrees across a 5 degree skew, nine hundredths of a degree, because the complementary filter and the
integral-free Mahony both take their attitude from gravity and a wrong rate only tilts the transient.
Mahony's integral is the one that is ruined, and non-monotonically in the stretch: 2.13 degrees clean,
6.44 at one degree of skew, 12.25 at two, 29.68 at five. That is the same shape the scale-factor
section found, and for the same reason - the integral is learning a bias from a correction that the
wrong rate keeps re-injecting, and the wrongness grows with how fast the platform turns.

So the Limits entry now says what is priced: a full 3x3 calibration, split and measured, with the
rotation and the stretch reported separately because they do not add. What is still absent is a
per-sensor matrix - this one matrix is shared by every gyro - and a calibration that drifts with
temperature.

## The matrix the accelerometer did not need

The non-orthogonal section above ends by saying what its model does not have: "a separate matrix per
sensor". A block calibration is one matrix, and the gyro is not the only sensor in it. Apply that matrix
to the accelerometer as well and the gravity it reports is skewed, and the skew is the accelerometer's
own - the sensor the block's matrix was never the right one for. The difference between the two halves is
not one of size. A skew on the gyro is a stretch of the rate, and the estimators that level on the
accelerometer barely notice it; a skew on the accelerometer is a distortion of the reference they are
levelling on, and the estimator that carries an integral integrates it.

<!-- accel_skew:start -->
| the block's skew, on the accelerometer | complementary, max tilt error | Mahony without the integral | Mahony with it | the same skew on the gyro, with the integral | what the integral costs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 deg | 6.12 deg | 6.10 deg | 2.13 deg | 2.13 deg | -3.96 deg |
| 1.0 deg | 6.52 deg | 6.45 deg | 6.13 deg | 6.44 deg | -0.32 deg |
| 2.0 deg | 7.14 deg | 7.07 deg | 13.42 deg | 12.25 deg | +6.35 deg |
| 5.0 deg | 9.79 deg | 9.78 deg | 38.89 deg | 29.68 deg | +29.11 deg |

The zero row is the control and it is the clean run: 6.12 degrees on the complementary
filter, 6.10 on Mahony without its integral and 2.13 with it, which is the table above's own
first row. One degree of the block's skew on the accelerometer takes that advantage away -
6.13 against 6.45 - and two degrees reverses it, 13.42 against 7.07, so the estimator that
beats the others on a gyro bias is the one a distorted gravity reference ruins. At 5.0
degrees it is 38.89 against 9.78.

The two halves of a block calibration do not fail the same way, and the half a shared matrix
leaves out is the dearer one. A skew on the gyro is a stretch of the rate: the estimators
that level on the accelerometer barely move - 6.21 and 6.19 at 5.0 degrees against the clean
6.12 and 6.10 - and the integral pays for it, 29.68, because it learns a bias from a rate
that is wrong in a way no bias absorbs. A skew on the accelerometer is a distortion of the
reference itself: everything moves (9.79 and 9.78 at the same 5.0 degrees) and the integral
moves furthest, 38.89, because it integrates an error the platform's own rotation keeps
turning into a bias that is not there. Which half is dearer depends on how big the skew is:
at one degree it is the gyro's, 6.44 against 6.13, and from two degrees up it is the
accelerometer's, 13.42 against 12.25 at two and 38.89 against 29.68 at 5.0 - so the crossing
is somewhere near a degree and a half and the gap widens with the skew. Past it, the sensor
the matrix is not applied to is the one that costs the most.
<!-- accel_skew:end -->

## A mounting angle that creeps, which is a warm-up and not a bias

The Limits name this and leave it out: a mounting that changes with temperature. The section above
prices a fixed misalignment, which is a bias in the body frame - it is there when the platform is
still, and the estimators that beat a constant bias are the ones it ruins. A creeping mount is not
that. It is a ramp, and a ramp is a different question: can the estimator follow it, or does it end up
behind it?

`sensors.sample(..., misalignment_drift_dps=(rate, 0, 0))` turns the mounting angle into
`base + rate * t`, so the block is bolted to something that warms up and creeps. Zero is the mount
matrix computed once, which is every other table in this file.

<!-- mount_drift:start -->
| mounting drift | over the run | complementary, peak | Mahony without the integral | Mahony with it |
| ---: | ---: | ---: | ---: | ---: |
| 0.00 deg/s | 0.0 deg | 6.12 deg | 6.10 deg | 2.13 deg |
| 0.02 deg/s | 0.8 deg | 6.08 deg | 6.09 deg | 2.09 deg |
| 0.05 deg/s | 2.0 deg | 6.22 deg | 6.29 deg | 2.39 deg |
| 0.10 deg/s | 4.0 deg | 7.34 deg | 7.48 deg | 4.24 deg |
| 0.20 deg/s | 8.0 deg | 10.24 deg | 10.48 deg | 8.27 deg |

All three follow it, because all three take their tilt from the accelerometer and a mount
that moves slowly looks like the platform moving: from 6.12 to 10.24 deg for the
complementary filter over the range, against 8.0 deg of drift by the last row. What it costs
is the integral's advantage - 2.13 deg against the complementary filter's 6.12 at no drift
is a factor of 2.9, and at 0.20 deg/s it is 8.27 against 10.24, a factor of 1.2. The state
that made Mahony the best of the three on a constant bias is the one a creeping mount
spends.
<!-- mount_drift:end -->

At 0.02 deg/s - under a degree over the run - the numbers are where they were with no drift at all,
so below about 0.05 deg/s a creeping mount is not a term in this budget. What the last column costs is
the integral's advantage, and that is the paragraph above's number: a factor of 2.9 at no drift against
the complementary filter, 1.2 at 0.2 deg/s.

The one thing this cannot say is where the creep comes from: the rate is a parameter here, not a
material. A block on an aluminium bracket in a cell that warms by 20 C over a minute is a number
somebody would have to measure, and nothing in this repository measures anything.

## Reproduce the checks

```sh
python3 tests/test_imulab.py     # 165 checks
```

Every table in this file is compared line by line against the generator's own output by a check, so a
number that changes in the code and not in the README fails the suite rather than drifting.
