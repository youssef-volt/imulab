"""Checks that the quaternion algebra and the estimators behave as the README says.

Run with:  python3 tests/test_imulab.py
"""

from __future__ import annotations

import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import bench
from imulab import filters, motion, quat, sensors

ran = [0]


def check(name, cond, detail=""):
    ran[0] += 1
    if not cond:
        raise AssertionError("%s %s" % (name, detail))
    print("ok   %s" % name)


q = quat.from_euler(0.3, -0.2, 0.1)
check("a quaternion from euler angles is a unit quaternion", abs(sum(c * c for c in q) - 1.0) < 1e-12)
check("a quaternion and its conjugate are the inverse rotation",
      quat.angle_between_deg(quat.multiply(q, quat.conjugate(q)), quat.identity()) < 1e-9)
check("the angle between an attitude and itself is zero", quat.angle_between_deg(q, q) < 1e-9)
check("a 90 degree yaw is 90 degrees from identity",
      abs(quat.angle_between_deg(quat.from_euler(math.pi / 2, 0.0, 0.0), quat.identity()) - 90.0) < 1e-9)
# a constant body rate integrated for one second is the rotation it names
q2 = quat.identity()
for _ in range(200):
    q2 = quat.integrate_body_rate(q2, (0.0, 0.0, math.pi / 2), 0.005)
check("integrating a 90 deg/s body rate for a second is a 90 degree turn",
      abs(quat.angle_between_deg(q2, quat.from_euler(math.pi / 2, 0.0, 0.0))) < 1e-9)

# the accelerometer at rest reads gravity turned into the body frame, and its norm is g
for name, traj in motion.TRAJECTORIES.items():
    s = sensors.sample(traj, hz=50.0)
    worst = max(abs(math.sqrt(sum(c * c for c in r["accel"])) - motion.G) for r in s["rows"][:50])
    check("the accelerometer norm is g on the %s" % name, worst < 0.2, worst)

# the correction turns the estimate towards the measurement: the sign is checked, not assumed
q_true = quat.from_euler(0.0, 0.2, -0.15)
a = motion.gravity_body(q_true)
q_est = quat.identity()
for _ in range(200):
    e = filters._error_axis(q_est, a)
    q_est = quat.integrate_body_rate(q_est, [2.0 * c for c in e], 0.005)
check("the gravity correction pulls the estimate onto the truth",
      quat.angle_between_deg(q_est, q_true) < 5.0, quat.angle_between_deg(q_est, q_true))

rows = bench.error_table()
by = {(r["trajectory"], r["estimator"]): r for r in rows}
gyro_static = by[("static", "gyro only")]["final_deg"]
comp_static = by[("static", "complementary, tau = 1 s")]["final_deg"]
check("the gyro alone drifts on a held tilt", gyro_static > 10.0, gyro_static)
check("the complementary filter holds a held tilt to a few degrees", comp_static < 3.0, comp_static)
check("Mahony beats both on a tumble",
      by[("tumble", "Mahony, kp = 2, ki = 0.5")]["rms_deg"] < by[("tumble", "complementary, tau = 1 s")]["rms_deg"])
check("yaw is worse than tilt for every estimator that uses the accelerometer",
      by[("yaw", "complementary, tau = 1 s")]["rms_deg"] > by[("static", "complementary, tau = 1 s")]["rms_deg"])

noise = bench.noise_sweep()
# the low end is not monotone: at 0.05 deg/s/sqrt(Hz) the integral term's own noise-driven bias
# estimate is worse than at 0.2, so the check is about the trend above it and about the endpoints
check("the noisiest gyro is worse than the quietest", noise["gyro"][-1]["rms_deg"] > noise["gyro"][0]["rms_deg"])
check("above 0.2 deg/s/sqrt(Hz) more gyro noise costs error, monotonically",
      all(b["rms_deg"] > a["rms_deg"] for a, b in zip(noise["gyro"][1:], noise["gyro"][2:])))
check("more accelerometer noise costs error, monotonically",
      all(b["rms_deg"] > a["rms_deg"] for a, b in zip(noise["accel"], noise["accel"][1:])))

bias = bench.bias_sweep()
check("a larger gyro bias costs the complementary filter error, monotonically",
      all(b["complementary_rms_deg"] > a["complementary_rms_deg"] for a, b in zip(bias, bias[1:])))

readme = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "README.md")).read()
for block, md in (("errors", bench.md_error(rows)), ("noise", bench.md_noise(noise)),
                  ("bias", bench.md_bias(bias))):
    for line in md.splitlines():
        check("the README quotes the %s table" % block, line in readme, line)

# the magnetometer: what it adds, and the bias it brings
_hard = bench.hard_iron_sweep()
check("the hard-iron sweep is five offsets",
      [r["offset_ut"] for r in _hard] == [0.0, 2.0, 5.0, 10.0, 20.0])
check("the heading error grows with the offset, monotonically",
      all(b["mag_final_deg"] > a["mag_final_deg"] for a, b in zip(_hard, _hard[1:])))
check("and it lands on the closed form atan(h / H_h)",
      all(abs(r["mag_final_deg"] - r["predicted_deg"]) < 2.0 for r in _hard), _hard)
check("the filter with no magnetometer is blind to that offset, not wrong by it",
      all(abs(r["complementary_final_deg"] - _hard[0]["complementary_final_deg"]) < 0.1 for r in _hard))
# an offset along the field rather than across it does not turn the heading at all
_along = sensors.sample(motion.TRAJECTORIES["static"], hz=200.0, hard_iron_ut=(10.0, 0.0, 0.0))
check("an offset along the field is invisible to the heading",
      filters.summarise(filters.run(_along, kind="mag", tau_s=1.0, tau_mag_s=1.0))["final_deg"] < 2.0)

_by = {(r["trajectory"], r["estimator"]): r for r in rows}
check("the magnetometer is the best estimator on the held tilt",
      _by[("static", "magnetometer, tau = 1 s")]["final_deg"]
      < _by[("static", "complementary, tau = 1 s")]["final_deg"])
check("and on the tumble",
      _by[("tumble", "magnetometer, tau = 1 s")]["rms_deg"]
      < _by[("tumble", "complementary, tau = 1 s")]["rms_deg"])

check("the README quotes the hard-iron table",
      all(line in readme for line in bench.hard_iron_markdown(_hard).splitlines()))


# what Mahony's integral learns: the bias itself
_bias_est = bench.bias_estimate_case()
check("the bias estimate is measured at four biases",
      [r["bias_dps"] for r in _bias_est] == [0.2, 0.5, 1.0, 2.0])
check("the integral recovers the bias it was given",
      all(r["err_dps"] < 0.2 for r in _bias_est), _bias_est)
check("and the error does not grow with the bias",
      _bias_est[-1]["err_dps"] < 2.0 * _bias_est[0]["err_dps"], _bias_est)
check("the middle biases settle inside a tenth within the run",
      all(r["settled_s"] is not None for r in _bias_est[1:3]), _bias_est)
check("the README quotes the bias estimate table",
      all(line in readme for line in bench.bias_estimate_markdown(_bias_est).splitlines()))


# --- a bias that walks, and the integral that is supposed to learn it --------------------
_a = sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0)
_b = sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0, gyro_bias_walk_dps_sqrt_s=0.0)
check("the walk is off by default and the sensor stream is bit for bit the same",
      _a["rows"][50]["gyro"] == _b["rows"][50]["gyro"] and "bias_trace_rad" not in _a)

_walk_rows = bench.bias_walk_case(walks=(0.0, 0.05))
check("a constant bias settles and a walking one never does",
      _walk_rows[0]["settled_s"] is not None and _walk_rows[1]["settled_s"] is None
      and _walk_rows[1]["err_dps"] > _walk_rows[0]["err_dps"], _walk_rows)

_all_walk = bench.bias_walk_case()
_walk_errs = [r["err_dps"] for r in _all_walk]
check("the bias error grows with the walk", _walk_errs == sorted(_walk_errs), _walk_errs)
check("and the largest walk tested is several times the constant-bias error",
      _walk_errs[-1] > 3.0 * _walk_errs[0], _walk_errs)
check("the README quotes the whole bias-walk table",
      all(line in readme for line in
          bench.bias_walk_markdown(_all_walk).splitlines() if line.startswith("|")))


# --- an accelerating platform: the accelerometer cannot tell it from gravity
_lin = bench.linear_accel_case()
check("with a perfect gyro the filter lands on the apparent tilt",
      all(abs(r["clean_final_deg"] - r["apparent_tilt_deg"]) < 0.1 for r in _lin), _lin)
check("the false tilt is atan(a/g) and grows with the acceleration",
      all(_lin[i]["apparent_tilt_deg"] < _lin[i + 1]["apparent_tilt_deg"] for i in range(len(_lin) - 1))
      and abs(_lin[1]["apparent_tilt_deg"] - 5.82) < 0.05, [r["apparent_tilt_deg"] for r in _lin])
check("a gyro alone cannot see it and drifts the same amount whatever the platform does",
      max(r["gyro_only_final_deg"] for r in _lin) - min(r["gyro_only_final_deg"] for r in _lin) < 0.1,
      [r["gyro_only_final_deg"] for r in _lin])
check("the two errors cross between one and two metres per second squared",
      _lin[1]["final_deg"] < _lin[1]["gyro_only_final_deg"]
      and _lin[2]["final_deg"] > _lin[2]["gyro_only_final_deg"], _lin)
check("the README quotes the linear-acceleration table in full",
      bench.linear_accel_markdown(_lin) in readme)


# a magnitude gate on the accelerometer, priced: it is worse everywhere, and the control says why
_gate = bench.gate_case()
check("a magnitude gate makes every accelerating case worse than no gate",
      all(r["gated_deg"] > r["ungated_deg"] for r in _gate["rows"]),
      [(r["ungated_deg"], r["gated_deg"]) for r in _gate["rows"]])
check("and it costs more the harder the platform accelerates, because the drift has longer to run",
      _gate["rows"][2]["gated_deg"] - _gate["rows"][2]["ungated_deg"]
      > _gate["rows"][0]["gated_deg"] - _gate["rows"][0]["ungated_deg"],
      [r["gated_deg"] - r["ungated_deg"] for r in _gate["rows"]])
check("the magnitude signal is the quadrature term, sqrt(g^2 + a^2) - g",
      all(abs(r["magnitude_change_mps2"]
              - (math.sqrt(9.80665 ** 2 + r["accel_mps2"] ** 2) - 9.80665)) < 1e-9
          for r in _gate["rows"]), [r["magnitude_change_mps2"] for r in _gate["rows"]])
check("and a^2/2g is that to leading order: within 2% at 1 m/s^2, and short of it at 5",
      abs(_gate["rows"][0]["magnitude_change_mps2"]
          - _gate["rows"][0]["accel_mps2"] ** 2 / (2.0 * 9.80665)) < 0.02 * 0.051
      and _gate["rows"][2]["accel_mps2"] ** 2 / (2.0 * 9.80665)
      > _gate["rows"][2]["magnitude_change_mps2"],
      [r["magnitude_change_mps2"] for r in _gate["rows"]])
check("a stationary platform still converges under every gate threshold, even the tightest",
      all(abs(c["final_deg"] - _gate["ungated_static_deg"]) < 0.3 for c in _gate["control"]),
      (_gate["ungated_static_deg"], [c["final_deg"] for c in _gate["control"]]))
check("the README quotes both gate tables in full",
      bench.gate_markdown(_gate) in readme and bench.gate_control_markdown(_gate) in readme)


# --- a gyro scale factor error, and the integral that amplifies it --------------------------
_scale = bench.scale_case()
_by = {r["scale_pct"]: r for r in _scale}
_static = bench.scale_static_control(0.02)
check("a scale error is invisible on a platform that is not turning",
      abs(_static["0.000"] - _static["2.000"]) < 1e-9, _static)
check("on the tumble it grows with the scale error, for the filters with no integral",
      all(a["complementary_max_deg"] < b["complementary_max_deg"]
          for a, b in zip(_scale, _scale[1:])), _scale)
check("without its integral Mahony pays what the complementary filter pays, to a hundredth",
      all(abs(r["no_integral_max_deg"] - r["complementary_max_deg"]) < 0.05 for r in _scale), _scale)
check("with it, the same 2% costs more than twice as much as without",
      _by[2.0]["integral_ratio"] > 2.0 and _by[0.0]["integral_ratio"] < 0.5, _scale)
check("the README quotes the scale-factor table the code produces",
      all(line in readme for line in bench.scale_markdown(_scale).splitlines()
          if line.startswith("|")))

_mis = bench.misalignment_case()
_mis_static = bench.misalignment_static()
check("a level platform with a mounting error settles at exactly the mounting angle",
      all(abs(r["difference_deg"]) < 1e-9 for r in _mis_static), _mis_static)
check("the mounting matrix is a rotation: orthonormal rows, determinant one",
      abs(sensors.misalignment_matrix((0.7, -1.3, 2.1))[0][0] ** 2
          + sensors.misalignment_matrix((0.7, -1.3, 2.1))[0][1] ** 2
          + sensors.misalignment_matrix((0.7, -1.3, 2.1))[0][2] ** 2 - 1.0) < 1e-12
      and abs(sensors.misalignment_matrix((0.0, 0.0, 0.0))[1][1] - 1.0) < 1e-15)
check("no misalignment is the sensor streams every other table was built from",
      [r["gyro"] for r in sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0)["rows"]]
      == [r["gyro"] for r in sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0,
                                            misalignment_deg=(0.0, 0.0, 0.0))["rows"]])
check("the mounting error costs the integral-bearing estimator the most",
      _mis[-1]["integral_max_deg"] > 1.5 * _mis[0]["integral_max_deg"]
      and _mis[-1]["complementary_max_deg"] < 1.2 * _mis[0]["complementary_max_deg"], _mis)
check("the README quotes the misalignment tables the code produces",
      all(line in readme for line in
          (bench.misalignment_markdown(_mis) + "\n"
           + bench.misalignment_static_markdown(_mis_static)).splitlines()
          if line.startswith("|")))

_delay = bench.delay_sweep()
check("a delay is invisible to the filters without an integral and ruinous to the one with it",
      abs(_delay[-1]["complementary_max_deg"] - _delay[0]["complementary_max_deg"])
      < 0.1 * _delay[0]["complementary_max_deg"]
      and _delay[-1]["integral_max_deg"] > 10.0 * _delay[0]["integral_max_deg"], _delay)
check("the delay is monotone in the estimator that has a bias state",
      all(_delay[i]["integral_max_deg"] < _delay[i + 1]["integral_max_deg"]
          for i in range(len(_delay) - 1)),
      [round(r["integral_max_deg"], 2) for r in _delay])
_delay_static = bench.delay_static_control()
check("a delay on a platform that is not moving changes nothing",
      abs(_delay_static["0"] - _delay_static["50"]) < 1e-9, _delay_static)
check("the README quotes the delay table",
      all(line in readme for line in bench.delay_markdown(_delay).splitlines()
          if line.startswith("|")))
check("no delay is the sensor streams every other table was built from",
      [r["accel"] for r in sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0)["rows"]]
      == [r["accel"] for r in sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0,
                                             accel_delay_s=0.0)["rows"]])

_drops = bench.drop_sweep()
check("dropping no samples is bit-identical to the streams every other table was built from",
      [r["gyro"] for r in sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0, drop_prob=0.0)["rows"]]
      == [r["gyro"] for r in sensors.sample(motion.TRAJECTORIES["tumble"], hz=200.0)["rows"]])
check("a dropped sample costs both filters a little and neither of them a cliff",
      all(b["complementary_deg"] > a["complementary_deg"]
          and b["mahony_deg"] > a["mahony_deg"] for a, b in zip(_drops, _drops[1:]))
      and _drops[-1]["complementary_deg"] - _drops[0]["complementary_deg"] < 1.5
      and _drops[-1]["mahony_deg"] - _drops[0]["mahony_deg"] < 1.0, _drops)
check("and at one percent it is inside a fifth of a degree of the clean run",
      _drops[1]["complementary_deg"] - _drops[0]["complementary_deg"] < 0.2
      and _drops[1]["mahony_deg"] - _drops[0]["mahony_deg"] < 0.2, _drops)
check("the README quotes the drop table",
      all(line in readme for line in bench.drop_markdown(_drops).splitlines()
          if line.startswith("|")))

_jit = bench.jitter_sweep()
check("a jitter of zero is the clean stream, draw for draw",
      all(a["gyro"] == b["gyro"] and a["accel"] == b["accel"]
          for a, b in zip(sensors.sample(motion.TRAJECTORIES["tumble"], hz=100, seed=0)["rows"],
                          sensors.sample(motion.TRAJECTORIES["tumble"], hz=100, jitter_frac=0.0,
                                         seed=0)["rows"])))
check("and a jittered clock moves the paired error upwards on every seed, monotonically in the jitter",
      all(r["mahony_delta_min_deg"] > 0.0 for r in _jit[1:])
      and all(b["mahony_delta_deg"] > a["mahony_delta_deg"] for a, b in zip(_jit, _jit[1:])), _jit)
check("the README quotes the jitter table",
      all(line in readme for line in bench.jitter_markdown(_jit).splitlines()
          if line.startswith("|")))

# --- a delay that wanders, which is the cheap part of a delay ------------------------------
_djit = bench.delay_jitter_sweep()
check("a zero half-width leaves the constant-delay run exactly where it was",
      _djit[0]["delta_deg"] == 0.0 and _djit[0]["delta_max_deg"] == 0.0, _djit[0])
check("jitter about a mean delay is positive on every seed once it is wide enough",
      all(r["delta_min_deg"] > 0.0 for r in _djit if r["jitter_ms"] >= 10.0),
      [(r["jitter_ms"], r["delta_min_deg"]) for r in _djit])
check("and it stays small against what the mean delay costs",
      _djit[-1]["delta_deg"] < 0.5, _djit[-1])
check("the README quotes the delay-jitter table",
      all(line in readme for line in bench.delay_jitter_markdown(_djit).splitlines()
          if line.startswith("|")))

# --- a non-orthogonal calibration, which is two faults in one matrix -----------------------
_m = sensors.calibration_matrix(skew_deg=(2.0, 2.0, 2.0))
_parts = sensors.polar_parts(_m)
import numpy as _np
_R = _np.array(_parts["rotation"], dtype=float)
_S = _np.array(_parts["stretch"], dtype=float)
check("the rotation and the stretch multiply back to the calibration",
      float(_np.abs(_R @ _S - _np.array(_m)).max()) < 1e-12)
check("the rotation is a rotation", float(_np.abs(_R @ _R.T - _np.eye(3)).max()) < 1e-12)
check("and the stretch is symmetric", float(_np.abs(_S - _S.T).max()) < 1e-12)
_diag = sensors.polar_parts(sensors.calibration_matrix(scale_pct=0.02))
check("a diagonal calibration contains no rotation and a two per cent stretch",
      _diag["rotation_deg"] < 1e-9 and abs(max(_diag["stretch_pct"]) - 2.0) < 1e-9,
      (_diag["rotation_deg"], _diag["stretch_pct"]))
_sk = bench.skew_case()
check("a skew costs the integrating filter far more than the non-integrating ones",
      _sk[-1]["integral_max_deg"] > 4.0 * _sk[-1]["no_integral_max_deg"],
      (_sk[-1]["integral_max_deg"], _sk[-1]["no_integral_max_deg"]))
check("and the rotation inside the matrix costs more on its own than the whole matrix does",
      all(r["rotation_only_integral_deg"] > r["integral_max_deg"] for r in _sk[1:]),
      [(r["rotation_only_integral_deg"], r["integral_max_deg"]) for r in _sk[1:]])
check("the README quotes the skew table",
      all(line in readme for line in bench.skew_markdown(_sk).splitlines()
          if line.startswith("|")))

_soft = sensors.soft_iron_rows()
_rot = sensors.soft_iron_rotation_rows()
check("an ellipsoid fit recovers a hard-iron offset to a hundredth of a microtesla",
      all(r["offset_ut"][0] > 9.9 and abs(r["offset_ut"][1] + 4.0) < 0.1 for r in _soft),
      [r["offset_ut"] for r in _soft])
check("and takes a nine degree direction error to nothing on a tumble",
      _soft[-1]["median_before_deg"] > 9.0 and _soft[-1]["median_after_deg"] < 0.05,
      (_soft[-1]["median_before_deg"], _soft[-1]["median_after_deg"]))
check("but a yaw-only rotation leaves the offset twelve microtesla out, and the fix is worse than none",
      _rot[-1]["offset_error_ut"] > 10.0
      and _rot[-1]["median_after_deg"] > _rot[-1]["median_before_deg"],
      (_rot[-1]["offset_error_ut"], _rot[-1]["median_before_deg"], _rot[-1]["median_after_deg"]))
check("a small tumble is still enough: the fit needs the three directions, not a large angle",
      _rot[1]["median_after_deg"] < 0.05, _rot[1])
check("the README quotes both calibration tables",
      all(line in readme for line in
          (sensors.soft_iron_markdown(_soft) + "\n" + sensors.soft_iron_rotation_markdown(_rot)).splitlines()
          if line.startswith("|")))

# --- a mounting angle that creeps -----------------------------------------------------------
_drift = bench.drift_case()
check("zero drift is the mount matrix computed once, so the clean run is untouched",
      abs(_drift[0]["complementary_max_deg"] - 6.12) < 0.05, _drift[0]["complementary_max_deg"])
check("a slow creep is followed: under a degree of drift costs nothing",
      _drift[1]["complementary_max_deg"] < _drift[0]["complementary_max_deg"] + 0.2,
      (_drift[0]["complementary_max_deg"], _drift[1]["complementary_max_deg"]))
check("and a fast one is not: the error grows with the drift, monotone from 0.05 deg/s",
      all(b["complementary_max_deg"] > a["complementary_max_deg"]
          for a, b in zip(_drift[2:], _drift[3:])),
      [round(r["complementary_max_deg"], 2) for r in _drift])
_first, _last = _drift[0], _drift[-1]
check("the integral's advantage over the complementary filter falls from 2.9x to 1.2x",
      abs(_first["complementary_max_deg"] / _first["integral_max_deg"] - 2.87) < 0.05
      and abs(_last["complementary_max_deg"] / _last["integral_max_deg"] - 1.24) < 0.05,
      (round(_first["complementary_max_deg"] / _first["integral_max_deg"], 2),
       round(_last["complementary_max_deg"] / _last["integral_max_deg"], 2)))
check("the README quotes the drift table, row for row",
      bench.drift_markdown(_drift).split("\n\n")[0] in readme)

# --- a clock that wanders with the motion, which is a rate scale error and not a noise
_traj = motion.TRAJECTORIES["tumble"]
_clean = sensors.sample(_traj, hz=200.0, seed=0)
_same = sensors.sample(_traj, hz=200.0, seed=0, jitter_correlated_frac=0.0)
check("a stretch of zero is the clean stream, draw for draw",
      _clean["rows"] == _same["rows"] and _clean["dt"] == _same["dt"])
_corr = bench.corr_jitter_sweep(seeds=(0, 1, 2))
_deltas = [r["mahony_delta_deg"] for r in _corr]
check("the correlated clock is monotone in the stretch and zero at zero",
      _deltas[0] == 0.0 and all(b > a for a, b in zip(_deltas, _deltas[1:])), _deltas)
check("and it costs every seed, not only the mean",
      all(r["mahony_min_delta_deg"] > 0.0 for r in _corr[1:]),
      [r["mahony_min_delta_deg"] for r in _corr])
_uniform = bench.jitter_sweep(jitters=(0.20,), seeds=(0, 1, 2))[0]
check("a tenth of a stretch is far worse than a fifth of uniform wander",
      _corr[-1]["mahony_delta_deg"] > 50.0 * _uniform["mahony_delta_deg"],
      (_corr[-1]["mahony_delta_deg"], _uniform["mahony_delta_deg"]))
check("the README quotes the correlated clock table",
      all(line in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                    "README.md")).read()
          for line in bench.corr_jitter_markdown(_corr).splitlines() if line.startswith("|")))

# --- a clock that is simply wrong, which a calibration absorbs and a rotation cannot -----------
_clock = bench.clock_case()
_clean_clock = sensors.sample(_traj, hz=200.0, seed=1)
_same_clock = sensors.sample(_traj, hz=200.0, seed=1, clock_scale=1.0)
check("a clock scale of one is the clean stream, draw for draw, with no interval added to the rows",
      _clean_clock["rows"] == _same_clock["rows"] and "dt" not in _clean_clock["rows"][1])
_int = [r["integral_max_deg"] for r in _clock]
check("the integral's error grows with the clock error at every row",
      all(b > a for a, b in zip(_int, _int[1:])), [round(x, 2) for x in _int])
check("every row is worse than the clean run for the estimator without an integral too",
      all(r["complementary_max_deg"] > _clock[0]["complementary_max_deg"] for r in _clock[1:]),
      [round(r["complementary_max_deg"], 2) for r in _clock])
check("and the integral, which wins the clean tumble by 2.9x, ends up the worst of the three",
      _clock[0]["complementary_max_deg"] / _clock[0]["integral_max_deg"] > 2.5
      and _clock[-1]["integral_max_deg"] / _clock[-1]["complementary_max_deg"] > 3.0,
      (_clock[-1]["integral_max_deg"], _clock[-1]["complementary_max_deg"]))
check("the reciprocal calibration takes the integral back to the clean run",
      abs(_clock[-1]["calibrated_integral_max_deg"] - _clock[0]["integral_max_deg"]) < 0.2,
      (_clock[-1]["calibrated_integral_max_deg"], _clock[0]["integral_max_deg"]))
check("and the complementary filter with it",
      abs(_clock[-1]["calibrated_complementary_max_deg"] - _clock[0]["complementary_max_deg"]) < 0.5,
      (_clock[-1]["calibrated_complementary_max_deg"], _clock[0]["complementary_max_deg"]))
check("the calibration a clock error needs has no rotation in it, at any row",
      all(r["calibration_rotation_deg"] < 1e-9 for r in _clock))
check("the same size of fault arriving through the sensor is within a degree of the clock's, both columns",
      abs(_clock[-2]["sensor_side_integral_max_deg"] - _clock[-2]["integral_max_deg"]) < 1.0
      and abs(_clock[-2]["sensor_side_complementary_max_deg"]
              - _clock[-2]["complementary_max_deg"]) < 1.0,
      (_clock[-2]["sensor_side_integral_max_deg"], _clock[-2]["integral_max_deg"]))
_closed = bench.clock_closed_form()
check("the closed form of a level constant-rate run is the error to a millionth of a degree",
      all(abs(r["difference_deg"]) < 1e-6 for r in _closed), [r["difference_deg"] for r in _closed])
check("and the exact form is the simpler formula plus the one interval the filter also integrates",
      all(abs(r["closed_form_deg"] - (r["formula_deg"] + r["lead_deg"])) < 1e-9 for r in _closed),
      [(r["closed_form_deg"], r["formula_deg"] + r["lead_deg"]) for r in _closed])
_static_clock = bench.clock_static_control()
check("a platform that is not turning cannot see a clock error at all",
      _static_clock["quiet, 1.00"] == 0.0 and _static_clock["quiet, 1.02"] == 0.0, _static_clock)
check("with the bias left in, the same 2% moves the static run by a twentieth of a degree or less",
      0.0 < _static_clock["with the bias, 1.02"] - _static_clock["with the bias, 1.00"] < 0.1,
      _static_clock)
check("the README quotes the clock table and the paragraph that reads it",
      bench.clock_markdown(_clock) in readme)
check("and the closed-form table and its paragraph", bench.clock_closed_markdown(_closed) in readme)
check("the README quotes the static control's two numbers",
      ("%.2f" % _static_clock["with the bias, 1.00"]) in readme
      and ("%.2f" % _static_clock["with the bias, 1.02"]) in readme, _static_clock)

# --- every block in the README is one the generator writes, and one of each ---------------------
_blocks = re.findall(r"<!-- ([a-z_]+):start -->", readme)
check("every block in the README is a name the generator writes, and every name has a block",
      set(_blocks) == set(bench.README_BLOCKS),
      sorted(set(_blocks) ^ set(bench.README_BLOCKS)))
check("and no block appears twice, which a replace_block that finds the first pair cannot see",
      len(_blocks) == len(set(_blocks)) == len(bench.README_BLOCKS),
      (_blocks.count("errors"), len(_blocks)))


# --- a timestamp with a lag of its own -----------------------------------------------------------
# the Limits' last open timing fault: it is here, and it is free. Both halves are checked, because a
# section that showed only the free half would be a check that cannot fail.
_lag_rows = bench.stamp_lag_rows(lags=(0.05,), seeds=(1,))
_stamp = [r for r in _lag_rows if r["applied_to"] == "every stamp"][0]
_data = [r for r in _lag_rows if r["applied_to"] == "the accelerometer's data"][0]
check("a lag shared by every stamp changes no estimate at all",
      _stamp["complementary_delta_deg"] == 0.0 and _stamp["mahony_delta_deg"] == 0.0, _stamp)
check("and the same lag on the accelerometer's data alone is the delay fault, and costs",
      _data["mahony_delta_deg"] > 20.0, _data)
check("the README quotes the stamp-lag table, which is the three-seed one it carries",
      all(line in readme for line in bench.stamp_lag_markdown(bench.stamp_lag_rows()).splitlines()
          if line.strip()), bench.stamp_lag_markdown(bench.stamp_lag_rows()).splitlines()[2:3])


# --- a third source, which is the answer to the accelerometer's blindness ------------------------
_ts = bench.third_source_case(accels=(1.0, 5.0))
_ts_perfect = [r for r in _ts if r["kind"] == "scale" and r["scale_error"] == 0.0]
_ts_scale = [r for r in _ts if r["kind"] == "scale" and r["scale_error"] > 0.0]
_ts_noise = [r for r in _ts if r["kind"] == "noise"]
check("a perfect reference takes the platform's tilt error back to the no-acceleration floor",
      all(r["final_deg"] < 0.1 * r["without_deg"] for r in _ts_perfect),
      [(r["accel_mps2"], round(r["final_deg"], 3), round(r["without_deg"], 2)) for r in _ts_perfect])
_ts_floor = max(r["final_deg"] for r in _ts_perfect)
check("the reference's scale error adds to the floor in quadrature, and the closed form is the term",
      all(abs(r["final_deg"]
              - math.sqrt(r["closed_form_deg"] ** 2 + _ts_floor ** 2))
          < 0.15 * r["final_deg"] for r in _ts_scale),
      [(round(r["final_deg"], 2), round(math.sqrt(r["closed_form_deg"] ** 2 + _ts_floor ** 2), 2))
       for r in _ts_scale])
check("and the reference's white noise averages out where its scale error does not",
      all(r["final_deg"] < 0.6 for r in _ts_noise)
      and max(r["final_deg"] for r in _ts_noise) < max(r["final_deg"] for r in _ts_scale),
      (max(r["final_deg"] for r in _ts_noise), max(r["final_deg"] for r in _ts_scale)))
check("the README quotes the third-source table and the paragraph that reads it",
      bench.third_source_markdown(bench.third_source_case()) in open(
          os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "README.md")).read())

_ht = sensors.heading_tilt_rows()
_ht_by = {(r["dip_deg"], r["tilt_error_deg"]): r for r in _ht}
check("a level field costs a heading nothing whatever the tilt error is",
      all(abs(_ht_by[(0.0, e)]["heading_error_deg"]) < 1e-9 for e in (0.5, 1.0, 2.0, 5.0)),
      [_ht_by[(0.0, e)]["heading_error_deg"] for e in (0.5, 1.0, 2.0, 5.0)])
check("and away from the equator it is eps tan(dip), to three decimals, at every row",
      all(abs(r["heading_error_deg"] - r["closed_form_deg"]) < 1e-3 for r in _ht),
      max(abs(r["heading_error_deg"] - r["closed_form_deg"]) for r in _ht))
check("so the same tilt error costs more the further the field leans over",
      _ht_by[(80.0, 2.0)]["heading_error_deg"] < 3.0 * _ht_by[(60.0, 2.0)]["heading_error_deg"]
      < 6.0 * _ht_by[(30.0, 2.0)]["heading_error_deg"],
      [_ht_by[(d, 2.0)]["heading_error_deg"] for d in (30.0, 60.0, 80.0)])
check("the README quotes the tilt-versus-dip table",
      sensors.heading_tilt_markdown(sensors.heading_tilt_rows()) in open(
          os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "README.md")).read())

# --- the reference the detector is handed --------------------------------------------------
_ref = sensors.reference_error_rows()
check("a correct reference makes the blind band exactly the threshold",
      abs(_ref[0]["band_low"] + _ref[0]["threshold"]) < 1e-12
      and abs(_ref[0]["band_high"] - _ref[0]["threshold"]) < 1e-12, _ref[0])
check("the reference's error shifts the band by its own size and does not scale it",
      all(abs(r["band_high"] - r["band_low"] - 2.0 * r["threshold"]) < 1e-12 for r in _ref),
      [(r["reference_error"], r["band_low"], r["band_high"]) for r in _ref])
check("a distortion equal to the reference's error reads as no distortion at all",
      all(abs(sensors.detector_ratio(r, r)) < 1e-15 for r in (0.02, 0.05, 0.10)))
check("a distortion inside the band is unflagged and one outside it is flagged, at every reference",
      all(all((not sensors.detector_flags(k, r["reference_error"], r["threshold"]))
              == (r["band_low"] < k < r["band_high"])
              for k in sensors.FIELD_DISTORTIONS if abs(k - r["band_low"]) > 1e-9
              and abs(k - r["band_high"]) > 1e-9) for r in _ref))
check("the README quotes the reference-error table and the paragraph that reads it",
      sensors.reference_error_markdown(_ref) in readme)

# --- a reference pointing the wrong way -----------------------------------------------------
_dec = sensors.declination_rows()
check("a wrong reference direction costs exactly its own angle, at every tilt and every dip",
      max(abs(r["heading_error_deg"] - r["declination_error_deg"]) for r in _dec) < 1e-9,
      max(abs(r["heading_error_deg"] - r["declination_error_deg"]) for r in _dec))
check("and it leaves the field's magnitude and inclination exactly where they were",
      len({round(r["magnitude_ut"], 9) for r in _dec}) == 1
      and max(abs(r["dip_seen_deg"] - r["dip_deg"]) for r in _dec) < 1e-9)
#: the contrast with the tilt error, which is the point of the section: that one is zero at the
#: equator and grows with the inclination, and this one does not move at all
_tilt = sensors.heading_tilt_rows(dips_deg=(0.0, 60.0), tilt_errors_deg=(5.0,))
check("the tilt error's cost depends on the inclination where the declination error's does not",
      abs([r for r in _tilt if r["dip_deg"] == 0.0][0]["heading_error_deg"]) < 1e-9
      and abs([r for r in _tilt if r["dip_deg"] == 60.0][0]["heading_error_deg"]) > 5.0,
      [(r["dip_deg"], r["heading_error_deg"]) for r in _tilt])
check("the README quotes the declination table and the paragraph that reads it",
      sensors.declination_markdown(_dec) in readme)

# --- the matrix the accelerometer did not need ---------------------------------------------
_askew = bench.accel_skew_rows()
_skew_rows = bench.skew_case()
check("the zero-skew row is the clean run, and the skew table's own first row",
      abs(_askew[0]["complementary_max_deg"] - _skew_rows[0]["complementary_max_deg"]) < 1e-12
      and abs(_askew[0]["no_integral_max_deg"] - _skew_rows[0]["no_integral_max_deg"]) < 1e-12
      and abs(_askew[0]["integral_max_deg"] - _skew_rows[0]["integral_max_deg"]) < 1e-12,
      _askew[0])
check("the gyro column is the skew table's integral column, row for row",
      all(abs(a["gyro_skew_integral_deg"] - b["integral_max_deg"]) < 1e-9
          for a, b in zip(_askew, _skew_rows)),
      [(a["skew_deg"], a["gyro_skew_integral_deg"], b["integral_max_deg"])
       for a, b in zip(_askew, _skew_rows)])
check("one degree of accelerometer skew takes the integral's advantage away and two reverse it",
      _askew[1]["integral_max_deg"] > _askew[1]["no_integral_max_deg"] - 0.5
      and _askew[2]["integral_max_deg"] > _askew[2]["no_integral_max_deg"],
      [(r["skew_deg"], r["integral_max_deg"], r["no_integral_max_deg"]) for r in _askew])
check("from two degrees up the accelerometer's half of a shared matrix costs more than the gyro's",
      all(r["integral_max_deg"] > r["gyro_skew_integral_deg"] for r in _askew[2:])
      and _askew[1]["integral_max_deg"] < _askew[1]["gyro_skew_integral_deg"],
      [(r["skew_deg"], r["integral_max_deg"], r["gyro_skew_integral_deg"]) for r in _askew])
check("the estimators without an integral move less than the one with it, at every skew",
      all(abs(r["complementary_max_deg"] - _askew[0]["complementary_max_deg"])
          < abs(r["integral_max_deg"] - _askew[0]["integral_max_deg"]) for r in _askew[1:]),
      [(r["skew_deg"], r["complementary_max_deg"], r["integral_max_deg"]) for r in _askew])
check("the README quotes the accelerometer-skew table and the paragraphs that read it",
      bench.accel_skew_markdown(_askew) in readme)

# the count check is the last thing in the file, so a check added anywhere above it is counted -
# and it reads every count the README states, not one string, so a second one cannot go stale
_quoted = [int(m) for m in re.findall(r"(\d+) checks", readme)]
#: a claim test: a sentence that says a thing is absent and then cites the section that prices it is
#: an edit that cut the sentence in half. This is the defect the Limits carried until 26 December, when
#: the declination section was described as both missing and priced in the same breath.
_limits = re.search(r"^## Limits\n(.*?)(?=^## |\Z)",
                    open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                      "README.md")).read(), re.S | re.M).group(1)
_contradictions = [x.strip()[:90] for x in re.split(r"(?<=\.)\s+", _limits.replace("\n", " "))
                   if re.search(r"still absent|still missing|is missing|not modelled", x, re.I)
                   and re.search(r"priced in the section|is in now|priced now", x, re.I)]
check("no Limits sentence says a thing is absent and then cites the section that prices it",
      not _contradictions, _contradictions)

check("every count of checks the README states is the number this file actually runs",
      bool(_quoted) and all(q == ran[0] + 1 for q in _quoted), _quoted)

print("all %d checks passed" % ran[0])

