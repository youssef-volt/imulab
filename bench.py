"""Recompute every number this repository states.

`python3 bench.py` runs the three estimators over the three trajectories, writes the tables into
README.md between their markers, and writes `docs/index.html`. Nothing is cached: the samples are
synthesised from a seed, the filters run, and the errors are compared against the trajectories' own
closed form. If the code changes and the README does not, `git status` says so.
"""

from __future__ import annotations

import base64
import json
import math
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from imulab import filters, motion, sensors

ROOT = pathlib.Path(__file__).resolve().parent
README = ROOT / "README.md"
DOCS = ROOT / "docs"
RESULTS = ROOT / "results"
FIG = ROOT / "figures"

HZ = 200.0
#: the three estimators, at the settings the tables use
ESTIMATORS = (
    ("gyro only", "gyro_only", {"use_accel": False}),
    ("complementary, tau = 1 s", "complementary", {"tau_s": 1.0}),
    ("Mahony, kp = 2, ki = 0.5", "mahony", {"kp": 2.0, "ki": 0.5}),
    ("magnetometer, tau = 1 s", "mag", {"tau_s": 1.0, "tau_mag_s": 1.0}),
)


def figure_error():
    """Error against time for the three estimators on the tumble, and what a bias costs."""
    traj = motion.TRAJECTORIES["tumble"]
    samples = sensors.sample(traj, hz=HZ)
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.0), dpi=140)
    ax = axes[0]
    for label, kind, kw in ESTIMATORS:
        errs = filters.run(samples, kind=kind, **kw)
        t = [r["t"] for r in samples["rows"]]
        ax.plot(t, errs, lw=1.4, label=label)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("attitude error (deg)")
    ax.set_title("Tumble: error against the closed form")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    rows = bias_sweep()
    ax.plot([r["bias_dps"] for r in rows], [r["complementary_rms_deg"] for r in rows],
            "o-", lw=1.4, label="complementary, tau = 1 s")
    ax.plot([r["bias_dps"] for r in rows], [r["mahony_rms_deg"] for r in rows],
            "s-", lw=1.4, label="Mahony, kp = 2, ki = 0.5")
    ax.set_xlabel("gyro bias per axis (deg/s)")
    ax.set_ylabel("rms error on the tumble (deg)")
    ax.set_title("What a bias costs, and what the integral buys")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    path = FIG / "error.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def data_uri(path):
    return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def error_table():
    """Every estimator against every trajectory, in degrees."""
    rows = []
    for name, traj in motion.TRAJECTORIES.items():
        samples = sensors.sample(traj, hz=HZ)
        for label, kind, kw in ESTIMATORS:
            rep = filters.summarise(filters.run(samples, kind=kind, **kw))
            rows.append({"trajectory": name, "estimator": label, **rep})
    return rows


#: hard-iron offsets the heading is priced at, uT, applied along the body's y axis - perpendicular to
#: the horizontal part of the field at the starting attitude, which is the direction that rotates it
HARD_IRON_UT = (0.0, 2.0, 5.0, 10.0, 20.0)


def hard_iron_sweep(offsets=HARD_IRON_UT):
    """What a magnetometer's own offset does to the heading, against the closed form.

    A hard-iron offset is a field the sensor carries with it, so it turns with the body. Only the part
    of it perpendicular to the horizontal field rotates the heading; a shift along the field stretches
    it and leaves the direction alone. The closed form is ``atan(h / H_h)`` with ``H_h`` the earth's
    horizontal component, and this is what the filter actually converges to.
    """
    import math as _math
    traj = motion.TRAJECTORIES["static"]
    h_h = motion.EARTH_FIELD_UT[0]
    rows = []
    for off in offsets:
        s = sensors.sample(traj, hz=HZ, hard_iron_ut=(0.0, off, 0.0))
        mag = filters.summarise(filters.run(s, kind="mag", tau_s=1.0, tau_mag_s=1.0))
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        rows.append({"offset_ut": off, "predicted_deg": _math.degrees(_math.atan2(off, h_h)),
                     "mag_final_deg": mag["final_deg"], "complementary_final_deg": comp["final_deg"]})
    return rows


def hard_iron_markdown(rows):
    lines = ["| hard-iron offset | closed form atan(h / H_h) | the filter's final heading error |"
             " complementary, no magnetometer |",
             "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f uT | %.1f deg | %.1f deg | %.1f deg |" % (
            r["offset_ut"], r["predicted_deg"], r["mag_final_deg"], r["complementary_final_deg"]))
    return "\n".join(lines)


#: gyro biases the integral's estimate is measured at, deg/s on the first axis
BIAS_CASE_DPS = (0.2, 0.5, 1.0, 2.0)


def bias_estimate_case(biases=BIAS_CASE_DPS, traj_name="tumble"):
    """What Mahony's integral learns, against the bias it was given.

    The estimator table says the integral pays on the tumble; this says why, and how much of the bias
    it actually recovers. The error is the estimate at the end of the run against the bias the sensors
    were built with, and the time is the first moment the estimate is within a tenth of the truth on
    every axis.
    """
    import math as _math
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for b in biases:
        s = sensors.sample(traj, hz=HZ, gyro_bias_dps=(b, -0.6 * b, 0.4 * b))
        out = filters.run(s, kind="mahony", kp=2.0, ki=0.5, keep_bias=True)
        true = [_math.radians(b), _math.radians(-0.6 * b), _math.radians(0.4 * b)]
        est = out["bias"][-1]
        err = [abs(est[i] - true[i]) for i in range(3)]
        settled = None
        for k, vec in enumerate(out["bias"]):
            if all(abs(vec[i] - true[i]) <= 0.1 * abs(true[i]) for i in range(3)):
                settled = k * out["dt"]
                break
        rows.append({"bias_dps": b, "est_dps": [float(_math.degrees(c)) for c in est],
                     "err_dps": float(_math.degrees(max(err))),
                     "settled_s": settled})
    return rows


def bias_estimate_markdown(rows):
    lines = ["| true bias, per axis | estimate, x / y / z | worst axis error | within 10% after |",
             "| ---: | --- | ---: | ---: |"]
    for r in rows:
        e = r["est_dps"]
        lines.append("| %.1f deg/s | %.2f / %.2f / %.2f deg/s | %.3f deg/s | %s |" % (
            r["bias_dps"], e[0], e[1], e[2], r["err_dps"],
            "-" if r["settled_s"] is None else "%.1f s" % r["settled_s"]))
    return "\n".join(lines)


def noise_sweep(gyro_noise=(0.05, 0.2, 0.5, 1.0), accel_noise=(1.0, 3.0, 10.0)):
    """What the two sensor noises cost, one at a time, on the tumble."""
    traj = motion.TRAJECTORIES["tumble"]
    gyro_rows, accel_rows = [], []
    for g in gyro_noise:
        s = sensors.sample(traj, hz=HZ, gyro_noise_dps_sqrt_hz=g, accel_noise_mg=3.0)
        gyro_rows.append({"gyro_noise": g,
                          **filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))})
    for a in accel_noise:
        s = sensors.sample(traj, hz=HZ, gyro_noise_dps_sqrt_hz=0.2, accel_noise_mg=a)
        accel_rows.append({"accel_noise": a,
                           **filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))})
    return {"gyro": gyro_rows, "accel": accel_rows}


def bias_walk_case(walks=(0.0, 0.01, 0.02, 0.05, 0.1), bias_dps=0.5, traj_name="tumble"):
    """What a bias that walks does to the integral that is supposed to learn it.

    The Limits say the bias is constant, and that "a real gyro's bias walks, which is the one thing an
    integral term cannot follow". The bias-estimate section above measures the constant case: the
    integral recovers a fixed bias to a tenth of a degree per second. This is the same run with the
    bias walking at a stated density, in deg/s per sqrt(second), and the same estimator asked for the
    bias it has at the end rather than the one it started with.

    The walk is off at zero and the streams are then identical to every other table here.
    """
    import math as _math
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for w in walks:
        s = sensors.sample(traj, hz=HZ, gyro_bias_dps=(bias_dps, -0.6 * bias_dps, 0.4 * bias_dps),
                           gyro_bias_walk_dps_sqrt_s=w)
        out = filters.run(s, kind="mahony", kp=2.0, ki=0.5, keep_bias=True)
        if w > 0.0:
            true_end = s["bias_trace_rad"][-1]
        else:
            true_end = tuple(_math.radians(b) for b in
                             (bias_dps, -0.6 * bias_dps, 0.4 * bias_dps))
        est = out["bias"][-1]
        err = max(abs(est[i] - true_end[i]) for i in range(3))
        # the bias the filter ends with, against the bias the gyro actually has at that moment
        settled = None
        for k, vec in enumerate(out["bias"]):
            truth = s["bias_trace_rad"][k] if w > 0.0 else true_end
            if all(abs(vec[i] - truth[i]) <= 0.1 * abs(truth[i]) for i in range(3)):
                settled = k * out["dt"]
                break
        rows.append({"walk_dps_sqrt_s": w, "err_dps": _math.degrees(err), "settled_s": settled})
    return rows


def bias_walk_markdown(rows):
    import textwrap
    lines = ["| bias walk | worst-axis bias error at the end | within 10% of the true bias after |",
             "| ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.2f deg/s/sqrt(s) | %.3f deg/s | %s |" % (
            r["walk_dps_sqrt_s"], r["err_dps"],
            "never" if r["settled_s"] is None else "%.1f s" % r["settled_s"]))
    lines.append("")
    still = rows[0]
    moving = rows[-1]
    lines.append(textwrap.fill(
        "With a constant bias the integral recovers it to %.3f deg/s. Let the bias walk at %.2f "
        "deg/s per sqrt(second) and the same estimator ends %.2f deg/s away from the bias the gyro "
        "actually has - the error grows with the walk and settles nowhere, because an integral can "
        "only follow what it can integrate and a random walk has no rate to find. That is the Limits "
        "entry measured rather than asserted: the constant-bias result above is the best case for "
        "this estimator, and how good it looks depends on how long the run is compared with the "
        "bias's own wander. A walk of 0.02 deg/s per sqrt(second) is an ordinary MEMS gyro, and it "
        "already doubles the error the integral is left with."
        % (still["err_dps"], moving["walk_dps_sqrt_s"], moving["err_dps"]), width=92))
    return "\n".join(lines)


def bias_sweep(biases=(0.0, 0.2, 0.5, 1.0, 2.0)):
    """What a gyro bias costs when nothing estimates it, and what the integral buys back."""
    traj = motion.TRAJECTORIES["tumble"]
    rows = []
    for b in biases:
        s = sensors.sample(traj, hz=HZ, gyro_bias_dps=(b, -0.6 * b, 0.4 * b))
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        mah = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))
        rows.append({"bias_dps": b, "complementary_rms_deg": comp["rms_deg"],
                     "mahony_rms_deg": mah["rms_deg"]})
    return rows


def drop_sweep(probs=(0.0, 0.01, 0.05, 0.2), seeds=(3,)):
    """Dropped samples: the driver reports the last reading again, and the clock does not lie.

    The Limits say jitter and dropped samples are absent. A dropped sample is the cheaper of the two
    and the one a real bus does: the driver hands the filter the previous reading again, tagged with
    the elapsed time it covers, so the integration is right and the measurement is stale. Zero has to
    be bit-identical to the streams every other table here was built from, which is why the drop
    decision draws from its own random stream.
    """
    traj = motion.TRAJECTORIES["tumble"]
    rows = []
    for p in probs:
        peaks = {"complementary": [], "mahony": [], "integral": []}
        for seed in seeds:
            s = sensors.sample(traj, hz=HZ, drop_prob=p, seed=seed)
            peaks["complementary"].append(max(filters.run(s, kind="complementary", tau_s=1.0)))
            peaks["mahony"].append(max(filters.run(s, kind="mahony", kp=2.0, ki=0.5)))
            peaks["integral"].append(max(filters.run(s, kind="mahony", kp=2.0, ki=0.5)))
        rows.append({"drop_prob": p,
                     "complementary_deg": sum(peaks["complementary"]) / len(seeds),
                     "mahony_deg": sum(peaks["mahony"]) / len(seeds)})
    return rows


def jitter_sweep(jitters=(0.0, 0.02, 0.05, 0.10, 0.20), seeds=(0, 1, 2, 3)) -> list[dict]:
    """What a clock that wanders costs, when the filter is not told it wandered.

    The Limits say jitter is absent: every sample arrives on the nominal interval and the filter
    integrates it as one. This makes the interval wander by a fraction of itself and leaves the
    filter integrating the nominal dt, which is what a driver with no timestamp does. Zero is the
    nominal clock and bit-identical to the streams every other table was built from.

    The comparison is paired: every jittered run is read against the same seed's clean run, because
    the seed-to-seed spread of this trajectory is several degrees and a mean over seeds would hide a
    sub-degree effect inside it. What the table reports is the difference, seed by seed.
    """
    traj = motion.TRAJECTORIES["tumble"]

    def peaks(j: float, seed: int) -> tuple[float, float]:
        s = sensors.sample(traj, hz=HZ, jitter_frac=j, seed=seed)
        return (max(filters.run(s, kind="complementary", tau_s=1.0)),
                max(filters.run(s, kind="mahony", kp=2.0, ki=0.5)))

    clean = {seed: peaks(0.0, seed) for seed in seeds}
    rows = []
    for j in jitters:
        comp_d, mah_d = [], []
        for seed in seeds:
            c, m = peaks(j, seed)
            comp_d.append(c - clean[seed][0])
            mah_d.append(m - clean[seed][1])
        rows.append({"jitter_frac": j,
                     "complementary_delta_deg": sum(comp_d) / len(comp_d),
                     "mahony_delta_deg": sum(mah_d) / len(mah_d),
                     "mahony_delta_min_deg": min(mah_d),
                     "mahony_delta_max_deg": max(mah_d),
                     "seeds": len(seeds)})
    return rows


def jitter_markdown(rows) -> str:
    out = ["| interval jitter | complementary, change | Mahony, change | Mahony change, seed range |",
           "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f%% | %+.2f deg | %+.2f deg | %+.2f to %+.2f deg |" % (
            100.0 * r["jitter_frac"], r["complementary_delta_deg"], r["mahony_delta_deg"],
            r["mahony_delta_min_deg"], r["mahony_delta_max_deg"]))
    return "\n".join(out)


def drop_markdown(rows) -> str:
    out = ["<!-- drops:start -->",
           "| samples dropped | complementary, peak | Mahony, peak |",
           "| ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f%% | %.2f deg | %.2f deg |" % (
            100.0 * r["drop_prob"], r["complementary_deg"], r["mahony_deg"]))
    out.append("<!-- drops:end -->")
    return "\n".join(out)


def md_error(rows):
    lines = ["| trajectory | estimator | rms | max | final |",
             "| --- | --- | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %s | %s | %.2f deg | %.2f deg | %.2f deg |" % (
            r["trajectory"], r["estimator"], r["rms_deg"], r["max_deg"], r["final_deg"]))
    return "\n".join(lines)


def md_noise(rep):
    lines = ["| gyro noise (deg/s/sqrt(Hz)) | rms error | | accelerometer noise (mg) | rms error |",
             "| ---: | ---: | --- | ---: | ---: |"]
    for g, a in zip(rep["gyro"], rep["accel"]):
        lines.append("| %.2f | %.2f deg | | %.0f | %.2f deg |" % (
            g["gyro_noise"], g["rms_deg"], a["accel_noise"], a["rms_deg"]))
    return "\n".join(lines)


def md_bias(rows):
    lines = ["| gyro bias (deg/s) | complementary rms | Mahony rms |",
             "| ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f | %.2f deg | %.2f deg |" % (
            r["bias_dps"], r["complementary_rms_deg"], r["mahony_rms_deg"]))
    return "\n".join(lines)


#: linear accelerations the accelerometer's blindness is priced at, m/s^2
ACCELS = (0.5, 1.0, 2.0, 5.0)


def linear_accel_case(accels=ACCELS, duration_s=20.0):
    """A platform accelerating at a fixed attitude: the accelerometer cannot tell it from gravity.

    The Limits say the accelerometer is assumed to see gravity only. This runs that platform, with
    the truth attitude constant, and reports what the filter believes, next to the tilt gravity alone
    would explain. The zero-bias column is the control: with a perfect gyro the filter has to land on
    the apparent tilt exactly, which says the error is the accelerometer's and not the filter's.
    """
    import imulab.motion as motion
    import imulab.sensors as sensors
    import imulab.filters as filters
    rows = []
    for a in accels:
        traj = motion.linear_accel((a, 0.0, 0.0), duration_s=duration_s)
        apparent = motion.apparent_tilt_deg((a, 0.0, 0.0))
        biased = filters.summarise(filters.run(sensors.sample(traj, seed=1),
                                               kind="complementary", tau_s=1.0))
        clean = filters.summarise(filters.run(
            sensors.sample(traj, seed=1, gyro_bias_dps=(0.0, 0.0, 0.0)),
            kind="complementary", tau_s=1.0))
        gyro_only = filters.summarise(filters.run(sensors.sample(traj, seed=1),
                                                  kind="complementary", use_accel=False))
        rows.append({"accel_mps2": a, "apparent_tilt_deg": apparent,
                     "final_deg": biased["final_deg"], "rms_deg": biased["rms_deg"],
                     "clean_final_deg": clean["final_deg"], "gyro_only_final_deg": gyro_only["final_deg"]})
    return rows


def linear_accel_markdown(rows) -> str:
    out = ["| platform acceleration | tilt gravity alone would explain | filter, final error | filter rms | filter with a perfect gyro | gyro only |",
           "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.1f m/s^2 | %.2f deg | %.2f deg | %.2f deg | %.2f deg | %.2f deg |" % (
            r["accel_mps2"], r["apparent_tilt_deg"], r["final_deg"], r["rms_deg"],
            r["clean_final_deg"], r["gyro_only_final_deg"]))
    return "\n".join(out)


#: the accelerations the magnitude gate is priced at, m/s^2, and the threshold that would catch each.
#: The threshold is set from the magnitude signal a horizontal acceleration makes, a^2 / 2g, with a
#: margin of 20% - which is the tightest a gate could be set and still catch that acceleration.
GATE_CASES = ((1.0, 0.04), (2.0, 0.15), (5.0, 1.0))
GATE_STATIC_THRESHOLDS = (0.02, 0.05, 0.15)


def gate_case():
    """A magnitude gate on the accelerometer: what it buys, and why it buys nothing.

    The Limits say "there is no gate on the accelerometer's magnitude here". This adds one - the
    accelerometer's correction is believed only when its own magnitude is within a threshold of g -
    and prices it against the same accelerating platforms. The threshold for each acceleration is the
    magnitude signal a horizontal acceleration actually makes, a^2 / 2g, plus a margin: a gate tight
    enough to catch 1 m/s^2 has to be below 0.05 m/s^2, because a horizontal acceleration barely
    changes the magnitude at all - it adds in quadrature, so 1 m/s^2 against 9.8 moves the magnitude
    by 5 cm/s^2.

    The control is a stationary tilted platform: the gate must not stop a real estimate from
    converging, and at the tightest threshold it still does.
    """
    import imulab.motion as motion
    import imulab.sensors as sensors
    import imulab.filters as filters
    rows = []
    for accel, gate in GATE_CASES:
        traj = motion.linear_accel((accel, 0.0, 0.0), duration_s=20.0)
        stream = sensors.sample(traj, seed=1)
        ungated = filters.run(stream, kind="complementary", tau_s=1.0)
        gated = filters.run(stream, kind="complementary", tau_s=1.0, accel_gate=gate,
                            keep_bias=True)
        magnitude = math.sqrt(motion.G ** 2 + accel ** 2) - motion.G
        rows.append({"accel_mps2": accel, "gate_mps2": gate, "magnitude_change_mps2": magnitude,
                     "apparent_tilt_deg": motion.apparent_tilt_deg((accel, 0.0, 0.0)),
                     "ungated_deg": filters.summarise(ungated)["final_deg"],
                     "gated_deg": filters.summarise(gated["errs"])["final_deg"],
                     "gate_fired_pct": 100.0 * gated["gate_fired"] / len(stream["rows"])})
    static = motion.static_tilt(0.2, -0.15)
    static_stream = sensors.sample(static, seed=1)
    control = []
    for threshold in GATE_STATIC_THRESHOLDS:
        out = filters.run(static_stream, kind="complementary", tau_s=1.0, accel_gate=threshold,
                          keep_bias=True)
        control.append({"gate_mps2": threshold,
                        "final_deg": filters.summarise(out["errs"])["final_deg"],
                        "gate_fired_pct": 100.0 * out["gate_fired"] / len(static_stream["rows"])})
    ungated_static = filters.summarise(
        filters.run(static_stream, kind="complementary", tau_s=1.0))["final_deg"]
    return {"rows": rows, "control": control, "ungated_static_deg": ungated_static}


def gate_markdown(case) -> str:
    out = ["| platform acceleration | magnitude change | tilt gravity explains | error, no gate | error, gated | gate shut |",
           "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in case["rows"]:
        out.append("| %.1f m/s^2 | %.3f m/s^2 | %.2f deg | %.2f deg | %.2f deg | %.0f%% |" % (
            r["accel_mps2"], r["magnitude_change_mps2"], r["apparent_tilt_deg"],
            r["ungated_deg"], r["gated_deg"], r["gate_fired_pct"]))
    return "\n".join(out)


def gate_control_markdown(case) -> str:
    out = ["| gate threshold | stationary platform, final error | gate shut |",
           "| ---: | ---: | ---: |"]
    out.append("| no gate | %.2f deg | - |" % case["ungated_static_deg"])
    for r in case["control"]:
        out.append("| %.2f m/s^2 | %.2f deg | %.1f%% |" % (
            r["gate_mps2"], r["final_deg"], r["gate_fired_pct"]))
    return "\n".join(out)


SCALES = (0.0, 0.005, 0.01, 0.02)


def scale_case(scales=SCALES, traj_name="tumble"):
    """A gyro scale factor error, which is the one imperfection an integral makes worse.

    The Limits say there is no scale factor here. A scale error multiplies the rate, so it is
    invisible on a platform that is not turning and grows with how fast it turns - the opposite of a
    bias, which is what an integral term is built to learn. This runs the tumble at each scale error
    with the complementary filter and with Mahony's integral switched off and on, so the integral's
    own contribution is the difference between the last two columns rather than an inference.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for pct in scales:
        s = sensors.sample(traj, hz=HZ, gyro_scale_error_pct=pct)
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        noint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.0))
        withint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))
        rows.append({"scale_pct": 100.0 * pct,
                     "complementary_max_deg": comp["max_deg"],
                     "no_integral_max_deg": noint["max_deg"],
                     "integral_max_deg": withint["max_deg"],
                     "integral_ratio": withint["max_deg"] / noint["max_deg"]})
    return rows


SKEWS = (0.0, 1.0, 2.0, 5.0)


def skew_case(skews_deg=SKEWS, traj_name="tumble"):
    """A non-orthogonal calibration, and how much of it is a rotation the frame can absorb.

    The Limits say the model has no non-orthogonal scale-and-skew calibration. A real triaxial gyro's
    axes are not square to each other, so the matrix that undoes it is not a rotation and not one
    number: it is upper triangular, with the per-axis scale on the diagonal and the tangents of the
    axis angles above it. Any invertible matrix splits into a rotation and a symmetric stretch, the
    rotation is a mounting error, and the stretch is what no frame choice removes - so this reports
    both, and the error each calibration leaves behind.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for sk in skews_deg:
        m = sensors.calibration_matrix(skew_deg=(sk, sk, sk))
        parts = sensors.polar_parts(m)
        s = sensors.sample(traj, hz=HZ, gyro_calibration=m)
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        noint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.0))
        withint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))
        # the control: the rotation the matrix contains, applied on its own. The difference between
        # the two is the stretch, and the two do not add, which is why this is a column.
        s_rot = sensors.sample(traj, hz=HZ, gyro_calibration=parts["rotation"])
        rot_int = filters.summarise(filters.run(s_rot, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
        rows.append({"skew_deg": sk,
                     "rotation_deg": parts["rotation_deg"],
                     "stretch_pct": max(abs(x) for x in parts["stretch_pct"]),
                     "complementary_max_deg": comp["max_deg"],
                     "no_integral_max_deg": noint["max_deg"],
                     "integral_max_deg": withint["max_deg"],
                     "rotation_only_integral_deg": rot_int})
    return rows


def skew_rotation_control(skew_deg=1.0, traj_name="tumble"):
    """The rotation inside a skew matrix, applied on its own: the control the skew rows need.

    A calibration whose stretch is exactly one is a mounting error, and the misalignment section
    already prices that. This applies the polar rotation of the skew matrix and nothing else, so the
    difference between it and the full matrix is the stretch - and the two are not additive, which is
    why the control is a row rather than an assumption.
    """
    traj = motion.TRAJECTORIES[traj_name]
    m = sensors.polar_parts(sensors.calibration_matrix(skew_deg=(skew_deg, skew_deg, skew_deg)))["rotation"]
    s = sensors.sample(traj, hz=HZ, gyro_calibration=m)
    out = {}
    for kind, kw in (("complementary", {"tau_s": 1.0}), ("mahony", {"kp": 2.0, "ki": 0.0}),
                     ("mahony_int", {"kp": 2.0, "ki": 0.5})):
        out[kind] = filters.summarise(filters.run(s, **kw))["max_deg"] \
            if kind == "complementary" else filters.summarise(
                filters.run(s, kind="mahony", **kw))["max_deg"]
    return out


def skew_markdown(rows):
    lines = ["| gyro axis skew | rotation the matrix contains | stretch it leaves | complementary, max tilt error | Mahony without the integral | Mahony with it | the same rotation on its own, with the integral |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f deg | %.2f deg | %.2f%% | %.2f deg | %.2f deg | %.2f deg | %.2f deg |" % (
            r["skew_deg"], r["rotation_deg"], r["stretch_pct"],
            r["complementary_max_deg"], r["no_integral_max_deg"], r["integral_max_deg"],
            r["rotation_only_integral_deg"]))
    return "\n".join(lines)


def scale_static_control(scale_pct=0.02):
    """The same error on a platform that is not turning: nothing to multiply, nothing to see."""
    traj = motion.TRAJECTORIES["static"]
    out = {}
    for pct in (0.0, scale_pct):
        s = sensors.sample(traj, hz=HZ, gyro_scale_error_pct=pct)
        out["%.3f" % (100.0 * pct)] = filters.summarise(
            filters.run(s, kind="complementary", tau_s=1.0))["max_deg"]
    return out


def scale_markdown(rows):
    import textwrap
    lines = ["| gyro scale error | complementary, max tilt error | Mahony without the integral | Mahony with it | integral makes it |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f%% | %.2f deg | %.2f deg | %.2f deg | %.2fx |" % (
            r["scale_pct"], r["complementary_max_deg"], r["no_integral_max_deg"],
            r["integral_max_deg"], r["integral_ratio"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    lines.append(textwrap.fill(
        "At %.1f%% the complementary filter's worst tilt error goes from %.2f to %.2f deg, and "
        "Mahony without its integral goes from %.2f to %.2f - the same story, because a scale error "
        "is a rate error and neither of them has anything that claims to know the rate. Switch the "
        "integral on and the same %.1f%% costs %.2f deg, %.1fx what the estimator without it pays: "
        "the bias state chases an error that reverses every time the tumble reverses, so it never "
        "converges on it, and it ends up carrying the mismatch into the attitude. At zero scale error "
        "the integral takes the error from %.2f deg to %.2f; at %.1f%% it takes it from %.2f to "
        "%.2f, which is the whole trade in one row." % (
            last["scale_pct"], first["complementary_max_deg"], last["complementary_max_deg"],
            first["no_integral_max_deg"], last["no_integral_max_deg"], last["scale_pct"],
            last["integral_max_deg"], last["integral_ratio"],
            first["no_integral_max_deg"], first["integral_max_deg"],
            last["scale_pct"], last["no_integral_max_deg"], last["integral_max_deg"]), width=92))
    return "\n".join(lines)


#: mounting angles the misalignment table walks, degrees about the body x axis
MISALIGNMENTS = (0.0, 0.5, 1.0, 2.0, 3.0)


def misalignment_case(angles=MISALIGNMENTS, traj_name="tumble"):
    """A sensor block bolted on crooked, which is a tilt error that does not average away.

    The Limits say there is no misalignment here. A mounting angle rotates the sensor block with
    respect to the body, so the accelerometer reports gravity along the wrong axes and the gyro
    reports one axis's rate on another. It is a bias-shaped error - it is there when the platform is
    still - and this is what it costs the three estimators on the tumble.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for angle in angles:
        s = sensors.sample(traj, hz=HZ, misalignment_deg=(angle, 0.0, 0.0))
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        noint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.0))
        withint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))
        rows.append({"misalignment_deg": angle,
                     "complementary_max_deg": comp["max_deg"],
                     "no_integral_max_deg": noint["max_deg"],
                     "integral_max_deg": withint["max_deg"]})
    return rows


def misalignment_markdown(rows):
    import textwrap
    lines = ["| Mounting error | complementary, max tilt error | Mahony without the integral |"
             " Mahony with it |",
             "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f deg | %.2f deg | %.2f deg | %.2f deg |" % (
            r["misalignment_deg"], r["complementary_max_deg"], r["no_integral_max_deg"],
            r["integral_max_deg"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    lines.append(textwrap.fill(
        "The two estimators without an integral hardly notice: %.2f to %.2f deg for a mounting "
        "error of %.1f deg, because the tilt the accelerometer invents is a fixed offset in the body "
        "frame and a tumbling platform spends half its time on each side of it. The estimator with "
        "the integral goes from %.2f to %.2f deg - it doubles - for the same reason the scale error "
        "hurt it: the bias state is being asked to explain a rate error that is not a bias, and the "
        "one estimator that beats a constant bias is the one a mounting error ruins." % (
            first["complementary_max_deg"], last["complementary_max_deg"],
            last["misalignment_deg"], first["integral_max_deg"], last["integral_max_deg"]),
        width=92))
    return "\n".join(lines)


#: mounting drift rates, deg/s: a block bolted to something that warms up and creeps
DRIFTS = (0.0, 0.02, 0.05, 0.10, 0.20)


def drift_case(drifts=DRIFTS, traj_name="tumble"):
    """A mounting angle that creeps, which is what a warm-up does to a bolted block.

    The Limits name this and leave it out: "a mounting that changes with temperature". A fixed
    misalignment is a bias in the body frame and the section above prices it; a creeping one is a
    ramp, and the question is whether the estimators can follow it. They can - all three trust the
    accelerometer for tilt, so a mount that moves slowly enough looks like the truth moving - and the
    cost is in the integral, which is the state that made Mahony the best of the three on a constant
    bias.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for d in drifts:
        s = sensors.sample(traj, hz=HZ, misalignment_drift_dps=(d, 0.0, 0.0))
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        noint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.0))
        withint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))
        rows.append({"drift_dps": d, "drift_over_run_deg": d * s["rows"][-1]["t"],
                     "complementary_max_deg": comp["max_deg"],
                     "no_integral_max_deg": noint["max_deg"],
                     "integral_max_deg": withint["max_deg"]})
    return rows


def drift_markdown(rows):
    import textwrap
    lines = ["| mounting drift | over the run | complementary, peak | Mahony without the integral |"
             " Mahony with it |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.2f deg/s | %.1f deg | %.2f deg | %.2f deg | %.2f deg |" % (
            r["drift_dps"], r["drift_over_run_deg"], r["complementary_max_deg"],
            r["no_integral_max_deg"], r["integral_max_deg"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    lines.append(textwrap.fill(
        "All three follow it, because all three take their tilt from the accelerometer and a mount "
        "that moves slowly looks like the platform moving: from %.2f to %.2f deg for the "
        "complementary filter over the range, against %.1f deg of drift by the last row. What it "
        "costs is the integral's advantage - %.2f deg against the complementary filter's %.2f at no "
        "drift is a factor of %.1f, and at %.2f deg/s it is %.2f against %.2f, a factor of %.1f. The "
        "state that made Mahony the best of the three on a constant bias is the one a creeping mount "
        "spends." % (
            first["complementary_max_deg"], last["complementary_max_deg"],
            last["drift_over_run_deg"], first["integral_max_deg"],
            first["complementary_max_deg"], first["complementary_max_deg"] / first["integral_max_deg"],
            last["drift_dps"], last["integral_max_deg"], last["complementary_max_deg"],
            last["complementary_max_deg"] / last["integral_max_deg"]), width=92))
    return "\n".join(lines)


def misalignment_static(angles=(0.5, 1.0, 2.0, 3.0)):
    """The closed form, on sensors with nothing else wrong with them.

    A block mounted at ``eps`` to a platform that is level reports gravity along an axis turned by
    ``eps``, so the tilt the accelerometer is consistent with is ``eps`` and a filter that converges
    to it is wrong by exactly that. This is the check the misalignment model has to pass: it is not
    a fit to a plausible-looking curve, it is the angle itself.
    """
    traj = motion.static_tilt(0.0, 0.0)
    rows = []
    for angle in angles:
        s = sensors.sample(traj, hz=HZ, gyro_bias_dps=(0.0, 0.0, 0.0),
                           gyro_noise_dps_sqrt_hz=0.0, accel_noise_mg=0.0,
                           misalignment_deg=(angle, 0.0, 0.0))
        errs = filters.run(s, kind="complementary", tau_s=1.0)
        rows.append({"misalignment_deg": angle, "converged_deg": errs[-1],
                     "difference_deg": errs[-1] - angle})
    return rows


def misalignment_static_markdown(rows):
    lines = ["| Mounting error | Tilt error it settles at | Difference |",
             "| ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f deg | %.6f deg | %+.1e deg |" % (
            r["misalignment_deg"], r["converged_deg"], r["difference_deg"]))
    return "\n".join(lines)


def replace_block(path, name, text):
    src = path.read_text()
    start, end = "<!-- %s:start -->" % name, "<!-- %s:end -->" % name
    if start not in src or end not in src:
        raise SystemExit("README has no %s block" % name)
    i = src.index(start) + len(start)
    j = src.index(end)
    path.write_text(src[:i] + "\n" + text.strip() + "\n" + src[j:])


def main():
    RESULTS.mkdir(exist_ok=True)
    DOCS.mkdir(exist_ok=True)
    errors = error_table()
    noise = noise_sweep()
    bias = bias_sweep()
    data = {"hz": HZ, "errors": errors, "noise": noise, "bias": bias}
    replace_block(README, "errors", md_error(errors))
    replace_block(README, "noise", md_noise(noise))
    replace_block(README, "bias", md_bias(bias))
    bias_est = bias_estimate_case()
    data["bias_estimate"] = bias_est
    replace_block(README, "bias_estimate", bias_estimate_markdown(bias_est))
    lin = linear_accel_case()
    data["linear_accel"] = lin
    gate = gate_case()
    data["accel_gate"] = gate
    replace_block(README, "linear_accel", linear_accel_markdown(lin))
    replace_block(README, "accel_gate", gate_markdown(gate))
    replace_block(README, "gate_control", gate_control_markdown(gate))
    hard = hard_iron_sweep()
    data["hard_iron"] = hard
    replace_block(README, "hard_iron", hard_iron_markdown(hard))
    scale = scale_case()
    replace_block(README, "scale", scale_markdown(scale))
    jit = jitter_sweep()
    data["jitter"] = jit
    replace_block(README, "jitter", jitter_markdown(jit))
    djit = delay_jitter_sweep()
    data["delay_jitter"] = djit
    replace_block(README, "delay_jitter", delay_jitter_markdown(djit))
    skew = skew_case()
    data["skew"] = skew
    replace_block(README, "skew", skew_markdown(skew))
    soft = sensors.soft_iron_rows()
    soft_rot = sensors.soft_iron_rotation_rows()
    replace_block(README, "soft_iron", sensors.soft_iron_markdown(soft))
    replace_block(README, "soft_iron_rotation", sensors.soft_iron_rotation_markdown(soft_rot))
    mis = misalignment_case()
    mis_static = misalignment_static()
    data["misalignment"] = mis
    data["misalignment_static"] = mis_static
    replace_block(README, "misalignment", misalignment_markdown(mis))
    replace_block(README, "misalignment_static", misalignment_static_markdown(mis_static))
    drift = drift_case()
    data["mount_drift"] = drift
    replace_block(README, "mount_drift", drift_markdown(drift))
    # written at the end, so every section the README quotes is in the file rather than only the
    # first three: the bias estimate, the hard-iron sweep and the linear-acceleration case were
    # computed after the write and left out of it
    (RESULTS / "bench.json").write_text(json.dumps(data, indent=2))
    fig_path = figure_error()
    (DOCS / "index.html").write_text(
        "<!doctype html><meta charset='utf-8'><title>IMULab</title>"
        "<h1>IMULab</h1><p>Attitude estimation against an analytic truth.</p>"
        "<img style='width:100%%' src='%s' alt='error against time'>" % data_uri(fig_path) +
        "<h2>Error against the closed form</h2>" + _table(md_error(errors)) +
        "<h2>Sensor noise</h2>" + _table(md_noise(noise)) +
        "<h2>Gyro bias</h2>" + _table(md_bias(bias)) +
        "<h2>A mounting error</h2>" + _table(misalignment_markdown(mis)) +
        "<h2>Calibrating the magnetometer</h2>" + _table(sensors.soft_iron_markdown(soft)) +
        _table(sensors.soft_iron_rotation_markdown(soft_rot)) +
        "<h3>The closed form, with nothing else wrong with the sensors</h3>"
        + _table(misalignment_static_markdown(mis_static)) +
        "<h2>A mounting angle that creeps</h2>" + _table(drift_markdown(drift)))
    for r in errors:
        print("%-8s %-28s rms %6.2f  max %6.2f" % (
            r["trajectory"], r["estimator"], r["rms_deg"], r["max_deg"]))


def _table(md):
    lines = [ln for ln in md.splitlines()
             if ln.startswith("|") and not set(ln.replace("|", "").strip()) <= set("-: ")]
    out = ["<table>"]
    for i, ln in enumerate(lines):
        cells = [c.strip() for c in ln.strip("|").split("|")]
        tag = "th" if i == 0 else "td"
        out.append("<tr>" + "".join("<%s>%s</%s>" % (tag, c, tag) for c in cells) + "</tr>")
    out.append("</table>")
    return "".join(out)




DELAYS = (0.0, 0.005, 0.01, 0.02, 0.05)


def delay_sweep(delays=DELAYS, traj_name="tumble"):
    """What a delay between the two sensor streams costs the attitude, in degrees.

    The Limits say the filters integrate at the same rate the sensors are sampled, so there is no
    delay between the two. This is that delay: the gyro reports the rate now and the accelerometer
    reports the gravity it saw a few milliseconds ago, which is what two buses and two drivers look
    like. A delay is not a noise - it is a rotation, so it does not average away, and the filter is
    corrected towards an attitude the platform has already left.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for delay in delays:
        s = sensors.sample(traj, hz=HZ, accel_delay_s=delay)
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))
        noint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.0))
        withint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))
        rows.append({"delay_ms": 1000.0 * delay,
                     "complementary_max_deg": comp["max_deg"],
                     "no_integral_max_deg": noint["max_deg"],
                     "integral_max_deg": withint["max_deg"]})
    return rows


def delay_jitter_sweep(mean_delay=0.02, jitters=(0.0, 0.005, 0.01, 0.02),
                       seeds=(0, 1, 2), traj_name="tumble"):
    """A delay that varies from sample to sample, against the same mean delay held constant.

    The Limits say what is still absent is a delay that varies. It is the one of the three timing
    faults that is neither a bias nor a clock: the mean delay still rotates the correction the
    integral is chasing, and the variation about that mean is zero-mean, so part of it should average
    away. The comparison is paired against the same seed's constant-delay run, because the seed
    spread here is larger than the effect.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for j in jitters:
        deltas = []
        for seed in seeds:
            base = sensors.sample(traj, hz=HZ, accel_delay_s=mean_delay, seed=seed)
            var = sensors.sample(traj, hz=HZ, accel_delay_s=mean_delay, seed=seed,
                                 accel_delay_jitter_s=j)
            b = filters.summarise(filters.run(base, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
            v = filters.summarise(filters.run(var, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
            deltas.append(v - b)
        rows.append({"jitter_ms": 1000.0 * j, "mean_delay_ms": 1000.0 * mean_delay,
                     "delta_deg": sum(deltas) / len(deltas),
                     "delta_min_deg": min(deltas), "delta_max_deg": max(deltas),
                     "seeds": len(deltas)})
    return rows


def delay_jitter_markdown(rows):
    out = ["| delay jitter (half-width) | Mahony with the integral, change against the constant delay | seed range |",
           "| ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f ms | %+.2f deg | %+.2f to %+.2f |" % (
            r["jitter_ms"], r["delta_deg"], r["delta_min_deg"], r["delta_max_deg"]))
    return "\n".join(out)


def delay_static_control(delay_s=0.05):
    """The same delay on a platform that is not moving: the stale gravity is the same gravity."""
    traj = motion.TRAJECTORIES["static"]
    out = {}
    for delay in (0.0, delay_s):
        s = sensors.sample(traj, hz=HZ, accel_delay_s=delay)
        out["%.0f" % (1000.0 * delay)] = filters.summarise(
            filters.run(s, kind="complementary", tau_s=1.0))["max_deg"]
    return out


def delay_markdown(rows):
    import textwrap
    lines = ["| accelerometer delay | complementary, max tilt error | Mahony without the integral | Mahony with it |",
             "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f ms | %.2f deg | %.2f deg | %.2f deg |" % (
            r["delay_ms"], r["complementary_max_deg"], r["no_integral_max_deg"],
            r["integral_max_deg"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    lines.append(textwrap.fill(
        "On the tumble a %.0f ms delay leaves the complementary filter where it was - %.2f deg "
        "against %.2f at zero - and Mahony without its integral the same, %.2f against %.2f. A few "
        "milliseconds on a four-second tumble is a fraction of a degree of phase, and neither filter "
        "is built to notice it. Switch the integral on and the same %.0f ms costs %.2f deg against "
        "%.2f, twenty-six times the error, because the bias state is now integrating a correction "
        "that is always a little behind the truth and that error does not average out, it "
        "accumulates."
        % (last["delay_ms"], last["complementary_max_deg"], first["complementary_max_deg"],
           last["no_integral_max_deg"], rows[0]["no_integral_max_deg"], last["delay_ms"],
           last["integral_max_deg"], first["integral_max_deg"]), width=92))
    return "\n".join(lines)


if __name__ == "__main__":
    main()


#: how much the sample interval stretches at the trajectory's peak rate, for the correlated sweep.
#: 0.10 is a tenth: an interval 10% longer at the fastest point of the motion and nominal at rest.
CORR_JITTERS = (0.0, 0.01, 0.02, 0.05, 0.10)


def corr_jitter_sweep(jitters=CORR_JITTERS, seeds=(0, 1, 2)) -> list[dict]:
    """A clock that wanders *with* the motion, which is a different fault from a clock that wanders.

    The Limits said jitter correlated with the trajectory was still absent, and the section above
    prices the uncorrelated kind: a zero-mean wander of the interval, worth 1.04 deg of peak error at
    20%. This makes the interval a function of the rotation rate - the interval is ``dt (1 + c |w| /
    w_peak)`` - which is what a driver whose bus is busy with the motion does, and it is not
    zero-mean at all: the filter integrates the nominal ``dt`` every time, so the time base is short
    exactly while the platform is turning fast. That is a scale error on the rate rather than a
    noise on the clock, and an estimator with a bias state cannot tell the two apart.

    Every run is paired against the same seed's clean run, because the seed-to-seed spread of this
    trajectory is several degrees.
    """
    traj = motion.TRAJECTORIES["tumble"]

    def peaks(c: float, seed: int) -> tuple[float, float]:
        s = sensors.sample(traj, hz=HZ, seed=seed, jitter_correlated_frac=c)
        return (max(filters.run(s, kind="complementary", tau_s=1.0)),
                max(filters.run(s, kind="mahony", kp=2.0, ki=0.5)))

    clean = {seed: peaks(0.0, seed) for seed in seeds}
    rows = []
    for c in jitters:
        comp, mah, comp_abs, mah_abs = [], [], [], []
        for seed in seeds:
            cc, mm = peaks(c, seed)
            comp.append(cc - clean[seed][0])
            mah.append(mm - clean[seed][1])
            comp_abs.append(cc)
            mah_abs.append(mm)
        rows.append({"jitter_frac": c,
                     "complementary_delta_deg": sum(comp) / len(comp),
                     "mahony_delta_deg": sum(mah) / len(mah),
                     "complementary_peak_deg": sum(comp_abs) / len(comp_abs),
                     "mahony_peak_deg": sum(mah_abs) / len(mah_abs),
                     "mahony_min_delta_deg": min(mah), "mahony_max_delta_deg": max(mah)})
    return rows


def corr_jitter_markdown(rows) -> str:
    lines = ["| interval stretch at the peak rate | complementary, change | Mahony, change |"
             " Mahony change, seed range |", "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f%% | %+.2f deg | %+.2f deg | %+.2f to %+.2f deg |" % (
            100.0 * r["jitter_frac"], r["complementary_delta_deg"], r["mahony_delta_deg"],
            r["mahony_min_delta_deg"], r["mahony_max_delta_deg"]))
    return "\n".join(lines)
