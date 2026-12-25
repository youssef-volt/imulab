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
    #: the table and nothing else. This used to carry its own start and end markers, which meant it
    #: could not be handed to ``replace_block`` without nesting a second pair inside the first - and
    #: that is why the drops table was never wired into ``main`` at all, and why the drops table in
    #: the README was the one table a generator run could not have caught drifting.
    out = ["| samples dropped | complementary, peak | Mahony, peak |",
           "| ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f%% | %.2f deg | %.2f deg |" % (
            100.0 * r["drop_prob"], r["complementary_deg"], r["mahony_deg"]))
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



#: how wrong the third source is, as a fraction of the acceleration it reports: a scale error, which
#: is the error a reference actually has and the one that does not average out
ODOM_SCALE_ERROR = (0.0, 0.01, 0.02, 0.05, 0.10)

#: and one white-noise row, to show what a reference's noise costs by comparison - nothing much,
#: because the filter averages it over its own time constant
ODOM_NOISE_M_S2 = 0.5


def third_source_case(accels=ACCELS, scales=ODOM_SCALE_ERROR, noise_m_s2=ODOM_NOISE_M_S2,
                      duration_s=20.0):
    """What a third source buys, which the Limits say is not here.

    The Limits say a moving platform's linear acceleration lands in the accelerometer's channel and
    nothing distinguishes it from gravity, that the magnitude gate does not help because the estimate
    is seeded from the accelerometer that is already wrong, and that there is no estimator here which
    fuses a third source - which is what a real platform does about it. This is that third source in
    the smallest form that answers the question: something outside the IMU knows the platform's
    acceleration, and the filter subtracts it before taking its tilt.

    What the reference costs is its own error, and there are two kinds. A scale error does not average
    out - it leaves `a * eps` of acceleration behind for as long as the platform accelerates, which is
    `atan(a eps / g)` of tilt and is the closed form the table is checked against. White noise does
    average out, over the filter's own time constant, so the noise row is there to say that the
    reference's noise is not the problem its bias is.

    A perfect reference is the control: the filter has to come back to the error the same run has
    without any platform acceleration at all, or the correction is not doing what it says. The gyro's
    bias is off throughout, because its own drift over twenty seconds is larger than everything the
    reference does here and the two could not be read apart.
    """
    import imulab.motion as motion
    import imulab.sensors as sensors
    import imulab.filters as filters
    import random as _random
    rows = []
    for a in accels:
        traj = motion.linear_accel((a, 0.0, 0.0), duration_s=duration_s)
        #: the gyro's bias is off in this table on purpose: with it on, its own drift over twenty
        #: seconds is larger than everything the reference does here and the two cannot be read
        #: apart. The bias case is the section above; this one is about the reference.
        stream = sensors.sample(traj, seed=1, gyro_bias_dps=(0.0, 0.0, 0.0))
        without = filters.summarise(filters.run(stream, kind="complementary", tau_s=1.0))["final_deg"]
        cases = [("scale", eps, 0.0) for eps in scales] + [("noise", 0.0, noise_m_s2)]
        for kind, eps, sigma in cases:
            rng = _random.Random(2024 + int(a * 1000) + int(eps * 1e5) + int(sigma * 1e4))
            corrected = dict(stream)
            #: what the reference reports is the platform's acceleration times (1 + eps) plus its own
            #: noise, so subtracting it leaves `a * eps` behind - a bias while the platform accelerates
            corrected["rows"] = [
                dict(row, accel=(row["accel"][0] - a * (1.0 + eps) - rng.gauss(0.0, sigma),
                                 row["accel"][1], row["accel"][2]))
                for row in stream["rows"]]
            rep = filters.summarise(filters.run(corrected, kind="complementary", tau_s=1.0))
            rows.append({"accel_mps2": a, "kind": kind, "scale_error": eps,
                         "noise_m_s2": sigma, "final_deg": rep["final_deg"],
                         "without_deg": without,
                         "closed_form_deg": math.degrees(math.atan(a * eps / motion.G))})
    return rows


def third_source_markdown(rows) -> str:
    import textwrap
    out = ["| platform acceleration | what the reference gets wrong | tilt error with the third "
           "source | without it | what the left-over acceleration should cost, atan(a eps / g) |",
           "| ---: | --- | ---: | ---: | ---: |"]
    for r in rows:
        if r["kind"] == "scale":
            what = "%.0f%% of the acceleration" % (100.0 * r["scale_error"])
        else:
            what = "%.1f m/s2 of white noise" % r["noise_m_s2"]
        out.append("| %.1f m/s2 | %s | %.2f deg | %.2f deg | %.2f deg |" % (
            r["accel_mps2"], what, r["final_deg"], r["without_deg"], r["closed_form_deg"]))
    out.append("")
    perfect = [r for r in rows if r["kind"] == "scale" and r["scale_error"] == 0.0]
    noisy = [r for r in rows if r["kind"] == "noise"]
    scale = [r for r in rows if r["kind"] == "scale" and r["scale_error"] > 0.0]
    out.append(textwrap.fill(
        "The zero-error rows are the control: with a reference that knows the acceleration exactly "
        "and a gyro with no bias, every platform acceleration comes back to %.2f to %.2f degrees, so "
        "the 5 m/s2 row's %.2f degrees was the accelerometer's blindness and subtracting the "
        "acceleration removes it. What the reference costs is a scale error and not noise: %.1f m/s2 "
        "of white noise on the same run costs %.2f degrees, because the filter averages it over its "
        "own time constant, while a %.0f%% scale error on the 5 m/s2 platform leaves %.1f m/s2 behind "
        "and costs %.2f degrees against atan(a eps / g)'s %.2f - a bias that lasts as long as the "
        "acceleration does is not averaged at all, and the closed form is what the filter lands on."
        % (min(r["final_deg"] for r in perfect), max(r["final_deg"] for r in perfect),
           max(r["without_deg"] for r in perfect), noisy[0]["noise_m_s2"],
           max(r["final_deg"] for r in noisy),
           100.0 * max(r["scale_error"] for r in scale),
           max(r["accel_mps2"] for r in scale) * max(r["scale_error"] for r in scale),
           max(r["final_deg"] for r in scale), max(r["closed_form_deg"] for r in scale)),
        width=92))
    out.append("")
    out.append(textwrap.fill(
        "So a third source is worth what its bias is worth rather than what its noise is worth, and "
        "the number it is worth is set by the reference rather than by the filter - which is why a "
        "real platform spends its effort on calibrating the reference. What this is not: a lag on the "
        "reference, which would leave the difference of two accelerations behind and is worse than "
        "either error here, and a reference that only exists in some conditions, which is a "
        "scheduling question and not a filter one.", width=92))
    return "\n".join(out)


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


#: the skew the block's single calibration matrix puts on the accelerometer when it is applied to it.
#: The Limits say the calibration model has no matrix per sensor; this is what applying the gyro's
#: matrix to the accelerometer costs, and the accelerometer is the sensor that has its own.
ACCEL_SKEWS = (0.0, 1.0, 2.0, 5.0)


def _skewed_accel(stream, matrix):
    """The same sample stream with the calibration matrix applied to the accelerometer's reading."""
    out = dict(stream)
    out["rows"] = [dict(r, accel=sensors._apply(matrix, r["accel"])) for r in stream["rows"]]
    return out


def accel_skew_rows(skews_deg=ACCEL_SKEWS, traj_name="tumble"):
    """A block calibrated with one matrix, which is the one the accelerometer did not need.

    The Limits say the calibration model has no separate matrix per sensor, and the section above
    prices the gyro's half. This is the other half: the accelerometer's axes are its own, so applying
    the block's matrix to its reading puts a skew on the gravity it reports. That error is a
    distortion in the body frame and not a bias in the gyro's frame, so the platform's own rotation
    turns it while the estimator watches, and an integral that learns a bias has nothing to learn it
    from. The zero-skew row is the control: it has to be the clean run, and the gyro column has to be
    the table above's.
    """
    traj = motion.TRAJECTORIES[traj_name]
    base = sensors.sample(traj, hz=HZ)
    rows = []
    for sk in skews_deg:
        m = sensors.calibration_matrix(skew_deg=(sk, sk, sk))
        s = _skewed_accel(base, m) if sk else base
        comp = filters.summarise(filters.run(s, kind="complementary", tau_s=1.0))["max_deg"]
        noint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.0))["max_deg"]
        withint = filters.summarise(filters.run(s, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
        s_gyro = sensors.sample(traj, hz=HZ, gyro_calibration=m)
        gyro = filters.summarise(filters.run(s_gyro, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
        gyro_comp = filters.summarise(filters.run(s_gyro, kind="complementary", tau_s=1.0))["max_deg"]
        gyro_noint = filters.summarise(filters.run(s_gyro, kind="mahony", kp=2.0, ki=0.0))["max_deg"]
        rows.append({"skew_deg": sk, "complementary_max_deg": comp,
                     "no_integral_max_deg": noint, "integral_max_deg": withint,
                     "gyro_skew_integral_deg": gyro, "gyro_skew_complementary_deg": gyro_comp,
                     "gyro_skew_no_integral_deg": gyro_noint,
                     "integral_cost_deg": withint - noint})
    return rows


def accel_skew_markdown(rows) -> str:
    import textwrap
    lines = ["| the block's skew, on the accelerometer | complementary, max tilt error "
             "| Mahony without the integral | Mahony with it | the same skew on the gyro, with the integral "
             "| what the integral costs |",
             "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f deg | %.2f deg | %.2f deg | %.2f deg | %.2f deg | %+.2f deg |" % (
            r["skew_deg"], r["complementary_max_deg"], r["no_integral_max_deg"],
            r["integral_max_deg"], r["gyro_skew_integral_deg"], r["integral_cost_deg"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    turn = [r for r in rows if r["integral_cost_deg"] > 0.0][0]
    gyro_comp = [r["gyro_skew_complementary_deg"] for r in rows]
    gyro_noint = [r["gyro_skew_no_integral_deg"] for r in rows]
    lines.append(textwrap.fill(
        "The zero row is the control and it is the clean run: %.2f degrees on the complementary filter, "
        "%.2f on Mahony without its integral and %.2f with it, which is the table above's own first row. "
        "One degree of the block's skew on the accelerometer takes that advantage away - %.2f against "
        "%.2f - and two degrees reverses it, %.2f against %.2f, so the estimator that beats the others "
        "on a gyro bias is the one a distorted gravity reference ruins. At %.1f degrees it is %.2f "
        "against %.2f." % (
            first["complementary_max_deg"], first["no_integral_max_deg"], first["integral_max_deg"],
            [r for r in rows if r["skew_deg"] == 1.0][0]["integral_max_deg"],
            [r for r in rows if r["skew_deg"] == 1.0][0]["no_integral_max_deg"],
            turn["integral_max_deg"], turn["no_integral_max_deg"],
            last["skew_deg"], last["integral_max_deg"], last["no_integral_max_deg"]), width=92))
    lines.append("")
    lines.append(textwrap.fill(
        "The two halves of a block calibration do not fail the same way, and the half a shared matrix "
        "leaves out is the dearer one. A skew on the gyro is a stretch of the rate: the estimators that "
        "level on the accelerometer barely move - %.2f and %.2f at %.1f degrees against the clean "
        "%.2f and %.2f - and the integral pays for it, %.2f, because it learns a bias from a rate that "
        "is wrong in a way no bias absorbs. A skew on the accelerometer is a distortion of the reference "
        "itself: everything moves (%.2f and %.2f at the same %.1f degrees) and the integral moves "
        "furthest, %.2f, because it integrates an error the platform's own rotation keeps turning into a "
        "bias that is not there. Which half is dearer depends on how big the skew is: at one degree it is "
        "the gyro's, %.2f against %.2f, and from two degrees up it is the accelerometer's, %.2f against "
        "%.2f at two and %.2f against %.2f at %.1f - so the crossing is somewhere near a degree and a "
        "half and the gap widens with the skew. Past it, the sensor the matrix is not applied to is the "
        "one that costs the most." % (
            gyro_comp[-1], gyro_noint[-1], last["skew_deg"],
            first["complementary_max_deg"], first["no_integral_max_deg"],
            last["gyro_skew_integral_deg"], last["complementary_max_deg"],
            last["no_integral_max_deg"], last["skew_deg"], last["integral_max_deg"],
            [r for r in rows if r["skew_deg"] == 1.0][0]["gyro_skew_integral_deg"],
            [r for r in rows if r["skew_deg"] == 1.0][0]["integral_max_deg"],
            [r for r in rows if r["skew_deg"] == 2.0][0]["integral_max_deg"],
            [r for r in rows if r["skew_deg"] == 2.0][0]["gyro_skew_integral_deg"],
            last["integral_max_deg"], last["gyro_skew_integral_deg"], last["skew_deg"]), width=92))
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


#: every block the generator owns, in the order ``main`` writes them. The two directions are checked
#: where each can fail: this list against the README (a block in the file that is not in the list, or
#: a name appearing twice, is a table nothing rewrites) by the tests, and the list against what
#: ``main`` actually writes by the assertion at the end of ``main`` itself - a section whose writer
#: was added but never wired in is how the drops, delay and correlated-clock tables sat in the README
#: for three passes with no generator behind them.
README_BLOCKS = ("errors", "noise", "bias", "bias_estimate", "linear_accel", "accel_gate",
                 "gate_control", "hard_iron", "scale", "jitter", "drops", "delay", "corr_jitter",
                 "clock", "clock_closed", "delay_jitter", "skew", "soft_iron", "soft_iron_rotation",
                 "misalignment", "misalignment_static", "mount_drift", "third_source",
                 "heading_tilt", "reference_error", "declination", "accel_skew")

#: what ``replace_block`` was actually asked to write this run, so ``main`` can be checked against
#: the list above rather than against its own intentions
WRITTEN = []


def replace_block(path, name, text):
    src = path.read_text()
    start, end = "<!-- %s:start -->" % name, "<!-- %s:end -->" % name
    if start not in src or end not in src:
        raise SystemExit("README has no %s block" % name)
    if src.count(start) != 1 or src.count(end) != 1:
        raise SystemExit("README has %d %s blocks" % (src.count(start), name))
    i = src.index(start) + len(start)
    j = src.index(end)
    path.write_text(src[:i] + "\n" + text.strip() + "\n" + src[j:])
    WRITTEN.append(name)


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
    third = third_source_case()
    data["third_source"] = third
    replace_block(README, "third_source", third_source_markdown(third))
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
    drops = drop_sweep()
    data["drops"] = drops
    replace_block(README, "drops", drop_markdown(drops))
    delay = delay_sweep()
    data["delay"] = delay
    replace_block(README, "delay", delay_table(delay))
    corr = corr_jitter_sweep()
    data["corr_jitter"] = corr
    replace_block(README, "corr_jitter", corr_jitter_markdown(corr))
    clock = clock_case()
    data["clock"] = clock
    replace_block(README, "clock", clock_markdown(clock))
    closed = clock_closed_form()
    data["clock_closed_form"] = closed
    replace_block(README, "clock_closed", clock_closed_markdown(closed))
    djit = delay_jitter_sweep()
    data["delay_jitter"] = djit
    replace_block(README, "delay_jitter", delay_jitter_markdown(djit))
    skew = skew_case()
    data["skew"] = skew
    replace_block(README, "skew", skew_markdown(skew))
    askew = accel_skew_rows()
    data["accel_skew"] = askew
    replace_block(README, "accel_skew", accel_skew_markdown(askew))
    soft = sensors.soft_iron_rows()
    soft_rot = sensors.soft_iron_rotation_rows()
    htilt = sensors.heading_tilt_rows()
    replace_block(README, "heading_tilt", sensors.heading_tilt_markdown(htilt))
    ref = sensors.reference_error_rows()
    replace_block(README, "reference_error", sensors.reference_error_markdown(ref))
    dec = sensors.declination_rows()
    replace_block(README, "declination", sensors.declination_markdown(dec))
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
        "<h2>A mounting angle that creeps</h2>" + _table(drift_markdown(drift)) +
        "<h2>A clock that is simply wrong</h2>" + _table(clock_markdown(clock)) +
        _table(clock_closed_markdown(closed)) +
        "<h2>The reference the detector is handed</h2>" +
        _table(sensors.reference_error_markdown(ref)) +
        "<h2>A reference pointing the wrong way</h2>" +
        _table(sensors.declination_markdown(dec)))
    for r in errors:
        print("%-8s %-28s rms %6.2f  max %6.2f" % (
            r["trajectory"], r["estimator"], r["rms_deg"], r["max_deg"]))
    #: a block in the list that nothing wrote, or one written twice, is a table the README claims is
    #: generated and is not. This runs at the end, after every writer, so it cannot pass on a promise.
    missing = [name for name in README_BLOCKS if name not in WRITTEN]
    extra = [name for name in WRITTEN if name not in README_BLOCKS]
    if missing or extra:
        raise SystemExit("blocks not written: %s; written but unlisted: %s" % (missing, extra))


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


def delay_table(rows):
    """The delay table on its own, which is what the README's block holds."""
    lines = ["| accelerometer delay | complementary, max tilt error | Mahony without the integral | Mahony with it |",
             "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f ms | %.2f deg | %.2f deg | %.2f deg |" % (
            r["delay_ms"], r["complementary_max_deg"], r["no_integral_max_deg"],
            r["integral_max_deg"]))
    return "\n".join(lines)


def delay_markdown(rows):
    import textwrap
    lines = [delay_table(rows), ""]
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


#: the lag a timestamp is given, seconds. The same number is applied two ways - to every stamp, and
#: to one sensor's data - and the two readings are what the section is for
STAMP_LAGS = (0.01, 0.05, 0.2)


def stamp_lag_rows(lags=STAMP_LAGS, seeds=(1, 2, 3)):
    """A timestamp with a lag of its own, against the same lag on one sensor's data.

    The Limits say what is still absent is "a timestamp with a lag of its own". It is here, and it
    is the one timing fault in this file that costs nothing: the filter reads intervals, and a lag
    shared by the whole stream leaves every interval exactly where it was. The same lag on the
    accelerometer's data alone - the delay section's fault - is the other row of each pair, because
    a table that showed only the first would leave a reader thinking a lag is always free.
    """
    traj = motion.TRAJECTORIES["tumble"]

    def peaks(**kw):
        out = []
        for seed in seeds:
            s = sensors.sample(traj, hz=HZ, seed=seed, **kw)
            out.append((max(filters.run(s, kind="complementary", tau_s=1.0)),
                        max(filters.run(s, kind="mahony", kp=2.0, ki=0.5))))
        return out

    clean = peaks()
    rows = []
    for lag in lags:
        for label, kw in (("every stamp", {"stamp_lag_s": lag}),
                          ("the accelerometer's data", {"accel_delay_s": lag})):
            got = peaks(**kw)
            rows.append({"lag_s": lag, "applied_to": label,
                         "complementary_delta_deg": sum(g[0] - c[0] for g, c in zip(got, clean))
                         / len(seeds),
                         "mahony_delta_deg": sum(g[1] - c[1] for g, c in zip(got, clean))
                         / len(seeds),
                         "mahony_peak_deg": sum(g[1] for g in got) / len(seeds)})
    return rows


def stamp_lag_markdown(rows) -> str:
    lines = ["| the lag | applied to | complementary, change | Mahony, change | Mahony peak |",
             "| ---: | --- | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f ms | %s | %+.3f deg | %+.3f deg | %.2f deg |"
                     % (1000.0 * r["lag_s"], r["applied_to"], r["complementary_delta_deg"],
                        r["mahony_delta_deg"], r["mahony_peak_deg"]))
    return "\n".join(lines)



def corr_jitter_markdown(rows) -> str:
    lines = ["| interval stretch at the peak rate | complementary, change | Mahony, change |"
             " Mahony change, seed range |", "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f%% | %+.2f deg | %+.2f deg | %+.2f to %+.2f deg |" % (
            100.0 * r["jitter_frac"], r["complementary_delta_deg"], r["mahony_delta_deg"],
            r["mahony_min_delta_deg"], r["mahony_max_delta_deg"]))
    return "\n".join(lines)

#: clock scales: the interval the filter is given, against the true one. Above one is a clock that
#: loses time - the filter believes the run lasted that much longer than it did - and one is the
#: nominal clock, bit-identical to the streams every other table here was built from.
CLOCK_SCALES = (1.0, 1.001, 1.005, 1.01, 1.02, 1.05)


def clock_case(scales=CLOCK_SCALES, traj_name="tumble"):
    """A clock wrong by a constant factor, which a calibration can absorb and a filter cannot see.

    The Limits used to say this was the one timing fault left out, and that a calibration absorbs it.
    Every sample here carries an interval ``clock_scale`` times the true one, which is what a filter
    reading its own clock sees when that clock runs fast or slow: the rate is right and the time base
    is not, so the integrated angle is scaled by the same factor, and the error grows with how far
    the platform has turned rather than with the time elapsed. Two things follow that the scale
    section does not have. It is invisible to a platform that is not turning, like a scale error -
    and unlike a scale error it multiplies the bias and the noise as well, because it is the interval
    that is wrong and everything integrated over it is scaled with the rate. The last three columns
    are the Limits' own claim measured: the same run with a gyro calibration of ``1 / clock_scale``,
    and the rotation that calibration contains.
    """
    traj = motion.TRAJECTORIES[traj_name]
    rows = []
    for scale in scales:
        smp = sensors.sample(traj, hz=HZ, clock_scale=scale)
        comp = filters.summarise(filters.run(smp, kind="complementary", tau_s=1.0))["max_deg"]
        noint = filters.summarise(filters.run(smp, kind="mahony", kp=2.0, ki=0.0))["max_deg"]
        withint = filters.summarise(filters.run(smp, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
        # the calibration the Limits promise: the reciprocal of the clock scale, on every axis
        cal = sensors.calibration_matrix(scale_pct=1.0 / scale - 1.0)
        parts = sensors.polar_parts(cal)
        smp_cal = sensors.sample(traj, hz=HZ, clock_scale=scale, gyro_calibration=cal)
        comp_cal = filters.summarise(filters.run(smp_cal, kind="complementary", tau_s=1.0))["max_deg"]
        int_cal = filters.summarise(filters.run(smp_cal, kind="mahony", kp=2.0, ki=0.5))["max_deg"]
        # the same size of fault arriving through the sensor instead of the clock, so the difference
        # between the two sections is a computed number and not a sentence about one
        smp_sensor = sensors.sample(traj, hz=HZ, gyro_scale_error_pct=scale - 1.0)
        sensor_side = filters.summarise(filters.run(smp_sensor, kind="mahony", kp=2.0,
                                                    ki=0.5))["max_deg"]
        sensor_side_comp = filters.summarise(filters.run(smp_sensor, kind="complementary",
                                                         tau_s=1.0))["max_deg"]
        rows.append({"clock_pct": 100.0 * (scale - 1.0),
                     "sensor_side_integral_max_deg": sensor_side,
                     "sensor_side_complementary_max_deg": sensor_side_comp,
                     "complementary_max_deg": comp,
                     "no_integral_max_deg": noint,
                     "integral_max_deg": withint,
                     "calibrated_complementary_max_deg": comp_cal,
                     "calibrated_integral_max_deg": int_cal,
                     "calibration_rotation_deg": parts["rotation_deg"],
                     "calibration_stretch_pct": max(abs(x) for x in parts["stretch_pct"])})
    return rows


def clock_markdown(rows) -> str:
    import textwrap
    lines = ["| clock error | complementary, peak tilt error | Mahony without the integral | Mahony with it | with the 1/scale calibration, complementary | with it, Mahony | the rotation in that calibration |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %+.1f%% | %.2f deg | %.2f deg | %.2f deg | %.2f deg | %.2f deg | %.2f deg |" % (
            r["clock_pct"], r["complementary_max_deg"], r["no_integral_max_deg"],
            r["integral_max_deg"], r["calibrated_complementary_max_deg"],
            r["calibrated_integral_max_deg"], r["calibration_rotation_deg"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    turning = [r for r in rows if r["clock_pct"] > 0.0]
    pair = turning[-2] if len(turning) > 1 else turning[-1]
    lines.append(textwrap.fill(
        "The estimator with an integral is the one this ruins, and monotonically: Mahony takes the "
        "tumble from %.2f deg to %.2f at %.1f%%, %.2f at %.1f%%, %.2f at %.1f%%, %.2f at %.1f%% and "
        "%.2f at %.1f%%. The two estimators without one pay less and pay it the same way - %.2f to "
        "%.2f, %.2f, %.2f, %.2f and %.2f - because a clock error is a rate error and neither of them "
        "has anything that claims to know the rate. The %.1f%% row is where the two sections can be "
        "compared directly: the same size of fault arriving through the sensor instead of the clock "
        "costs %.2f deg for the complementary filter and %.2f for the integral, against %.2f and "
        "%.2f here. The gap between them is the one thing a clock does that a gyro scale error does "
        "not - it scales the bias and the noise with the rate, because it is the interval that is "
        "wrong and everything integrated over it goes with it. Apply the reciprocal calibration and "
        "both come back: %.2f deg against %.2f for the complementary filter, %.2f against %.2f for "
        "the integral, which is the Limits' claim measured rather than assumed, and what is left over "
        "is the bias integrated over the longer interval too. The rotation in that calibration is "
        "%.2f deg at every row, so the half of a calibration a mounting can supply cannot touch this: "
        "a clock error is a stretch on all three axes at once."
        % (first["integral_max_deg"], turning[0]["integral_max_deg"], turning[0]["clock_pct"],
           turning[1]["integral_max_deg"], turning[1]["clock_pct"],
           turning[2]["integral_max_deg"], turning[2]["clock_pct"],
           turning[3]["integral_max_deg"], turning[3]["clock_pct"],
           last["integral_max_deg"], last["clock_pct"],
           first["complementary_max_deg"], turning[0]["complementary_max_deg"],
           turning[1]["complementary_max_deg"], turning[2]["complementary_max_deg"],
           turning[3]["complementary_max_deg"], last["complementary_max_deg"],
           pair["clock_pct"], pair["sensor_side_complementary_max_deg"],
           pair["sensor_side_integral_max_deg"], pair["complementary_max_deg"],
           pair["integral_max_deg"],
           last["calibrated_complementary_max_deg"], first["complementary_max_deg"],
           last["calibrated_integral_max_deg"], first["integral_max_deg"],
           last["calibration_rotation_deg"]), width=92))
    return "\n".join(lines)


def clock_closed_form(scales=CLOCK_SCALES[1:], rate_rad_s=0.5, duration_s=20.0):
    """The same fault where the error is a formula instead of a column of numbers.

    Held level and turning at a constant rate, a filter that integrates ``rate`` for ``clock_scale``
    times the true interval at every sample has turned ``clock_scale`` times the true angle, so its
    error is ``|clock_scale - 1| * rate * duration`` in radians - the angle turned, not the time
    elapsed. The closed form here carries one more term, and it is a property of the code rather than
    of the fault: the filter integrates the first sample too, so it integrates N intervals where the
    truth advanced N - 1. At 0.5 rad/s that is 0.14 degrees on its own, which is not negligible
    against a 0.1% clock, so it is in the formula and not in a footnote. Bias and noise are switched
    off, so what is left in the last column is arithmetic and nothing else.
    """
    dt = 1.0 / HZ
    rows = []
    for scale in scales:
        traj = motion.yaw_sweep(rate_rad_s=rate_rad_s, duration_s=duration_s,
                                pitch_rad=0.0, roll_rad=0.0)
        smp = sensors.sample(traj, hz=HZ, gyro_bias_dps=(0.0, 0.0, 0.0),
                             gyro_noise_dps_sqrt_hz=0.0, accel_noise_mg=0.0, mag_noise_ut=0.0,
                             clock_scale=scale)
        n = len(smp["rows"])
        integrated = rate_rad_s * n * dt * scale
        turned = rate_rad_s * (n - 1) * dt
        measured = filters.run(smp, kind="gyro_only", use_accel=False)[-1]
        closed = math.degrees(abs(integrated - turned))
        rows.append({"clock_pct": 100.0 * (scale - 1.0), "rate_rad_s": rate_rad_s,
                     "duration_s": (n - 1) * dt, "samples": n,
                     "formula_deg": math.degrees(abs(scale - 1.0) * turned),
                     "lead_deg": math.degrees(rate_rad_s * dt * scale),
                     "closed_form_deg": closed, "measured_deg": measured,
                     "difference_deg": measured - closed})
    return rows


def clock_closed_markdown(rows) -> str:
    import textwrap
    lines = ["| clock error | rate | duration | closed form, the angle integrated minus the angle turned | gyro only, final error | difference |",
             "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %+.1f%% | %.2f rad/s | %.0f s | %.6f deg | %.6f deg | %+.1e deg |" % (
            r["clock_pct"], r["rate_rad_s"], r["duration_s"], r["closed_form_deg"],
            r["measured_deg"], r["difference_deg"]))
    lines.append("")
    first, last = rows[0], rows[-1]
    lines.append(textwrap.fill(
        "The last column is the whole check: at a clock %.1f%% slow the formula says %.6f degrees "
        "and the estimator comes out at %.6f, and at %.1f%% %.6f against %.6f, with bias and noise "
        "off so there is nothing else in the number. The formula is not quite "
        "`|scale - 1| * rate * duration`, and the difference is worth stating rather than folding "
        "away: at %.1f%% that simpler form gives %.4f deg, while the filter integrates one interval "
        "more than the truth advanced - %.4f deg at this rate - so the exact form is %.6f. That "
        "bookkeeping term is one sample and it is in every table in this file, which is why it is "
        "usually invisible; here it is a quarter of the fault at the bottom row, and it is the "
        "difference between a check that matches to the last digit and one that misses by a fifth of "
        "a degree and is explained away. What the table shows about the fault itself is the shape: "
        "the error is set by the angle turned, not by the time elapsed, which is why the tumble's "
        "column is not a formula - its rate reverses - and why a run that holds still costs nothing "
        "at all."
        % (last["clock_pct"], last["closed_form_deg"], last["measured_deg"],
           first["clock_pct"], first["closed_form_deg"], first["measured_deg"],
           last["clock_pct"], last["formula_deg"], last["lead_deg"], last["closed_form_deg"]),
        width=92))
    return "\n".join(lines)


def clock_static_control(scale=1.02):
    """The same fault on a platform that is not turning: there is no rate to multiply.

    Two rows, because the interesting control is the one with the sensors switched off: a clock that
    is wrong cannot misintegrate a rate of zero, so with no bias and no noise the error is exactly
    zero at both scales and the fault is invisible. With the bias left in, the only thing that moves
    is the bias - integrated over the longer interval the filter believes - and that is the residual
    the clock leaves on a platform that is holding still.
    """
    traj = motion.TRAJECTORIES["static"]
    out = {}
    for label, kw in (("quiet", {"gyro_bias_dps": (0.0, 0.0, 0.0), "gyro_noise_dps_sqrt_hz": 0.0,
                                 "accel_noise_mg": 0.0}),
                      ("with the bias", {})):
        for s in (1.0, scale):
            smp = sensors.sample(traj, hz=HZ, clock_scale=s, **kw)
            out["%s, %.2f" % (label, s)] = filters.summarise(
                filters.run(smp, kind="complementary", tau_s=1.0))["max_deg"]
    return out


if __name__ == "__main__":
    main()
