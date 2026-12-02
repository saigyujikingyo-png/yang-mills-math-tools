"""Analyse the six-twist positive Wilson ensemble with its prespecified ordinary purity."""
import argparse
import gzip
import hashlib
import io
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import t as student

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scalar.mixed_paired_center_replication import covariances, observed_trips
from scalar.mixed_paired_flux_temper import BIN, DATA, path, settings, validate


OLD = DATA.parent/"mixed_paired_half_box_data"/"analysis.json"
METRICS = ("f", "eta", "label_f", "label_eta", "log_f_over_eta")
THRESHOLD = (0.977038482, 0.977038484)


def read(t, i):
    packed = path(t, i).read_bytes()
    raw = gzip.decompress(packed)
    config = settings(t, i)
    validate(raw, config)
    a = np.loadtxt(io.BytesIO(raw))
    if (a.shape != (3072, 12) or not np.isfinite(a).all()
            or not np.array_equal(a[:, 0], np.arange(4, 12289, 4))):
        raise ValueError("Incorrect measurement shape or sweep indices")
    labels = a[:, 1].astype(int)
    u = a[:, 2:8]
    if (not np.array_equal(a[:, 1], labels) or labels.min() < 0 or labels.max() > 63
            or np.abs(u).max() > 1):
        raise ValueError("Unexpected twist signs")
    f = np.prod((1+u)/2, axis=1)
    eta = np.prod(1-(1-u[:, :3])*(1-u[:, 3:])/2, axis=1)
    if not np.allclose(np.column_stack((f, eta)), a[:, 8:10], atol=5e-14, rtol=0):
        raise ValueError("Six-bit Rao–Blackwell check failed")
    # Independent direct sum over the 64 signs on a fixed selection from each production ladder.
    subset = np.arange(0, len(u), 61)
    bits = ((np.arange(64)[:, None] >> np.arange(6)) & 1)
    probabilities = np.prod((1+(1-2*bits)[None, :, :]*u[subset, None, :])/2, axis=-1)
    pf = 1-2*((bits[:, :3]*bits[:, 3:]).sum(axis=1)%2)
    enum_error = float(max(np.max(abs(probabilities.sum(axis=1)-1)),
                           np.max(abs(probabilities[:, 0]-f[subset])),
                           np.max(abs(probabilities@pf-eta[subset]))))
    if enum_error > 5e-14:
        raise ValueError("Enumerating all 64 signs disagrees with a measured conditional mean")
    # Magnetic-flux decomposition of the same signed sum, computed before averaging.
    magnetic = np.zeros((len(u), 4))
    for m in range(8):
        active = np.array([(m >> j)&1 for j in range(3)], dtype=bool)
        probability = np.prod((1+np.where(active, -u[:, 3:], u[:, 3:]))/2, axis=1)
        magnetic[:, m.bit_count()] += probability*u[:, :3][:, active].prod(axis=1)
    if not np.allclose(magnetic.sum(axis=1), eta, rtol=0, atol=3e-14):
        raise ValueError("Magnetic sector weights do not reproduce the measured sign")
    label_eta = np.array([(-1)**((x&(x>>3)&7).bit_count()) for x in labels.tolist()])
    values = np.column_stack((f, eta, labels == 0, label_eta))
    tail = raw.splitlines()[-2:]
    swaps = np.array([list(map(int, s.split(b"/"))) for s in tail[0].split()[2:]])
    trips = np.array(tail[1].split()[2:], dtype=int)
    who = a[:, 10:].astype(int)
    if (not np.array_equal(a[:, 10:], who) or who.min() < 0 or who.max() >= 21
            or np.any(who[:, 0] == who[:, 1]) or trips.shape != (21,)
            or swaps.shape != (20, 2) or np.any(swaps[:, 1] != 6144)
            or np.any(swaps[:, 0] > swaps[:, 1]) or np.any(swaps[:, 0] < 0)):
        raise ValueError("Invalid temperature exchange or endpoint walkers")
    observed = observed_trips(who, 21)
    if np.any(observed > trips):
        raise ValueError("Saved trips exceed complete production trips")
    bins = np.bincount(labels, minlength=64)
    info = dict(seed=config[-2], start="hot" if config[-1] else "cold", warm_sweps=config[4],
                sign_enumerations=len(subset), maximum_64_sign_error=enum_error,
                sha256=hashlib.sha256(packed).hexdigest(), chain_means=values.mean(axis=0).tolist(),
                swaps=swaps.tolist(), per_walker_roundtrips=trips.tolist(),
                saved_roundtrips=observed.tolist(), real_twist_counts=bins.tolist(),
                twist_labels_visited=int(np.count_nonzero(bins)),
                saved_sign_changes=int(np.count_nonzero(np.diff(labels))),
                rb_axis_means=u.mean(axis=0).tolist())
    return values, info, magnetic


def magnetic_orbits(rows, f_rows):
    chains = rows.mean(axis=1)
    g = chains.mean(axis=0)
    if g[0] <= 0:
        return dict(relative_flux_weights_undefined=True)
    loo = (chains.sum(axis=0)-chains)/(len(chains)-1)
    cov = covariances(rows, 4)
    out = {}
    for label, coeff in (("one", [0, 1, 0, 0]), ("two", [0, 0, 1, 0]),
                         ("three", [0, 0, 0, 1]), ("sum", [0, 1, 1, 1])):
        c = np.asarray(coeff)
        point = c@g/g[0]
        grad = c/g[0]
        grad[0] -= point/g[0]
        leave = (loo@c)/loo[:, 0]
        se = max(math.sqrt((len(leave)-1)*np.var(leave)),
                 *(math.sqrt(max(0., grad@a@grad)) for a in cov.values()))
        out[label] = dict(raw_mean=float(point), se=se)
    joint = np.stack((f_rows, rows[:, :, 0]), axis=2)
    planes = joint.mean(axis=1)
    mu = planes.mean(axis=0)
    deletion = (planes.sum(axis=0)-planes)/(len(planes)-1)
    val = mu[0]/mu[1]
    dv = np.array([1., -val])/mu[1]
    jack = deletion[:, 0]/deletion[:, 1]
    ratio_se = max(math.sqrt((len(jack)-1)*np.var(jack)),
                   *(math.sqrt(max(0., dv@c@dv)) for c in covariances(joint, 4).values()))
    return dict(unnormalized_orbit_means=g.tolist(), magnetic_traces_over_Q=out,
                untwisted_probability_given_zero_magnetic=dict(mean=float(val), se=ratio_se))


def ratio(x):
    return math.log(x[0])-math.log(x[1]) if min(x[:2]) > 0 else None


def metrics(x):
    return [*map(float, x), ratio(x)]


def fit(rows):
    means = rows.mean(axis=1)
    g = means.mean(axis=0)
    size = len(means)
    leave = (means.sum(axis=0)-means)/(size-1)
    cov = covariances(rows, 4)
    point = metrics(g)
    transforms = []
    for k in range(5):
        grad = np.zeros(4)
        if k < 4:
            grad[k] = 1
        elif point[k] is not None and np.min(leave[:, :2]) > 0:
            grad[:2] = [1/g[0], -1/g[1]]
        else:
            transforms.append(dict(mean=point[k], se=None))
            continue
        jack = np.array([metrics(v)[k] for v in leave], dtype=float)
        jack_se = math.sqrt((size-1)*np.mean((jack-jack.mean())**2))
        working = {s: math.sqrt(max(0, grad@mat@grad)) for s, mat in cov.items()}
        transforms.append(dict(mean=point[k], se=max(jack_se, *working.values()), jackknife_se=jack_se,
                               se_by_method=working))
    paired = {}
    for name, contrast in (("f", np.array([1, 0, -1, 0.])), ("eta", np.array([0, 1, 0., -1]))):
        se = max(math.sqrt(max(0, contrast@c@contrast)) for c in cov.values())
        delta = float(contrast@g)
        paired[name] = dict(difference=delta, se=se, z=delta/se if se else None)
    return dict(observables=dict(zip(METRICS, transforms)),
                covariance_order=list(METRICS[:4]), covariance_by_method={k: v.tolist() for k, v in cov.items()},
                paired_RB_minus_label=paired)


def split_result(a, b):
    result = {}
    for key in METRICS:
        x, y = a["observables"][key], b["observables"][key]
        if any(v is None for v in (x["mean"], x["se"], y["mean"], y["se"])):
            result[key] = None
        else:
            change, se = x["mean"]-y["mean"], math.hypot(x["se"], y["se"])
            result[key] = dict(difference=change, se=se, z=change/se if se else None)
    return result


def paired_halves(rows):
    size = len(rows)
    first, last = np.split(rows, 2, axis=1)
    fs, ls = first.mean(axis=1), last.mean(axis=1)
    a0, b0 = fs.mean(axis=0), ls.mean(axis=0)
    first_point, last_point = metrics(a0), metrics(b0)
    out = {}
    for k, name in enumerate(METRICS):
        leave = []
        for i in range(size):
            a = metrics((fs.sum(axis=0)-fs[i])/(size-1))[k]
            b = metrics((ls.sum(axis=0)-ls[i])/(size-1))[k]
            if a is not None and b is not None:
                leave.append(b-a)
        if len(leave) != size or first_point[k] is None or last_point[k] is None:
            out[name] = None
            continue
        delta = last_point[k]-first_point[k]
        se = math.sqrt((size-1)*np.var(leave))
        out[name] = dict(difference=delta, se=se, z=delta/se if se else None)
    return out


def circle(t):
    all_chains = [read(t, i) for i in range(16)]
    rows = np.stack([r[0] for r in all_chains])
    infos = [r[1] for r in all_chains]
    magnetic = magnetic_orbits(np.stack([r[2] for r in all_chains]), rows[:, :, 0])
    samples = dict(all=fit(rows), a=fit(rows[:8]), b=fit(rows[8:]),
                   cold=fit(rows[::2]), hot=fit(rows[1::2]))
    tests = dict(B_minus_A=split_result(samples["b"], samples["a"]),
                 hot_minus_cold=split_result(samples["hot"], samples["cold"]),
                 second_minus_first=paired_halves(rows))
    trips = np.array([q["per_walker_roundtrips"] for q in infos])
    swap = np.sum([q["swaps"] for q in infos], axis=0)
    counts = np.sum([q["real_twist_counts"] for q in infos], axis=0)
    return dict(groups=samples, contrasts=tests, ladders=infos, total_trips=int(trips.sum()),
                supplemental_magnetic_orbits=magnetic,
                single_walker_trip_range=[int(trips.min()), int(trips.max())],
                whole_ladder_trip_range=[int(trips.sum(axis=1).min()), int(trips.sum(axis=1).max())],
                acceptance_per_window=(swap[:, 0]/swap[:, 1]).tolist(), pooled_real_twist_counts=counts.tolist(),
                per_ladder_distinct_twist_range=[int(min(d["twist_labels_visited"] for d in infos)),
                                                  int(max(d["twist_labels_visited"] for d in infos))])


def physical(bounds):
    lower, upper = max(0, bounds[0]), min(1., bounds[1])
    return [lower, upper] if lower <= upper else None


def fallback(old, circles):
    crit = student.isf(.05/10, 15)
    intervals = {}
    for t in (3, 6):
        for name in ("f", "eta"):
            obs = circles[t]["groups"]["all"]["observables"][name]
            intervals[f"{name}{t}"] = [max(1/64, obs["mean"]-crit*obs["se"]),
                                       min(1., obs["mean"]+crit*obs["se"])]
    ll, sl = old["log_ratio"], old["se_working"]
    if any(lo > hi for lo, hi in intervals.values()):
        return dict(intervals=intervals, physical_interval=None, input_conflict=True)
    low, high = ll-crit*sl+math.log(8), ll+crit*sl+math.log(8)
    for key, power in (("f3", 2), ("eta3", -2), ("f6", -1), ("eta6", 1)):
        lo, hi = intervals[key]
        change = [power*math.log(lo), power*math.log(hi)]
        low += min(change)
        high += max(change)
    raw = [math.exp(low), math.exp(high)]
    return dict(intervals=intervals, pure_interval_raw=raw, physical_interval=physical(raw))


def total(old, circles, group):
    row3, row6 = [circles[t]["groups"][group]["observables"]["log_f_over_eta"] for t in (3, 6)]
    if any(z is None for z in (row3["mean"], row3["se"], row6["mean"], row6["se"])):
        return None
    logp = math.log(8)+old["log_ratio"]+2*row3["mean"]-row6["mean"]
    sources = [old["se_working"], 2*row3["se"], row6["se"]]
    se = math.sqrt(sum(v*v for v in sources))
    df = 15 if group == "all" else 7
    crit = student.isf(.025, df)
    raw = [math.exp(logp-crit*se), math.exp(logp+crit*se)]
    return dict(log_p=logp, log_se=se, standard_errors_ordinary_short_long=sources,
                purity_point_raw=math.exp(logp), df=df, working_t95_raw=raw, physical_interval=physical(raw),
                lower_clears_sufficient_threshold=raw[0] > THRESHOLD[1] and raw[0] <= 1,
                upper_below_threshold=raw[1] < THRESHOLD[0])


def analyze(ordinary_file, output):
    circles = {t:circle(t) for t in (3, 6)}
    if ordinary_file == OLD and not ordinary_file.is_file():
        ordinary_file = OLD.with_name("ordinary3.json")
    old_bytes = ordinary_file.read_bytes()
    archive = json.loads(old_bytes)
    old = archive.get("ordinary3", archive)
    three_archive = archive if "circles" in archive else (json.loads(OLD.read_bytes()) if OLD.is_file() else None)
    if old["L"] != 6 or old["T"] != 3 or old["beta"] != 2.299188 or old["se_working"] <= 0:
        raise ValueError("Unexpected independent ordinary purity")
    seeds = {item["seed"] for c in circles.values() for item in c["ladders"]}
    if len(seeds) != 32 or seeds.intersection(int(x["seed"]) for x in old["per_chain"]):
        raise ValueError("Overlapping ladder seeds")
    groups = {key: total(old, circles, key) for key in ("all", "a", "b", "hot", "cold")}
    drifts = {}
    for key in ("B_minus_A", "hot_minus_cold", "second_minus_first"):
        rs = [circles[t]["contrasts"][key]["log_f_over_eta"] for t in (3, 6)]
        if all(r is not None for r in rs):
            d = 2*rs[0]["difference"]-rs[1]["difference"]
            s = math.hypot(2*rs[0]["se"], rs[1]["se"])
            drifts[key] = dict(difference=d, se=s, z=d/s if s else None)
    matching = {}
    for t in ((3, 6) if three_archive is not None else ()):
        here = circles[t]["supplemental_magnetic_orbits"]["untwisted_probability_given_zero_magnetic"]
        reference = three_archive["circles"][str(t)]["readings"]["f"]
        d, se = here["mean"]-reference["mean"], math.hypot(here["se"], reference["se"])
        matching[t] = dict(six_conditional=here, three_unconditional=reference,
                           difference=d, se=se, z=d/se if se else None)
    report = dict(geometry=dict(L=6, t=[3, 6], beta=2.299188), circles=circles,
                  independent_ordinary=dict(log_p=old["log_ratio"], se=old["se_working"],
                                            path=ordinary_file.name, sha256=hashlib.sha256(old_bytes).hexdigest()),
                  purity_by_group_shared_ordinary=groups, new_ladders_paired_contrasts=drifts,
                  independent_zero_magnetic_check=matching,
                  physical_threshold_bracket=list(THRESHOLD), alternative_10_tail=fallback(old, circles),
                  sampler_sha256=hashlib.sha256(Path(__file__).with_name("mixed_paired_flux_temper.cpp").read_bytes()).hexdigest(),
                  shared_heatbath_sha256=hashlib.sha256((DATA.parent.parent/"slabs"/"heatbath.cpp").read_bytes()).hexdigest(),
                  production_binary_sha256=hashlib.sha256(Path(BIN).read_bytes()).hexdigest() if Path(BIN).exists() else None,
                  compiler_flags="-std=c++17 -O3 -march=native")
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for t, result in circles.items():
        print(f"T={t}", {key:result["groups"]["all"]["observables"][key] for key in ("f", "eta")},
              "trips", result["total_trips"])
    print("p_locked", groups["all"], "independent-source drifts", drifts)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--ordinary", type=Path, default=OLD)
    cli.add_argument("--output", type=Path, default=DATA/"analysis.json")
    cfg = cli.parse_args()
    analyze(cfg.ordinary, cfg.output)
