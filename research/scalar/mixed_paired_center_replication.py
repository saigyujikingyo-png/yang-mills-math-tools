"""Analyse independent single Wilson circles with three tempered centre twists.

The primary family uses 14 one-sided limits for two boxes. A separate family
uses eight and discards all short-circle character limits. Use --self-test
for a deterministic check that does not read any production ladder.
"""
import argparse
import gzip
import hashlib
import io
import json
import math
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scalar.mixed_paired_center_temper_run import DIR, settings
from scalar.mixed_paired_character_cost import vacuum_floor


HERE = Path(__file__).resolve().parent
ORDINARY = HERE / "mixed_paired_matched_data"
SEWN = HERE / "mixed_paired_center_sewn_data"
COLUMNS = "sweep zx zy zz rbx rby rbz rbxy rbxz rbyz rbxyz walker0 walker1".split()
PARAMS = "L T beta K warm measured stride seed hot block".split()
OBS = ("f", "C1", "C2", "C3")
ALL_OBS = OBS + tuple("real_" + name for name in OBS)
JOINT = ("log_pQ", "C1_short", "C2_short", "C3_short", "C1_long", "C2_long", "C3_long")
BLOCK_SWEEPS = (512, 1024, 2048, 4096)
MULTIPLICITIES = (3, 3, 1)


def moments(axes):
    x, y, z = axes.T
    return np.column_stack((x, y, z, x*y, x*z, y*z, x*y*z))


def orbit(seven):
    untwisted = np.prod(1 + seven[:, :3], axis=1) / 8
    return np.column_stack((untwisted, seven[:, :3].mean(axis=1),
                            seven[:, 3:6].mean(axis=1), seven[:, 6]))


def observed_trips(walkers, windows):
    phase = np.zeros(windows, dtype=int)
    count = np.zeros(windows, dtype=int)
    for low, high in walkers:
        count[low] += int(phase[low] == 2)
        phase[low] = 1
        if phase[high] == 1:
            phase[high] = 2
    return count


def read_ladder(path, expected):
    packed = path.read_bytes()
    raw = gzip.decompress(packed)
    comments = [line[1:].decode().split() for line in raw.splitlines() if line.startswith(b"#")]
    named = {line[0]: line[1:] for line in comments if line and line[0] != "signflips"}
    if named.get("columns") != COLUMNS or "L" not in named:
        raise ValueError(f"{path}: missing metadata or wrong 13-column header")
    fields = ["L", *named["L"]]
    meta = dict(zip(fields[::2], fields[1::2]))
    if any(k not in meta or float(meta[k]) != v for k, v in zip(PARAMS, expected)):
        raise ValueError(f"{path}: wrong ensemble, seed, production length or block")
    windows, count, stride = expected[3], expected[5], expected[6]
    if expected[-1] != 1:
        raise ValueError("The registered estimator requires individual saved configurations")
    rows = np.loadtxt(io.BytesIO(raw), ndmin=2)
    if (rows.shape != (count//stride, 13) or not np.isfinite(rows).all()
            or not np.array_equal(rows[:, 0], np.arange(stride, count+1, stride))):
        raise ValueError(f"{path}: incomplete or nonfinite production history")
    signs, rb = rows[:, 1:4], rows[:, 4:11]
    if (not np.isin(signs, (-1, 1)).all() or np.abs(rb).max() > 1+1e-14
            or not np.allclose(moments(rb[:, :3]), rb, atol=9e-15, rtol=0)):
        raise ValueError(f"{path}: incorrect signs or products of conditional means")
    estimators = np.column_stack((orbit(rb), orbit(moments(signs))))
    for v in (estimators[:, :4], estimators[:, 4:]):
        if not np.allclose(8*v[:, 0], 1+v[:, 1:] @ MULTIPLICITIES, atol=3e-14, rtol=0):
            raise ValueError(f"{path}: character transform mismatch")
    walkers = rows[:, 11:].astype(int)
    if (not np.array_equal(walkers, rows[:, 11:]) or walkers.min() < 0
            or walkers.max() >= windows or np.any(walkers[:, 0] == walkers[:, 1])):
        raise ValueError(f"{path}: illegal endpoint walkers")
    swaps = np.array([[int(v) for v in token.split("/")] for token in named["swaps"]])
    trips = np.array(named["roundtrips"], dtype=int)
    flips = np.array([line[1:] for line in comments if line and line[0] == "signflips"], dtype=int)
    if (swaps.shape != (windows-1, 2) or np.any(swaps[:, 0] < 0)
            or np.any(swaps[:, 0] > swaps[:, 1]) or np.any(swaps[:, 1] != count//2)
            or trips.shape != (windows,) or flips.shape != (windows, 4)
            or not np.array_equal(flips[:, 0], np.arange(windows))
            or np.any(flips[:, 1:] < 0) or np.any(flips[:, 1:] > count)):
        raise ValueError(f"{path}: incomplete swap, sign or trip footer")
    saved_trips = observed_trips(walkers, windows)
    if np.any(saved_trips > trips):
        raise ValueError(f"{path}: saved round-trip count exceeds the per-sweep count")
    codes = ((signs < 0) @ np.array((1, 2, 4))).astype(int)
    report = dict(sha256=hashlib.sha256(packed).hexdigest(), seed=int(meta["seed"]),
                  hot=int(meta["hot"]), warm=int(meta["warm"]), measured=count, stride=stride,
                  swaps=swaps.tolist(), full_roundtrips_by_walker=trips.tolist(),
                  saved_roundtrips_by_walker=saved_trips.tolist(),
                  sign_redraw_changes_before_exchange_by_window_and_axis=flips[:, 1:].tolist(),
                  label_counts_0_to_7=np.bincount(codes, minlength=8).tolist(),
                  label_changes_in_saved_endpoints=int(np.count_nonzero(np.diff(codes))),
                  saved_axis_changes=np.count_nonzero(np.diff(signs, axis=0), axis=0).tolist(),
                  rb_seven_axis_means=rb.mean(axis=0).tolist(),
                  real_seven_axis_means=moments(signs).mean(axis=0).tolist())
    return estimators, report


def covariance_of_mean(independent):
    return np.atleast_2d(np.cov(independent, rowvar=False, ddof=1)) / len(independent)


def covariances(rows, stride):
    """Covariances of synchronous components. Blocks remain inside each ladder."""
    chains, size, dimension = rows.shape
    result = {"whole_ladder": covariance_of_mean(rows.mean(axis=1))}
    for width in BLOCK_SWEEPS:
        if width % stride:
            continue
        block = width//stride
        count = size//block
        if count < 3:
            continue
        cut = rows[:, :count*block].reshape(chains*count, block, dimension)
        result[str(width)] = covariance_of_mean(cut.mean(axis=1))
    return result


def working_errors(methods):
    return np.sqrt(np.maximum(0, np.max([np.diag(matrix) for matrix in methods.values()], axis=0)))


def record(diff, se):
    return dict(difference=float(diff), se=float(se), z=float(diff/se) if se > 0 else None)


def independent_contrast(values, mask):
    a, b = values[mask], values[~mask]
    return record(a.mean()-b.mean(), math.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b)))


def array_report(rows, ladders, stride):
    chain = rows.mean(axis=1)
    mean = chain.mean(axis=0)
    covs = covariances(rows, stride)
    se = working_errors(covs)
    half = rows.shape[1]//2
    first = rows[:, :half].mean(axis=1)
    last = rows[:, half:].mean(axis=1)
    hot = np.array([item["hot"] for item in ladders], dtype=bool)
    batch_b = np.arange(len(chain)) >= len(chain)//2
    readings, contrasts = {}, {}
    for i, key in enumerate(ALL_OBS):
        readings[key] = dict(mean=float(mean[i]), se=float(se[i]))
        d = last[:, i]-first[:, i]
        contrasts[key] = dict(
            hot_minus_cold=independent_contrast(chain[:, i], hot),
            batch_b_minus_a=independent_contrast(chain[:, i], batch_b),
            second_minus_first=record(d.mean(), d.std(ddof=1)/math.sqrt(len(d))))
    pair = np.column_stack((np.eye(4), -np.eye(4)))
    rb_real = working_errors({k: pair @ m @ pair.T for k, m in covs.items()})
    comparison = {}
    for i, name in enumerate(OBS):
        comparison[name] = dict(**record(mean[i]-mean[i+4], rb_real[i]),
                                rb_se=float(se[i]), real_label_se=float(se[i+4]))
    for i, info in enumerate(ladders):
        info.update(means=chain[i].tolist(), first_half=first[i].tolist(), second_half=last[i].tolist())
    orientations = {}
    for kind in ("rb", "real"):
        axes = np.array([x[f"{kind}_seven_axis_means"] for x in ladders])
        comparisons = {}
        for j, axis in enumerate(("x", "y", "z", "xy", "xz", "yz")):
            first_axis = 0 if j < 3 else 3
            difference = axes[:, j]-axes[:, first_axis:first_axis+3].mean(axis=1)
            comparisons[axis] = record(difference.mean(), difference.std(ddof=1)/math.sqrt(len(axes)))
        orientations[kind] = comparisons
    total_counts = np.sum([x["label_counts_0_to_7"] for x in ladders], axis=0)
    trips = np.array([x["full_roundtrips_by_walker"] for x in ladders])
    saved = np.array([x["saved_roundtrips_by_walker"] for x in ladders])
    swaps = np.sum([x["swaps"] for x in ladders], axis=0)
    return dict(readings=readings, input_contrasts=contrasts, rb_minus_real_paired=comparison,
                axis_minus_orbit_paired=orientations,
                input_order=list(ALL_OBS), covariance_of_mean={k: m.tolist() for k, m in covs.items()},
                label_counts_0_to_7=total_counts.tolist(), ladders=ladders,
                complete_trips_total=int(trips.sum()), saved_trips_total=int(saved.sum()),
                full_trips_range_per_walker=[int(trips.min()), int(trips.max())],
                full_trips_range_per_ladder=[int(trips.sum(axis=1).min()), int(trips.sum(axis=1).max())],
                ladders_missing_some_twist=sum(min(x["label_counts_0_to_7"]) == 0 for x in ladders),
                acceptance_per_adjacent_window=(swaps[:, 0]/swaps[:, 1]).tolist())


def source_projection(rows, stride, short):
    """Components contributed by one independent circle to the seven endpoints."""
    data = rows[:, :, :4]
    chains = data.mean(axis=1)
    total = chains.mean(axis=0)
    power, start = (2, 1) if short else (-1, 4)
    if total[0] <= 0:
        raise ValueError("No positive untwisted estimate for the logarithm")
    jac = np.zeros((7, 4))
    jac[0, 0] = power / total[0]
    jac[start:start+3, 1:] = np.eye(3)
    methods = {k: jac @ m @ jac.T for k, m in covariances(data, stride).items()}
    def transform(v):
        out = np.zeros((*v.shape[:-1], 7))
        if np.any(v[..., 0] <= 0):
            raise ValueError("A whole-ladder deletion has no positive untwisted estimate")
        out[..., 0] = power*np.log(v[..., 0])
        out[..., start:start+3] = v[..., 1:]
        return out
    removed = (chains.sum(axis=0)-chains)/(len(chains)-1)
    leave = transform(removed)
    methods["delete_ladder_jackknife"] = (len(chains)-1)**2 * covariance_of_mean(leave)
    return transform(total), methods


def combine_sources(ordinary, short, long_, stride):
    theta = np.zeros(7)
    theta[0] = math.log(8) + ordinary["log_ratio"]
    cov_plain = np.zeros((7, 7))
    cov_plain[0, 0] = ordinary["se_working"]**2
    methods = {"ordinary": {"archived_working_se": cov_plain}}
    for key, rows in (("short", short), ("long", long_)):
        shift, methods[key] = source_projection(rows, stride, key == "short")
        theta += shift
    errors = {key: working_errors(value) for key, value in methods.items()}
    # Each independent source can have its own worst blocking scale.
    se = np.sqrt(sum(e**2 for e in errors.values()))
    detail = dict(order=list(JOINT), se_by_independent_source={k: v.tolist() for k, v in errors.items()},
                  covariance_by_source_and_method={k: {a: b.tolist() for a, b in group.items()}
                                                   for k, group in methods.items()})
    return theta, se, detail


def spectrum(theta, se, tail, df, period, inverse_atc, use_short, multiples=(2, 3, 4, 8)):
    tcrit = float(student.isf(tail, df))
    p = math.exp(theta[0]-tcrit*se[0])
    long_raw = theta[4:]+tcrit*se[4:]
    short_raw = theta[1:4]+tcrit*se[1:4] if use_short else None
    out = dict(per_input_tail=tail, t_critical=tcrit, df=df, use_short_characters=use_short,
               purity_lower=p, short_upper_raw=short_raw.tolist() if use_short else None,
               long_upper_raw=long_raw.tolist())
    if p > 1 or np.any(long_raw < 0) or (use_short and np.any(short_raw < 0)):
        return dict(out, physical_interval_empty=True)
    v = vacuum_floor(p) if p > 0 else 0.
    if v <= 0:
        return dict(out, physical_interval_empty=False, informative_purity_lower=False)
    v2 = v*v/p if p > .5 else v
    neutral_l1 = (1-v)/v
    neutral_ratio = min(1., neutral_l1)
    long_l2sq = np.minimum(1., long_raw)/v2
    short_l1 = np.minimum(1., short_raw)/v if use_short else None
    ratio = np.minimum(1., np.sqrt(long_l2sq))
    if use_short:
        ratio = np.minimum(ratio, short_l1)
    maximum = max(neutral_ratio, *ratio)
    def energy(r):
        return max(0., -inverse_atc*math.log(r)/period) if r > 0 else None
    thermal = {}
    for q in multiples:
        if q < 2:
            raise ValueError("The excitation-weight extrapolation begins at s=2n")
        charged = long_l2sq*ratio**(q-2)
        if use_short:
            charged = np.minimum(charged, short_l1*ratio**(q-1))
        trace = neutral_l1*neutral_ratio**(q-1) + np.dot(MULTIPLICITIES, charged)
        thermal[str(q)] = dict(excited_over_vacuum_upper=float(trace),
                               all_vacuum_fraction_lower=float(1/(1+trace)))
    return dict(out, physical_interval_empty=False, neutral_short_vacuum_lower=v,
                neutral_long_vacuum_lower=v2, neutral_n_step_ratio_upper=neutral_ratio,
                neutral_energy_over_Tc_lower=energy(neutral_ratio),
                charge_n_step_ratio_upper=ratio.tolist(), all_n_step_ratio_upper=float(maximum),
                all_energy_over_Tc_lower=energy(maximum), thermal_at_s_over_n=thermal,
                neutral_short_excited_L1_upper=neutral_l1,
                charged_long_squared_L2_upper=long_l2sq.tolist(),
                charged_short_L1_upper=short_l1.tolist() if use_short else None)


def ordinary_diagnostics(ordinary):
    tests = (("hot_minus_cold", "hot_minus_cold", "hot_minus_cold_se"),
             ("batch_b_minus_a", "independent_batch_difference", "independent_batch_difference_se"),
             ("second_minus_first", "paired_half_difference", "paired_half_se"))
    return {name: record(ordinary[point], ordinary[error]) for name, point, error in tests}


def worst_contrasts(inputs):
    by_test = {}
    for variable, diagnostic in inputs.items():
        for test, info in diagnostic.items():
            if info["z"] is None:
                continue
            if test not in by_test or abs(info["z"]) > abs(by_test[test]["z"]):
                by_test[test] = dict(input=variable, **info)
    return by_test


def comparison_with_sewn(old, circles, theta, se):
    targets = [("log_pQ", theta[0], se[0], old["log_ratio"], old["se_working"])]
    for name, circle in circles.items():
        raw = old[f"{name}_no_twist"]
        obs = circle["readings"]["f"]
        targets.append((f"{name}_f", obs["mean"], obs["se"], raw["mean"], raw["se"]))
        for h, previous in enumerate(old["flux_relative"][name], 1):
            obs = circle["readings"][f"C{h}"]
            targets.append((f"{name}_C{h}", obs["mean"], obs["se"], previous["mean"], previous["se"]))
    return {label: dict(new_mean=new, new_se=ns, independent_sewn_mean=earlier,
                        independent_sewn_se=os, **record(new-earlier, math.hypot(ns, os)))
            for label, new, ns, earlier, os in targets}


def analyze_box(space, root, ordinary_root, sewn_root, multiples):
    times = (space, 2*space)
    matrices, circles = {}, {}
    for name, time in zip(("short", "long"), times):
        directory = root / f"l{space}" / f"n{time}"
        items = [read_ladder(directory/f"ladder{i:02d}.txt.gz", settings(space, time, i))
                 for i in range(16)]
        matrices[name] = np.stack([rows for rows, _ in items])
        circles[name] = array_report(matrices[name], [info for _, info in items], 4)
    ordinary_file = ordinary_root/f"l{space}.json"
    archived = ordinary_file.read_bytes()
    old = json.loads(archived)
    if (old["L"] != space or old["T"] != space or old["single_copy_period"] != space
            or old["sewn_period"] != 2*space or old["projected"] or old["df"] != 15
            or old["beta"] != settings(space, space, 0)[2] or old["se_working"] <= 0):
        raise ValueError("The supplied ordinary purity has incorrect geometry, uncertainty or projection")
    theta, se, detail = combine_sources(old, matrices["short"], matrices["long"], 4)
    inv = {3: 4, 6: 8}[space]
    family = {"primary_14": spectrum(theta, se, .05/14, 15, space, inv, True, multiples),
              "long_only_8": spectrum(theta, se, .05/8, 15, space, inv, False, multiples)}
    all_contrasts = {"ordinary_log_p": ordinary_diagnostics(old)}
    for name, circle in circles.items():
        for observable in OBS:
            all_contrasts[f"{name}_{observable}"] = circle["input_contrasts"][observable]
    report = dict(L=space, short_period=space, long_period=2*space, inverse_a_Tc=inv,
                  beta=old["beta"], ordinary_log_p=old["log_ratio"],
                  ordinary_log_p_se=old["se_working"], ordinary_df=old["df"],
                  ordinary_sha256=hashlib.sha256(archived).hexdigest(),
                  ordinary_diagnostics=all_contrasts["ordinary_log_p"], circles=circles,
                  worst_actual_input_z_by_test=worst_contrasts(all_contrasts), log_neutral_purity=theta[0],
                  neutral_purity_raw=math.exp(theta[0]), log_neutral_purity_se=se[0],
                  endpoints_raw=theta.tolist(), endpoints_working_se=se.tolist(),
                  joint_source_uncertainties=detail, families=family)
    if sewn_root is not None:
        previous = (sewn_root/f"l{space}.json").read_bytes()
        report["independent_sewn_sha256"] = hashlib.sha256(previous).hexdigest()
        report["new_minus_independent_sewn"] = comparison_with_sewn(json.loads(previous), circles, theta, se)
    return report


def report_all(root, ordinary_root, sewn_root, multiples):
    boxes = {str(l): analyze_box(l, root, ordinary_root, sewn_root, multiples) for l in (3, 6)}
    seeds = [chain["seed"] for box in boxes.values() for c in box["circles"].values()
             for chain in c["ladders"]]
    if len(seeds) != 64 or len(set(seeds)) != len(seeds):
        raise ValueError("Independent production seeds are duplicated or missing")
    worst = {}
    for l, box in boxes.items():
        for test, reading in box["worst_actual_input_z_by_test"].items():
            if test not in worst or abs(reading["z"]) > abs(worst[test]["z"]):
                worst[test] = dict(L=int(l), **reading)
    return dict(geometries=boxes, total_independent_new_ladders=len(seeds),
                worst_actual_input_across_boxes=worst,
                statistics=dict(
                    design="Two separate working 95% families, never selected or pooled across families.",
                    primary="pQ lower, three short and three long orbit character uppers per box; .05/14 each.",
                    long_only="pQ lower and three long orbit character uppers per box; .05/8 each. Short f still enters pQ.",
                    purity="log pQ = log 8 + old log p + 2 log f(short) - log f(long).",
                    errors="Within each circle retain joint covariance, whole-ladder, delta blocks and nonlinear ladder jackknife. Add independent source variances; df=15 working Student limits.",
                    blocks_in_original_sweeps=list(BLOCK_SWEEPS),
                    z_diagnostics="Unadjusted discrepancies across independent ladders, paired for temporal halves and RB minus actual signs.",
                    field_diagnostics="Twist code has a 1 at each negative sign, x is the low bit. Trips count 0 to 1 to 0 in production (all sweeps); saved trips use only recorded endpoints.",
                    thermal="At s/n=q>=2 upper bounds for sum of all excited/vacuum weights sum the neutral term and the three charged terms with multiplicities 3,3,1.",
                    scope="The Student bands quantify sampling uncertainty under stationary independent ladders. The two finite-volume boxes have the same external thermal scale."))


def self_test():
    # Direct sum over eight independent twist labels at two arbitrary fixed fields.
    states = np.array([[1-2*((i >> d) & 1) for d in range(3)] for i in range(8)])
    for field in (np.array((.12, -.63, .4)), np.array((-.7, .89, .012))):
        prob = np.prod((1+states*field)/2, axis=1)
        conditional = orbit(moments(field[None, :]))[0]
        assert np.allclose(prob @ orbit(moments(states)), conditional, atol=3e-15)
    rng = np.random.default_rng(11285119)
    def fake_ladders(offset):
        result = []
        for i in range(16):
            axis = np.tanh(offset + rng.standard_normal((3072, 3)))
            sign = np.where(rng.random(axis.shape) < (1+axis)/2, 1, -1)
            result.append(np.column_stack((orbit(moments(axis)), orbit(moments(sign)))))
        return np.stack(result)
    s, l = fake_ladders(.32), fake_ladders(.14)
    old = {"log_ratio": math.log(.71), "se_working": .013}
    theta, se, detail = combine_sources(old, s, l, 4)
    f1, f2 = s[:, :, 0].mean(), l[:, :, 0].mean()
    assert np.isclose(math.exp(theta[0]), 8*.71*f1*f1/f2)
    jac = np.asarray(detail["covariance_by_source_and_method"]["short"]["whole_ladder"])
    # 8 f=1+3 C1+3 C2+C3, hence delta(2 log f) has the following exact joint null vector.
    null = np.array([1., -3/(4*f1), -3/(4*f1), -1/(4*f1), 0., 0., 0.])
    assert np.linalg.norm(jac @ null) < 2e-16
    assert se[0] >= old["se_working"] and len(detail["covariance_by_source_and_method"]["long"]) >= 4
    # Strictly positive finite transfer on two neutral internal states x the eight centre labels.
    # Neutral eigenvalues 1, r; charged eigenvalues d_h and r*d_h with d_h=a^h.
    r, a, n = .23, .61, 3
    t = np.array([a**h for h in range(1, 4)])
    exact_theta = np.log((1+r**(2*n))/(1+r**n)**2)
    p_all = (1+r**(2*n))*(1+a**(2*n))**3/((1+r**n)*(1+a**n)**3)**2
    def f0(time):
        return (1+a**time)**3/8
    assert np.isclose(8*p_all*f0(n)**2/f0(2*n), np.exp(exact_theta))
    endpoints = np.r_[exact_theta, t**n, t**(2*n)]
    for primary in (True, False):
        ans = spectrum(endpoints, np.zeros(7), .05/14, 15, n, 4, primary)
        assert ans["all_n_step_ratio_upper"] >= max(a, r)**n-2e-14
        for mult, tail in ans["thermal_at_s_over_n"].items():
            power = n*int(mult)
            trace = (1+r**power)*(1+a**power)**3-1
            assert trace <= tail["excited_over_vacuum_upper"]+5e-15
        changed = endpoints.copy()
        changed[1:4] = -12
        other = spectrum(changed, np.zeros(7), .05/14, 15, n, 4, primary)
        if primary:
            assert other["physical_interval_empty"]
        else:
            assert ans == other
    # Full production-shaped gzip fixture. The sampled walker path is the subsequence
    # of a known complete path. Neither this fixture nor any numbers above read actual runs.
    expected = settings(3, 3, 0)
    k, count, stride = expected[3], expected[5], expected[6]
    header = "# "+" ".join(f"{key} {v}" for key, v in zip(PARAMS, expected))+"\n"
    header += "# columns "+" ".join(COLUMNS)+"\n"
    axes = np.tanh(rng.standard_normal((count//stride, 3)))
    sign = np.where(rng.random(axes.shape) < (1+axes)/2, 1, -1)
    w = np.arange(count) % k
    path = np.column_stack((w, (w+4) % k))
    rows = np.column_stack((np.arange(stride, count+1, stride), sign, moments(axes), path[stride-1::stride]))
    body = io.StringIO()
    np.savetxt(body, rows, fmt="%.15g")
    footer = "# swaps"+"".join(f" {count//5}/{count//2}" for _ in range(k-1))+"\n"
    footer += "# roundtrips "+" ".join(map(str, observed_trips(path, k)))+"\n"
    footer += "".join(f"# signflips {i} 12 16 18\n" for i in range(k))
    with TemporaryDirectory() as tmp:
        file = Path(tmp)/"ladder00.txt.gz"
        file.write_bytes(gzip.compress((header+body.getvalue()+footer).encode(), mtime=0))
        estim, ladder = read_ladder(file, expected)
    assert np.allclose(estim[:, :4], orbit(moments(axes)))
    assert sum(ladder["label_counts_0_to_7"]) == count//stride
    assert sum(ladder["full_roundtrips_by_walker"]) > sum(ladder["saved_roundtrips_by_walker"])
    # The full report's paired differences and unbiased transform identities.
    ladders = [dict(ladder, hot=i%2) for i in range(len(s))]
    diagnostics = array_report(s, ladders, 4)
    assert set(diagnostics["rb_minus_real_paired"]) == set(OBS)
    assert set(worst_contrasts(diagnostics["input_contrasts"])) == {
        "hot_minus_cold", "batch_b_minus_a", "second_minus_first"}
    print("PASS: exact centre transform, purity reconstruction, source covariance, both thermal spectra, 6144-row gzip reader, walker and drift diagnostics")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--self-test", action="store_true")
    cli.add_argument("--root", type=Path, default=DIR, help="parent of the four lL/nT directories")
    cli.add_argument("--ordinary-root", type=Path, default=ORDINARY, help="independent ordinary l3.json and l6.json")
    cli.add_argument("--sewn-root", type=Path, default=SEWN, help="earlier independent centre-sewn comparison")
    cli.add_argument("--no-sewn-comparison", action="store_true")
    cli.add_argument("--output", type=Path, help="write joint JSON here (default: ROOT/replication.json)")
    cli.add_argument("--multiples", nargs="+", type=int, default=[2, 3, 4, 8], help="integer s/n >= 2")
    args = cli.parse_args()
    if args.self_test:
        self_test()
    else:
        result = report_all(args.root, args.ordinary_root,
                            None if args.no_sewn_comparison else args.sewn_root, args.multiples)
        output = args.output or args.root/"replication.json"
        target = output.with_suffix(output.suffix+".partial")
        target.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        target.replace(output)
        for space, box in result["geometries"].items():
            print(f"L={space}  pQ={box['neutral_purity_raw']:.8f}  SE(log pQ)={box['log_neutral_purity_se']:.8f}")
            for name, band in box["families"].items():
                print(f"  {name}: pQ lower {band['purity_lower']:.8f}  gap/Tc lower {band.get('all_energy_over_Tc_lower')}")
        print("Wrote", output)
