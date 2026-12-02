"""Conditional Wilson forks. All uncertainty estimates delete whole independent outer chains."""

import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
DATA = HERE / "radial_shell_pointset_probe_data"
RADII = (2, 3, 4)
DEPTHS = (1, 4, 12)
OBSERVABLES = ("F1", "raw")
NCHAINS, NROOTS, NFORKS = 12, 96, 8
FIELDS = ("mean", "variance", "covariance", "fraction")


def read():
    all_ends, all_roots, all_warm = [], [], []
    for chain in range(NCHAINS):
        table = np.loadtxt(DATA / f"chain{chain:02}.csv.gz", delimiter=",", skiprows=1)
        table = table.reshape(NROOTS, len(RADII), NFORKS, len(DEPTHS), 10)
        assert np.all(table[..., 0] == chain)
        for column, expected in ((1, np.arange(NROOTS)[:, None, None, None]),
                                 (2, np.array(RADII)[None, :, None, None]),
                                 (3, np.arange(NFORKS)[None, None, :, None]),
                                 (4, np.array(DEPTHS)[None, None, None, :])):
            assert np.all(table[..., column] == expected)
        baseline = table[:, 0, 0, 0, 7:]
        assert np.all(baseline[:, None, None, None, :] == table[..., 7:])
        # Axes: chain, outer root, radius, depth, branch, observable.
        ends = table[..., 5:7].swapaxes(2, 3)
        assert np.all((ends >= 0) & (ends <= 2)) and np.isfinite(table).all()
        all_ends.append(ends)
        all_roots.append(baseline)
        warm = np.loadtxt(DATA / f"warm{chain:02}.csv", delimiter=",", skiprows=1)
        assert np.array_equal(warm[:, 0], np.arange(128, (512 if chain%4<2 else 768)+1, 128))
        all_warm.append(warm[:, 1].tolist())
    return np.stack(all_ends), np.stack(all_roots), all_warm


def moments(data):
    """First and second marginal moments and distinct-fork product by root."""
    mean = data.mean(axis=-2)
    msq = np.square(data).mean(axis=-2)
    paired = (NFORKS*mean**2-msq)/(NFORKS-1)
    explicit = sum(data[..., i, :]*data[..., j, :] for i, j in combinations(range(NFORKS), 2))/28
    error = float(np.max(abs(paired-explicit)))
    assert error < 2e-14
    return np.stack((mean, msq, paired), axis=-1), error


def estimates(block):
    """block contains chain summaries. Cross-chain pairs remove the squared mean."""
    n = len(block)
    m = block[..., 0]
    mean = m.mean(axis=0)
    mean_squared = (m.sum(axis=0)**2 - (m*m).sum(axis=0))/(n*(n-1))
    variance = block[..., 1].mean(axis=0) - mean_squared
    cov = block[..., 2].mean(axis=0) - mean_squared
    assert np.all(variance > 0)
    return np.stack((mean, variance, cov, cov/variance), axis=-1)


def jackknife(estimator, *blocks):
    total = estimator(*blocks)
    n = len(blocks[0])
    replicates = np.stack([estimator(*(np.delete(b, i, axis=0) for b in blocks)) for i in range(n)])
    se = np.sqrt((n-1)/n*np.sum((replicates-replicates.mean(axis=0))**2, axis=0))
    return total, se


def format_results(point, se):
    out = {}
    critical = t.ppf(1-.05/6, NCHAINS-1)
    for i, radius in enumerate(RADII):
        out[str(radius)] = {}
        for j, depth in enumerate(DEPTHS):
            record = {}
            for o, obs in enumerate(OBSERVABLES):
                values = {}
                for v, name in enumerate(FIELDS):
                    estimate, error = point[i,j,o,v], se[i,j,o,v]
                    vals = {"value": float(estimate), "se": float(error)}
                    if name in ("fraction", "covariance") and depth==12 and obs=="F1":
                        vals["simultaneous_working_upper"] = float(estimate+critical*error)
                    values[name] = vals
                record[obs] = values
            out[str(radius)][str(depth)] = record
    return out


def compare_pools(block, subset_a, subset_b, estimator=estimates):
    a, ase = jackknife(estimator, block[subset_a])
    b, bse = jackknife(estimator, block[subset_b])
    return a-b, np.hypot(ase, bse)


def summarize_diagnostics(blocks, baseline):
    first = blocks[:, :NROOTS//2].mean(axis=1)
    last = blocks[:, NROOTS//2:].mean(axis=1)
    full = blocks.mean(axis=1)
    root_full = baseline.mean(axis=1)
    chains = np.arange(NCHAINS)
    groups = {"hot_minus_cold": (chains%2==1, chains%2==0),
              "long_minus_short": (chains%4>=2, chains%4<2),
              "batch_b_minus_a": (chains>=6, chains<6)}
    tests = {}

    def put(name, values, errors, root_values, root_errors):
        rows = []
        for r, radius in enumerate(RADII):
            center, se = float(values[r,-1,0,3]), float(errors[r,-1,0,3])
            rows.append({"r":radius, "F1_fraction_difference":center, "se":se, "z":center/se})
        roots = {}
        for i, obs in enumerate(("F1", "raw", "spatial_plaquette")):
            roots[obs] = {"difference":float(root_values[i]), "se":float(root_errors[i]),
                          "z":float(root_values[i]/root_errors[i])}
        tests[name] = {"primary":rows, "outer_root":roots}

    mean = lambda x: x.mean(axis=0)
    for name,(a,b) in groups.items():
        delta, err = compare_pools(full, a, b)
        rd, re = compare_pools(root_full, a, b, mean)
        put(name, delta, err, rd, re)
    delta, err = jackknife(lambda a,b: estimates(a)-estimates(b), last, first)
    root_delta = baseline[:, NROOTS//2:].mean(axis=1)-baseline[:, :NROOTS//2].mean(axis=1)
    rd,re = jackknife(mean, root_delta)
    put("second_minus_first_half", delta, err, rd, re)
    shift = full[..., 0]-root_full[:, None, None, :2]
    values, se = jackknife(mean, shift)
    z = values/se
    pos = np.unravel_index(np.argmax(abs(z)), z.shape)
    tests["branch_minus_root_all_18"] = {
        "max_absolute_z":float(abs(z[pos])), "radius":RADII[pos[0]], "depth":DEPTHS[pos[1]],
        "observable":OBSERVABLES[pos[2]], "difference":float(values[pos]), "se":float(se[pos]),
        "F1_deep_differences": values[:,-1,0].tolist(), "F1_deep_se":se[:,-1,0].tolist()}
    return tests


def replay_seeds():
    mask = (1<<64)-1
    seeds = {5607302180411+1000000007*c for c in range(NCHAINS)}
    for number in range(NCHAINS*NROOTS*len(RADII)*NFORKS):
        z = (10**15+number+0x9e3779b97f4a7c15)&mask
        z = ((z^(z>>30))*0xbf58476d1ce4e5b9)&mask
        z = ((z^(z>>27))*0x94d049bb133111eb)&mask
        seeds.add(z^(z>>31))
    assert len(seeds)==NCHAINS*(1+NROOTS*len(RADII)*NFORKS)
    return len(seeds)


def run():
    end, root, warm = read()
    blocks, error = moments(end)
    summary = blocks.mean(axis=1)
    point, se = jackknife(estimates, summary)
    baseline, base_se = jackknife(lambda a:a.mean(axis=0), root.mean(axis=1))
    # Invariance under a common arbitrary constant, including the square-mean correction.
    shifted,_ = moments(end-np.array([.21,.33]))
    shifted_point = estimates(shifted.mean(axis=1))
    shift_error = float(np.max(abs(point[...,1:]-shifted_point[...,1:])))
    assert shift_error<5e-12
    differences, diff_se = jackknife(lambda a: np.diff(estimates(a)[:,:,0,3],axis=1),summary)
    return {"geometry":{"side":12,"beta":2.299188,"center":[.5]*4,"radii":RADII,"width":1},
            "chains":NCHAINS,"roots_per_chain":NROOTS,"forks":NFORKS,"depths":DEPTHS,
            "record_rows":int(np.prod(end.shape[:-1])),"distinct_seed_count":replay_seeds(),
            "single_t_df":NCHAINS-1,"six_endpoint_critical_t":float(t.ppf(1-.05/6,NCHAINS-1)),
            "explicit_28_fork_pair_max_error":error,"constant_shift_max_error":shift_error,
            "by_radius":format_results(point,se),"diagnostics":summarize_diagnostics(blocks,root),
            "F1_fraction_deeper_minus_shallower":{"values":differences.tolist(),"se":diff_se.tolist()},
            "outer_root":{"means":dict(zip(("F1","raw","spatial_plaquette"),baseline.tolist())),
                          "se":dict(zip(("F1","raw","spatial_plaquette"),base_se.tolist())),
                          "warm_spatial_by_chain_every_128":warm},
            "independent_chain_moments":{"axes":["chain","radius","depth","observable","first/second/distinct_pair"],
                                         "values":summary.tolist()},
            "sha256":{str(p.relative_to(HERE)):hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in sorted(list(DATA.glob("chain*.csv.gz"))+list(DATA.glob("warm*.csv"))+
                                      [DATA/"design.md",DATA/"check.txt",HERE/"radial_shell_pointset_probe.cpp",
                                       HERE/"radial_shell_pointset_probe_run.py",Path(__file__)])}}


if __name__=="__main__":
    result = run()
    (DATA/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for r in RADII:
        f=result["by_radius"][str(r)]["12"]["F1"]
        print(r,json.dumps({k:f[k] for k in ("covariance","fraction")}))
