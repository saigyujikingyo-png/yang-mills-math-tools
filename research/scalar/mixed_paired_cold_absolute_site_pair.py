"""Same-sublattice two-site openings on the original short and long Wilson circles."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.stats import t

try:
    from .mixed_paired_cold_absolute_run import DIR
    from .mixed_paired_cold_absolute_site_check import read as read_single
except ImportError:
    from mixed_paired_cold_absolute_run import DIR
    from mixed_paired_cold_absolute_site_check import read as read_single


def path(period, chain):
    return DIR / f"site_pair_{period}_{chain}.csv"


def run(binary, workers):
    DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(n, c) for c in range(8) for n in (6, 12)]
    def execute(job):
        period, chain = job
        destination = path(period, chain)
        if destination.exists():
            raise FileExistsError(destination)
        raw = subprocess.check_output([binary, str(period), str(chain)])
        if len(raw.splitlines()) != 81:
            raise ValueError("incomplete chain")
        destination.write_bytes(raw)
    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(execute, jobs))
    print(f"Completed 16 replays in {time.monotonic()-start:.1f} seconds", flush=True)


def read(period, chain, audit):
    raw = np.loadtxt(path(period, chain), delimiter=",", skiprows=1)
    assert raw.shape == (80, 10) and np.all(raw[:,0] == period)
    assert np.all(raw[:,1] == chain) and np.all(raw[:,2] == chain % 2)
    assert np.array_equal(raw[:,3], np.arange(80))
    original = read_single(period, chain)
    col = 0 if period == 6 else 2
    expected = original[:,col:col+2]
    difference = abs(raw[:,4:6] - expected)
    audit[f"{period}_{chain}"] = {"count":int(difference.size),
                                  "different_last_digits":int(np.count_nonzero(difference)),
                                  "max_relative":float(np.max(difference/expected)),
                                  "max_absolute":float(np.max(difference))}
    assert np.max(difference/expected) < 1e-14
    return raw[:,4:]


def two_independent(means):
    count = len(means)
    return (means.sum()**2-means@means)/(count*(count-1))


def metrics(short, long):
    short = short.mean(axis=1)
    long = long.mean(axis=(0,1))
    result = {}
    for i, name in enumerate(("single", "near", "far")):
        j = 2*i
        ds = two_independent(short[:,j])
        ds2 = two_independent(short[:,j+1])
        dl, dl2 = long[j:j+2]
        result[name + "_ds"] = ds
        result[name + "_dl"] = dl
        result[name + "_logshort"] = np.log(ds)
        result[name + "_loglong"] = np.log(dl)
        result[name + "_term"] = np.log(ds/dl)
        result[name + "_ess_short"] = ds**2/ds2
        result[name + "_ess_long"] = dl**2/dl2
        if i:
            for metric in ("term", "logshort", "loglong"):
                result[name + "_connected_" + metric] = (
                    result[name + "_" + metric] - 2 * result["single_" + metric])
            result[name + "_conditional_next"] = result[name + "_term"] - result["single_term"]
    for metric in ("connected_term", "connected_logshort", "connected_loglong"):
        result["near_minus_far_" + metric] = result["near_" + metric] - result["far_" + metric]
    return result


def summarize(short, long):
    full = metrics(short, long)
    n = len(short)
    loo_s = [metrics(np.delete(short, i, axis=0), long) for i in range(n)]
    loo_l = [metrics(short, np.delete(long, i, axis=0)) for i in range(n)]
    result = {}
    for name, value in full.items():
        se = np.sqrt(n-1)*np.hypot(np.std([q[name] for q in loo_s]),
                                   np.std([q[name] for q in loo_l]))
        h = t.ppf(.975,n-1)*se
        result[name] = dict(estimate=value,se=se,low=value-h,high=value+h)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run")
    parser.add_argument("--workers", type=int, default=7, choices=range(1,9))
    args = parser.parse_args()
    if args.run:
        run(args.run, args.workers)
    audit = {}
    short, long = [np.stack([read(n,i,audit) for i in range(8)]) for n in (6,12)]
    (DIR/"site_pair_audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    groups = {"all":(short,long), "cold":(short[::2],long[::2]),
              "hot":(short[1::2],long[1::2]), "first":(short[:,:40],long[:,:40]),
              "last":(short[:,40:],long[:,40:])}
    result = {g:summarize(*v) for g,v in groups.items()}
    (DIR/"site_pair.json").write_text(json.dumps(result,indent=2)+"\n")
    source = Path(__file__).parent
    files = [path(n,i) for n in (6,12) for i in range(8)]
    files += [DIR/f"site_{n}_{i}.csv" for n in (6,12) for i in range(8)]
    files += [source/"mixed_paired_cold_absolute_site.cpp",
              source/"mixed_paired_cold_absolute_site_check.py",
              source/"mixed_paired_cold_absolute_site_pair.cpp",
              Path(__file__),source.parent/"slabs/heatbath.cpp"]
    files += [p for p in (DIR/"site_check_design.md", DIR/"site_pair_design.md",
                          DIR/"site_matched.json",DIR/"site_pair.json",
                          DIR/"site_pair_audit.json") if p.exists()]
    manifest = {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (DIR/"site_pair_sha256.json").write_text(json.dumps(manifest,indent=2)+"\n")
    for key, item in result["all"].items():
        print(f"{key:32} {item['estimate']:.10g} +/- {item['se']:.5g}")
    print("Maximum relative difference across 2,560 single-site moments:",
          max(v["max_relative"] for v in audit.values()))


if __name__ == "__main__":
    main()
