"""Run and summarize the frozen odd-translation SU(2) endpoint measurement."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "mixed_odd_wilson_data"
WARM, COUNT, STRIDE, CHAINS = 768, 1024, 8, 6


def chain_arguments(l, c, i, repeat=False):
    seed = 6700910017+4200000000*repeat+10000000*l+100072*c+104729*i
    return l, c, WARM, COUNT, STRIDE, seed


def path(l, c, i, repeat=False):
    prefix = "replicate-" if repeat else ""
    return DATA / f"{prefix}L{l}-seam{c}-chain{i}.txt.gz"


def read(l, c, i, repeat=False):
    with gzip.open(path(l, c, i, repeat), "rt") as stream:
        tokens = stream.readline().split()[1:]
        metadata = dict(zip(tokens[::2], tokens[1::2]))
        for key, expected in zip(("L", "seam", "warm", "count", "stride", "seed"),
                                 chain_arguments(l, c, i, repeat)):
            assert int(metadata[key]) == expected
        rows = np.loadtxt(stream, ndmin=2)
    np.testing.assert_array_equal(rows[:, 0], np.arange(8*STRIDE, COUNT+1, 8*STRIDE))
    assert rows.shape[1] == 4 and np.all(np.isfinite(rows)) and np.min(rows[:, 3]) >= 0
    return rows[:, 1:]


def run(binary, workers, repeat):
    def sample(job):
        l, c, i = job
        target = path(*job, repeat)
        if target.exists():
            read(*job, repeat)
            return
        result = subprocess.run([binary, *map(str, chain_arguments(*job, repeat))],
                                capture_output=True, check=True)
        temp = target.with_suffix(".partial")
        temp.write_bytes(gzip.compress(result.stdout, mtime=0))
        temp.replace(target)
        read(l, c, i, repeat)
        print(target.name, flush=True)

    jobs = [(l, c, i) for i in range(24 if repeat else CHAINS)
            for l in (3, 6) for c in range(3)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(sample, jobs))


def seam_weights(logs):
    axis, diagonal = np.exp([logs[0], sum(logs)])
    w = np.array([3., 8*axis, 5*diagonal])
    return w/w.sum(), 3*(1-2*axis+diagonal)/w.sum()


def summarize(l):
    name = "calibrated-t3" if l == 3 else "refine-t6"
    paths = json.loads((ROOT/"mixed_wilson_measure_data"/(name+".json")).read_text())["paths"]
    logratios = np.array([p["log_ratio"] for p in paths])
    # Two two-sided partition intervals, three two-sided first moments and
    # three one-sided second-moment upper bounds, all covered by a union bound.
    alpha = .05/8
    widths = np.array([student.ppf(1-alpha/2, len(p["per_chain"])-1)
                       * max(p["se_working"], *p["se_by_block_sweeps"].values()) for p in paths])
    rows = np.array([[read(l, c, i) for i in range(CHAINS)] for c in range(3)])
    chains = rows.mean(axis=2)
    measured = chains.mean(axis=1)[:, 1:]
    # Take the greater of between-chain and within-chain blocked standard errors.
    errors = chains.std(axis=1, ddof=1)[:, 1:]/np.sqrt(CHAINS)
    for width in (1, 2, 4):
        block = rows.reshape(3, CHAINS, -1, width, 3).mean(axis=3)
        per_chain_var = block.var(axis=2, ddof=1)/block.shape[2]
        errors = np.maximum(errors, np.sqrt(per_chain_var.mean(axis=1)[:, 1:]/CHAINS))
    m, h = measured.T
    w, u = seam_weights(logratios)
    b = (w@m)**2/(2*(w@h))
    assert 0 < u < 1 and w@h > 0
    central = b/(b+u)
    width_m = student.ppf(1-alpha/2, CHAINS-1)*errors[:, 0]
    high_h = h+student.ppf(1-alpha, CHAINS-1)*errors[:, 1]
    cases = [seam_weights(logratios+widths*np.array(s)) for s in product((-1, 1), repeat=2)]
    low_m = min(wc@(m-width_m) for wc, _ in cases)
    high_m = max(wc@(m+width_m) for wc, _ in cases)
    upper_h = max(wc@high_h for wc, _ in cases)
    upper_u = max(uc for _, uc in cases)
    lower_b = max(0., low_m, -high_m)**2/(2*upper_h)
    lower = lower_b/(lower_b+upper_u)
    print(f"SU(2) L={l}: m {w@m:.9g}, M {w@h:.9g}, u_fixed {u:.9g}, "
          f"B {b:.9g}, relative-loss bound {central:.8f}, simultaneous working lower {lower:.8f}")
    print("  per-seam moments", measured.tolist(), "working SE", errors.tolist())
    print(f"  interval on m [{low_m:.9g},{high_m:.9g}], M <= {upper_h:.9g}, u <= {upper_u:.9g}")


def replicate(l):
    eta, name = (12.65, "calibrated-t3") if l == 3 else (7.35, "refine-t6")
    ratios = json.loads((ROOT/"mixed_wilson_measure_data"/(name+".json")).read_text())["paths"]
    logratios = np.array([p["log_ratio"] for p in ratios])
    radii = np.array([student.ppf(.995, len(p["per_chain"])-1)
                      * max(p["se_working"], *p["se_by_block_sweeps"].values()) for p in ratios])
    n = 24
    rows = np.array([[read(l, c, i, True) for i in range(n)] for c in range(3)])
    signed = eta*rows[..., 1]-.5*eta**2*rows[..., 2]
    means = signed.mean(axis=(1, 2))
    errors = signed.mean(axis=2).std(axis=1, ddof=1)/np.sqrt(n)
    for width in (1, 2, 4):
        block = signed.reshape(3, n, -1, width).mean(axis=3)
        within = np.sqrt(block.var(axis=2, ddof=1).mean(axis=1)/(block.shape[2]*n))
        errors = np.maximum(errors, within)
    lows = means-student.ppf(.99, n-1)*errors
    w, u = seam_weights(logratios)
    central = w@means
    pairs = [seam_weights(logratios+radii*np.array(s)) for s in product((-1, 1), repeat=2)]
    # For any proposed relative loss d, (1-d) w.lows - d*u is a
    # linear-fractional function of each positive seam ratio at fixed other.
    def certified(d):
        return min((1-d)*(wc@lows)-d*uc for wc, uc in pairs) >= 0.
    lo, hi = 0., 1.
    if certified(0.):
        for _ in range(60):
            d = (lo+hi)/2
            if certified(d):
                lo = d
            else:
                hi = d
    print(f"Replication SU(2) L={l}: eta {eta}, absolute estimate {central:.9f}, "
          f"relative estimate {central/(central+u):.8f}, simultaneous working lower {lo:.8f}")
    print("  by-seam variational means", means.tolist(), "working SE", errors.tolist(),
          "lower absolute", min(wc@lows for wc, _ in pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", metavar="BINARY")
    parser.add_argument("--replicate", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.run:
        run(args.run, args.workers, args.replicate)
    for length in (3, 6):
        if args.replicate:
            replicate(length)
        else:
            summarize(length)
