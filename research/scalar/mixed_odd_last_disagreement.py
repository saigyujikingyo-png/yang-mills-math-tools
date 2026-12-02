"""Last visible sign disagreement on a single SU(2) circle, with exact controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student

from .mixed_odd_wilson import seam_weights


ROOT = Path(__file__).resolve().parent
DATA = ROOT/"mixed_odd_last_disagreement_data"
N = 16


def last_weights(q, length):
    s = (1+q)/2
    return [s**length, *[-q**j*(1-s)*s**(length-j-1) for j in range(length)]]


def check_bucket():
    for q in (Fraction(1, 3), Fraction(3, 4), Fraction(63, 64)):
        s = (1+q)/2
        J = 7
        direct = [Fraction(0) for _ in range(J+1)]
        for flips in product((1, -1), repeat=J):
            value, last, weight = 1, 0, Fraction(1)
            for j in reversed(range(J)):
                value *= flips[j]
                weight *= s if flips[j] == 1 else 1-s
                if value == -1 and last == 0:
                    last = j+1
            direct[last] += weight*value
        assert direct == last_weights(q, J)
        for j in range(J+1):
            compression = abs(sum(direct[:j+1])) + sum(map(abs, direct[j+1:]))
            assert compression == 2*q**j*s**(J-j)-q**J
        assert sum(direct) == q**J


def path(c, i, repeat=False):
    prefix = "replicate-" if repeat else ""
    return DATA/f"{prefix}seam{c}-chain{i:02d}.txt.gz"


def read(c, i, repeat=False):
    with gzip.open(path(c, i, repeat), "rt") as f:
        tokens = f.readline().split()[1:]
        meta = dict(zip(tokens[::2], tokens[1::2]))
        assert (int(meta["seam"]), int(meta["chain"]), int(meta["seed"])) == (
            c, i, 17300473117+4700000000*repeat+1000076*c+104729*i)
        data = np.loadtxt(f)
    count = 4096 if repeat else 1536
    np.testing.assert_array_equal(data[:, 0], np.arange(64, count+1, 64))
    assert data.shape == (count//64, 7)
    np.testing.assert_allclose(data[:, 1:4].sum(axis=1), [1., -.75, .6][c], atol=2e-12)
    np.testing.assert_allclose(data[:, 4:7].sum(axis=1), 1., atol=2e-12)
    assert np.min(data[:, 4:7]-np.abs(data[:, 1:4])) > -2e-12
    return data[:, 1:]


def run(binary, workers, repeat):
    def sample(job):
        c, i = job
        target = path(c, i, repeat)
        if target.exists():
            read(c, i, repeat)
            return
        cmd = [binary, str(c), str(i)]
        if repeat:
            cmd.append("replicate")
        result = subprocess.run(cmd, capture_output=True, check=True)
        temp = target.with_suffix(".partial")
        temp.write_bytes(gzip.compress(result.stdout, mtime=0))
        temp.replace(target)
        read(c, i, repeat)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(sample, [(c, i) for i in range(N) for c in range(3)]))


def losses(w):
    f = np.array([sum(abs(w)), abs(w[0]+w[1])+abs(w[2]), abs(sum(w))])
    return f, 1-f[1:]/f[:-1]


def summarize(repeat):
    data = np.array([[read(c, i, repeat) for i in range(N)] for c in range(3)])
    cal = json.loads((ROOT/"mixed_wilson_measure_data"/"refine-t6.json").read_text())["paths"]
    logs = np.array([p["log_ratio"] for p in cal])
    alpha = .05/11
    radius = np.array([student.ppf(1-alpha/2, len(p["per_chain"])-1)
                       * max(p["se_working"], *p["se_by_block_sweeps"].values()) for p in cal])
    weight, u = seam_weights(logs)
    centers = data.mean(axis=(1, 2))
    w = weight@centers[:, :3]
    np.testing.assert_allclose(w.sum(), u, atol=2e-12)
    errors = data.mean(axis=2).std(axis=1, ddof=1)[:, :3]/np.sqrt(N)
    for width in (1, 2, 4):
        block = data.reshape(3, N, -1, width, 6).mean(axis=3)
        new = np.sqrt(block.var(axis=2, ddof=1).mean(axis=1)[:, :3]/(N*block.shape[2]))
        errors = np.maximum(errors, new)
    bounds = student.ppf(1-alpha/2, N-1)*errors
    pairs = [seam_weights(logs+radius*np.array(s)) for s in product((-1, 1), repeat=2)]
    corners = [wc for wc, _ in pairs]
    lo = np.min([wc@(centers[:, :3]-bounds) for wc in corners], axis=0)
    hi = np.max([wc@(centers[:, :3]+bounds) for wc in corners], axis=0)
    f, point = losses(w)
    def cancelled(l1, h1, l2, h2):
        return 2*max(0., min(l1, -h2), min(l2, -h1))
    print("6^4 SU(2) fine grid, endpoint product signed masses (none,1,2):", w.tolist())
    print("  bin probabilities", (weight@centers[:, 3:]).tolist(), "u", u)
    print("  simultaneous working intervals", list(zip(lo, hi)))
    print("  observed absolute norms", f.tolist(), "relative losses", point.tolist())
    lower1 = cancelled(lo[0], hi[0], lo[1], hi[1])
    lower2 = cancelled(lo[:2].sum(), hi[:2].sum(), lo[2], hi[2])
    r1 = lower1/np.maximum(np.abs(lo), np.abs(hi)).sum()
    r2 = lower2/(max(abs(lo[:2].sum()), abs(hi[:2].sum()))+max(abs(lo[2]), abs(hi[2])))
    print("  certified absolute and relative working lower endpoints",
          [lower1, lower2], [r1, r2])
    # The event "last disagreement at 1" is measurable on the *entire* middle
    # path conditional on the two time-1 cut slices and the reference.
    # By the Markov property its conditional average is an admissible detector.
    lo_full, hi_full = 0., 1.
    max_by_seam = centers[:, 1]+bounds[:, 1]
    for _ in range(60):
        d = (lo_full+hi_full)/2
        if min(-2*(1-d)*(wc@max_by_seam)-d*uc for wc, uc in pairs) >= 0.:
            lo_full = d
        else:
            hi_full = d
    print("  from first pair to center: full absolute-envelope contribution",
          -2*w[1], "point relative lower function", -2*w[1]/(u-2*w[1]),
          "simultaneous working relative lower", lo_full)
    records = data[..., 1]
    half = records.shape[-1]//2
    halves = records[..., half:].mean(axis=2)-records[..., :half].mean(axis=2)
    time_diff = weight@halves.mean(axis=1)
    time_se = np.linalg.norm(weight*halves.std(axis=1, ddof=1)/np.sqrt(N))
    cold, hot = records[:, 1::2].mean(axis=2), records[:, ::2].mean(axis=2)
    start_diff = weight@(hot.mean(axis=1)-cold.mean(axis=1))
    start_se = np.linalg.norm(weight*np.sqrt((cold.var(axis=1, ddof=1)
                                               +hot.var(axis=1, ddof=1))/(N/2)))
    print("  diagnostics for w1 (central seam weights): last minus first half",
          time_diff, "+/-", time_se, "hot minus cold", start_diff, "+/-", start_se)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", metavar="BINARY")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--replicate", action="store_true")
    args = parser.parse_args()
    check_bucket()
    if args.run:
        run(args.run, args.workers, args.replicate)
    summarize(args.replicate)
