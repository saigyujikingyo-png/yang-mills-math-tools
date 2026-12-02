"""Five genuine 5^4 Wilson seams for last visible sign disagreement."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np


DATA = Path(__file__).resolve().parent / "mixed_odd_volume_last_data"
SEAMS = ("00", "10", "20", "11", "21")
SIGN = (1, -1, 1, 1, -1)
BASE = {"a": 3129361342000, "b": 3449320060000}
WARM = {"a": 4096, "b": 8192}
COUNT = 32768
STRIDE = 8
BLOCK = 16
NCHAIN = 6
NAMES = ["w_none", "w1", "w2", "p_none", "p1", "p2"]
PANELS = (256, 1024, 4096)


def seed(batch, c, i):
    return BASE[batch] + 20001072*c + 104729*i


def path(batch, c, i):
    return DATA/batch/f"seam{SEAMS[c]}-chain{i:02}.txt.gz"


def read(batch, c, i):
    with gzip.open(path(batch, c, i), "rt") as f:
        tokens = f.readline().strip().split()[1:]
        expected = dict(L=5, N=5, beta=2.299188, shift=1, steps=1, alpha=0.4,
                        seam=c, warm=WARM[batch], count=COUNT, stride=STRIDE,
                        block=BLOCK, seed=seed(batch, c, i), hot=i%2)
        actual = dict(zip(tokens[::2], map(float, tokens[1::2])))
        if actual != expected:
            raise ValueError(f"wrong header {actual}")
        if f.readline().strip().split() != ["#", "sweep", "plaquette", *NAMES]:
            raise ValueError("wrong columns")
        data = np.loadtxt(f)
    assert data.shape == (COUNT//(STRIDE*BLOCK), 8) and np.all(np.isfinite(data))
    np.testing.assert_array_equal(data[:, 0], np.arange(STRIDE*BLOCK, COUNT+1, STRIDE*BLOCK))
    np.testing.assert_allclose(data[:, 5:8].sum(axis=1), 1., atol=2e-13, rtol=0.)
    np.testing.assert_allclose(data[:, 2:5], SIGN[c]*data[:, 5:8], atol=2e-13, rtol=0.)
    assert np.all((data[:, 1] >= -1) & (data[:, 1] <= 1))
    assert np.all((data[:, 5:8] >= 0) & (data[:, 5:8] <= 1))
    return data[:, 1:]


def run(binary, workers):
    if workers not in range(1, 5):
        raise ValueError("choose one to four workers")
    started = monotonic()
    for batch in BASE:
        (DATA/batch).mkdir(exist_ok=True)

    def job(key):
        batch, c, i = key
        dest = path(batch, c, i)
        if dest.exists():
            read(*key)
            return
        args = [str(c), str(WARM[batch]), str(COUNT), str(STRIDE), str(BLOCK), str(seed(*key))]
        result = subprocess.run([binary, *args], capture_output=True, check=True)
        partial = dest.with_suffix(".partial")
        partial.write_bytes(gzip.compress(result.stdout, mtime=0))
        partial.replace(dest)
        read(*key)
        print(f"{batch} {SEAMS[c]} chain {i} elapsed {monotonic()-started:.1f}s", flush=True)

    # Interleave the two independent runs, ordered by parity and geometry.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(job, [(b, c, i) for i in range(NCHAIN) for c in range(len(SEAMS))
                           for b in BASE]))


def covariance_mean(points):
    return np.atleast_2d(np.cov(points, rowvar=False, ddof=1))/len(points)


def covariance_panels(x, width):
    n, nblock, nvar = x.shape
    step = width//(STRIDE*BLOCK)
    panels = x.reshape(n, nblock//step, step, nvar).mean(axis=2)
    # A chain's own mean centers its nonoverlapping panels. Add variances of
    # independent equally weighted chains without counting between-start drift twice.
    return sum(covariance_mean(p) for p in panels)/n**2


def estimate(x):
    cm = x.mean(axis=1)
    chain = covariance_mean(cm)
    block = {str(w): covariance_panels(x, w) for w in PANELS}
    se = np.sqrt(np.maximum.reduce([m.diagonal() for m in [chain, *block.values()]]))
    return dict(mean=cm.mean(axis=0), se=se, df=len(cm)-1, chain_means=cm,
                covariance_chain=chain, covariance_by_block_sweeps=block)


def diagnostic(mean, se):
    return dict(difference=mean, se=se, standardized=np.divide(mean, se,
                out=np.zeros_like(mean), where=se>0))


def independent(a, b):
    return diagnostic(a["mean"]-b["mean"], np.hypot(a["se"], b["se"]))


def pack(x, keys):
    result = estimate(x[:, :, 1:])
    result["seeds"] = [seed(*key) for key in keys]
    result["starts"] = ["hot" if key[-1]%2 else "cold" for key in keys]
    result["plaquette"] = estimate(x[:, :, 0:1])
    result["per_placement_signed_second_moments"] = result["mean"][3:]
    onehot = np.diag(result["mean"][3:])
    result["per_placement_signed_second_moment_matrix"] = onehot
    result["sample_covariance_single_placement_signed"] = onehot-np.outer(
        result["mean"][:3], result["mean"][:3])
    mid = x.shape[1]//2
    half = x[:, mid:].mean(axis=1)-x[:, :mid].mean(axis=1)
    std = np.sqrt(covariance_mean(half).diagonal())
    hot = np.array([key[-1]%2>0 for key in keys])
    result["diagnostic_columns"] = ["plaquette", *NAMES]
    result["second_minus_first_half"] = diagnostic(half.mean(axis=0), std)
    result["hot_minus_cold"] = independent(estimate(x[hot]), estimate(x[~hot]))
    return result


def convert(x):
    if isinstance(x, (np.ndarray, np.generic)):
        return x.tolist()
    raise TypeError(type(x).__name__)


def summarize():
    obj = dict(seams=SEAMS, columns=NAMES, beta=2.299188, L=5, N=5, signs=SIGN,
               class_label_multiplicities=[12,28,4,16,4], warmups=WARM,
               production_sweeps_per_chain=COUNT, raw_block_sweeps=STRIDE*BLOCK,
               observation_stride=STRIDE, batches={b:{"by_seam":{}} for b in BASE},
               combined={"by_seam":{}})
    for c, code in enumerate(SEAMS):
        rows, keys = [], []
        grouped = []
        for batch in BASE:
            group = [(batch,c,i) for i in range(NCHAIN)]
            x = np.array([read(*key) for key in group])
            obj["batches"][batch]["by_seam"][code] = pack(x, group)
            rows.append(x)
            keys.extend(group)
            grouped.append(estimate(x))
        total = pack(np.concatenate(rows), keys)
        total["batch_b_minus_a"] = independent(grouped[1], grouped[0])
        obj["combined"]["by_seam"][code] = total
    dest = DATA/"summary.json"
    partial = dest.with_suffix(".partial")
    partial.write_text(json.dumps(obj, default=convert, indent=2, allow_nan=False)+"\n")
    partial.replace(dest)
    for c, result in obj["combined"]["by_seam"].items():
        print(c, "probabilities", result["mean"][3:], "se", result["se"][3:],
              "batch, half, start max |z|", *[np.max(np.abs(result[k]["standardized"]))
                 for k in ("batch_b_minus_a","second_minus_first_half","hot_minus_cold")])
    return obj


def observable_information():
    from scipy.stats import t as student
    summary = json.loads((DATA/"summary.json").read_text())
    joint = json.loads((DATA.parent/"mixed_odd_volume_last_bounds.json").read_text())
    assert joint["tail"] == .05/36
    rows = [summary["combined"]["by_seam"][code] for code in SEAMS]
    center = np.array([r["mean"][3:] for r in rows])
    se = np.array([r["se"][3:] for r in rows])
    radius = student.ppf(1-joint["tail"], 11)*se
    lo, hi = np.maximum(0., center-radius), np.minimum(1., center+radius)
    np.testing.assert_allclose(np.stack([lo, hi], axis=-1), joint["combined_probability_intervals"])
    x_lower = np.exp(joint["log_intervals"][0][0])
    u_upper = joint["main"]["u"][1]

    def positive(rates, r20, r11):
        return (3*rates[0] + r20*rates[2] + 4*r11*rates[3])/(3+r20+4*r11)

    def negative(rates, r10, r21):
        return (7*r10*rates[1] + r21*rates[4])/(7*r10+r21)

    pcorners = list(product((0., 1.), repeat=2))
    ncorners = list(product((x_lower, 1.), (0., 1.)))
    p_lo = np.min([positive(lo, *c) for c in pcorners], axis=0)
    p_hi = np.max([positive(hi, *c) for c in pcorners], axis=0)
    n_lo = np.min([negative(lo, *c) for c in ncorners], axis=0)
    n_hi = np.max([negative(hi, *c) for c in ncorners], axis=0)
    gap = n_lo[1]-p_hi[1]
    raw_gap = min(lo[1,1], lo[4,1])-p_hi[1]
    sign_prefactor = (1-u_upper**2)/2
    determinant = p_lo[0]*n_lo[1] - p_hi[1]*n_hi[0]
    k_lower = sign_prefactor*determinant
    p01_upper = 1-np.min(lo[:,2])
    assert min(gap, raw_gap, determinant, k_lower) > 0
    result = dict(tail=joint["tail"], r10_lower=x_lower, u_upper=u_upper,
                  positive_label_conditional_lower=p_lo, positive_label_conditional_upper=p_hi,
                  negative_label_conditional_lower=n_lo, negative_label_conditional_upper=n_hi,
                  first_bin_negative_minus_positive_uncalibrated_lower=raw_gap,
                  first_bin_negative_minus_positive_lower=gap,
                  first_bin_negative_covariance_lower=sign_prefactor*gap,
                  determinant_lower=determinant, w0p1_minus_w1p0_lower=k_lower,
                  first_two_bins_total_probability_upper=p01_upper,
                  mean_signature0_minus_mean_signature1_lower=4*k_lower/p01_upper**2,
                  squared_prediction_loss_on_merging_bins_lower=4*k_lower**2/p01_upper**3)
    dest = DATA/"observable-information.json"
    dest.write_text(json.dumps(result, default=convert, indent=2, allow_nan=False)+"\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", metavar="BINARY")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--information", action="store_true",
                        help="only recalculate the visible-bin square loss using the joint bounds")
    args = parser.parse_args()
    if args.run:
        run(args.run, args.workers)
    if args.run or not args.information:
        summarize()
    if args.information:
        print(json.dumps(observable_information(), default=convert, indent=2))
