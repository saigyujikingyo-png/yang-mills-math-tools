"""Run or independently summarize IID Wilson roots and exact conditional arms."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import beta as beta_distribution

from scalar.mixed_odd_paired_blocks import electric_orbit_bound


DIRECTORY = Path(__file__).with_name("paired_survival_direct_data")
SUMMARY = Path(__file__).with_suffix(".json")
# Frozen production sample counts. The separate Haar control only checks the method.
DESIGN = {"0": (8, 1024), "0.25": (16, 2048), "0.375": (16, 1024)}
METRICS = ("D", "A", "loss_given_E1", "left_conflict_given_E1", "right_conflict_given_E1")


def seed(coupling, batch):
    material = f"YM direct 2x2x2x8 paired v1 | {coupling} | {batch}"
    return int.from_bytes(hashlib.sha256(material.encode()).digest()[:8], "little")


def location(coupling):
    return DIRECTORY / f"beta-{coupling}.csv.gz"


def run(binary, workers):
    subprocess.run([binary, "--check"], check=True)
    DIRECTORY.mkdir(exist_ok=True)
    for coupling, (batches, size) in DESIGN.items():
        def batch_data(batch):
            args = [binary, coupling, str(seed(coupling, batch)), str(size)]
            return subprocess.run(args, stdout=subprocess.PIPE, check=True).stdout.decode().splitlines()

        with ThreadPoolExecutor(max_workers=workers) as pool:
            blocks = list(pool.map(batch_data, range(batches)))
        buf = io.StringIO(newline="")
        buf.write("batch," + blocks[0][0] + "\n")
        for batch, block in enumerate(blocks):
            if len(block) != size + 1 or block[0] != blocks[0][0]:
                raise RuntimeError(f"Incomplete batch {coupling} {batch}")
            for row in block[1:]:
                buf.write(f"{batch},{row}\n")
        path = location(coupling)
        temp = path.with_suffix(".tmp")
        with temp.open("wb") as sink, gzip.GzipFile(filename="", mode="wb", fileobj=sink, mtime=0) as writer:
            writer.write(buf.getvalue().encode())
        temp.replace(path)
        print(f"beta {coupling} saved {size*batches} independent roots", flush=True)


def clopper_pearson(count, n, tail):
    if n == 0:
        return [0., 1.]
    lo = 0. if count == 0 else beta_distribution.ppf(tail, count, n-count+1)
    hi = 1. if count == n else beta_distribution.isf(tail, count+1, n-count)
    return [float(lo), float(hi)]


def orbit_envelope(beta):
    h = 0.
    if beta:
        bound = electric_orbit_bound(2, beta)
        h = math.tanh((bound["log_electric_upper"]-bound["log_electric_lower"])/2)
    # |D_2|/S_2 <= h^2; |D_2|/F_1 <= 2*h^2/(1+h^4).
    q_bound = 2*h**3/(1+h**4)
    return {"h": h, "maximum_absolute_second_bias": q_bound,
            "D_lower": .25, "D_upper": ((1+h**4)/2)**2,
            "one_end_conflict_lower": (1-q_bound**2)/2,
            "relative_loss_lower": 1-((1+q_bound**2)/2)**2}


def analyze(coupling):
    batches, size = DESIGN[coupling]
    with gzip.open(location(coupling), "rt") as reader:
        raw = list(csv.DictReader(reader))
    n = size*batches
    assert len(raw) == n
    def array(key, dtype=int):
        return np.asarray([row[key] for row in raw], dtype=dtype)
    np.testing.assert_array_equal(array("batch"), np.repeat(np.arange(batches), size))
    np.testing.assert_array_equal(array("root"), np.tile(np.arange(size), batches))
    left, right, first_l, first_r, second_l, second_r = (
        array(key) for key in ("left", "right", "first_left", "first_right", "second_left", "second_right"))
    e1, e2 = array("E1"), array("E2")
    np.testing.assert_array_equal(e1, (left == first_l) & (right == first_r))
    np.testing.assert_array_equal(e2, e1 & (left == second_l) & (right == second_r))
    assert all(np.all(abs(a) == 1) for a in (left, right, first_l, first_r))
    for side, s in (("left", second_l), ("right", second_r)):
        np.testing.assert_array_equal(abs(s), e1)
        tries = array("active_tries_" + side)
        assert np.all(tries >= 0) and np.array_equal(tries > 0, e1 == 1)
    k1, k2 = int(e1.sum()), int(e2.sum())
    accepted = e1 == 1
    kl = int((left[accepted] != second_l[accepted]).sum())
    kr = int((right[accepted] != second_r[accepted]).sum())
    observations = [(k1, n), (k2, n), (k1-k2, k1), (kl, k1), (kr, k1)]
    # One joint 95% region for both positive couplings and all five readouts
    # at each. Conditional counts have a binomial law given the E1 sample size.
    tail = 0.05/(2*2*len(METRICS)) if coupling != "0" else 0.001/(2*len(METRICS))
    metrics = {key: {"count": k, "total": m, "estimate": k/m, "interval": clopper_pearson(k,m,tail)}
               for key, (k,m) in zip(METRICS, observations)}
    marginal = [metrics[key]["interval"] for key in METRICS[-2:]]
    mismatch = {"estimate": (kl+kr)/(2*k1),
                "interval_by_reflection": [max(ci[0] for ci in marginal), min(ci[1] for ci in marginal)]}
    assert mismatch["interval_by_reflection"][0] <= mismatch["interval_by_reflection"][1]
    if coupling == "0":
        for key, target in zip(METRICS, (1/4, 1/16, 3/4, 1/2, 1/2)):
            lo, hi = metrics[key]["interval"]
            assert lo <= target <= hi
    double_loss = int(((left != second_l) & (right != second_r) & accepted).sum())
    assert kl + kr - double_loss == k1 - k2
    plaquette = array("reference_spatial_plaquette", float)
    mirror = (left[accepted] - right[accepted]) * (second_l[accepted] - second_r[accepted])
    counters = {key: int(array(key).sum()) for key in ("magnetic_proposals", "magnetic_accepts", "seam_proposals", "seam_accepts",
                                                       "active_tries_left", "active_tries_right")}
    assert counters["magnetic_accepts"] <= counters["magnetic_proposals"]
    assert counters["seam_accepts"] <= counters["seam_proposals"]
    return {"beta": float(coupling), "batches": batches, "roots_per_batch": size, "roots": n,
            "seeds": [seed(coupling, b) for b in range(batches)],
            "sha256_csv_gzip": hashlib.sha256(location(coupling).read_bytes()).hexdigest(),
            "cell_counts_neither_lost_retained": [n-k1, k1-k2, k2],
            "metrics": metrics, "weighted_one_end_conflict": mismatch,
            "deterministic_finite_box_envelope": orbit_envelope(float(coupling)),
            "conflict_both_given_E1": [double_loss, k1],
            "endpoint_bias_difference_squared_diagnostic": {"estimate": float(mirror.mean()),
                 "iid_root_se": float(mirror.std(ddof=1) / math.sqrt(k1))},
            "sample_covariance_E1_E2": np.cov([e1,e2]).tolist(),
            "reference_spatial_plaquette": {"estimate": float(plaquette.mean()),
                                             "iid_root_se": float(plaquette.std(ddof=1) / math.sqrt(n))},
            "sampling_counts": counters}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", metavar="BINARY", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.run:
        run(args.run.resolve(), args.workers)
    summary = {"geometry": {"L": 2, "N": 8, "b": [1,2,3], "isotropic": True,
                            "group": "xy shifts Z2 x Z2", "sign": "(-1)^(gx+gy)"},
               "family_coverage": {"joint_positive_couplings": 0.95, "haar_control_separate": 0.999,
                                   "method": "Clopper-Pearson with Bonferroni over the five binomial readouts per coupling"},
               "runs": [analyze(c) for c in DESIGN]}
    SUMMARY.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    for row in summary["runs"]:
        print(row["beta"], row["cell_counts_neither_lost_retained"], row["metrics"]["loss_given_E1"])
