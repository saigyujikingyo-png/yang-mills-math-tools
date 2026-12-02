"""Positive Wilson seam calibration on the 6^3 x 8 and 6^3 x 10 time circles."""
import argparse
import concurrent.futures
import gzip
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import ttest_ind

from scalar.mixed_wilson_measure import load_chain, path_summary


DATA = Path(__file__).with_name("mixed_deep_circle_calibration_data")
BETA = 2.510363
WINDOWS = 25
MEASURED = 4096
STRIDE = 4


def settings(n, batch, branch, index):
    seed = 951310003 + 10000019*n + 6135373*batch + 1000333*branch + 104729*index
    return [6, n, BETA, branch, WINDOWS, 1024*(batch+1), MEASURED, STRIDE, seed, index%2, 2]


def target(n, batch, branch, index):
    return DATA / f"n{n}-{'ab'[batch]}" / f"path{branch}-chain{index:02d}.txt.gz"


def run(binary, workers):
    jobs = [(n, batch, branch, index) for batch in range(2) for index in range(4)
            for n in (8, 10) for branch in range(2)]

    def one(job):
        path = target(*job)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            read(*job)
            return
        response = subprocess.run([binary, *map(str, settings(*job))], capture_output=True, check=True)
        temp = path.with_suffix(".partial")
        temp.write_bytes(gzip.compress(response.stdout, compresslevel=6, mtime=0))
        temp.replace(path)
        print(path.relative_to(DATA), flush=True)

    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, jobs))


def read(n, batch, branch, index):
    path = target(n, batch, branch, index)
    chain = load_chain(path)
    names = ("L", "T", "beta", "branch", "K", "warm", "measured", "stride", "seed", "hot", "shift")
    if not all(float(chain["meta"][name]) == expected for name, expected
               in zip(names, settings(n, batch, branch, index))):
        raise ValueError(f"unexpected geometry or chain settings in {path}")
    if chain["score"].shape != (MEASURED//STRIDE, WINDOWS):
        raise ValueError(f"incomplete chain in {path}")
    chain["batch"] = "ab"[batch]
    return chain


def analyze(n):
    paths, batches = [], []
    for branch in range(2):
        groups = [[read(n, batch, branch, i) for i in range(4)] for batch in range(2)]
        single = [path_summary(group) for group in groups]
        combined = path_summary(groups[0]+groups[1])
        separate = [[item["log_ratio"] for item in lot["per_chain"]] for lot in single]
        test = ttest_ind(*separate, equal_var=False)
        combined.update(df=7, batch_welch_p=float(test.pvalue))
        paths.append(combined)
        batches.append(single)
    content = dict(L=6, N=n, beta=BETA, displacement=2, paths=paths, separate_batches=batches)
    def native(value):
        if isinstance(value, np.generic):
            return value.item()
        raise TypeError(type(value))
    (DATA/f"n{n}.json").write_text(json.dumps(content, default=native, indent=2, allow_nan=False)+"\n")
    return [(p["log_ratio"], p["se_working"], p["batch_welch_p"]) for p in paths]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "analyze"))
    parser.add_argument("--binary", default="/tmp/ym-deep-circle-20261129")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.mode == "run":
        run(args.binary, args.workers)
    else:
        for length in (8, 10):
            print(length, analyze(length))
