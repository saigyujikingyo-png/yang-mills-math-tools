"""Temperature-ladder calibration of projected four- and eight-step Wilson circles."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t as student


DATA = Path(__file__).with_name("mixed_paired_purity_data")
BETA = 2.299188
NODES = 17
CHAINS = 16
PRODUCTION = 16384
STRIDE = 8


def settings(n, node, chain):
    seed = 712340021819 + 1794389*n + 9176*node + 104729*chain
    return (n, node, 4096 if chain < 8 else 8192, PRODUCTION, STRIDE, chain, seed)


def filename(n, node, chain):
    return DATA / f"n{n}-chain{chain:02d}" / f"beta{node:02d}.txt.gz"


def read(n, node, chain):
    path = filename(n, node, chain)
    with gzip.open(path, "rt") as file:
        header = file.readline().split()[1:]
        metadata = dict(zip(header[::2], header[1::2]))
        keys = ("n", "node", "warm", "count", "stride", "chain", "seed")
        if tuple(int(metadata[k]) for k in keys) != settings(n, node, chain):
            raise ValueError(f"mismatched run in {path}")
        if abs(float(metadata["beta"])-node*BETA/(NODES-1)) > 2e-14:
            raise ValueError(f"mismatched coupling in {path}")
        data = np.loadtxt(file)
    np.testing.assert_array_equal(data[:, 0], np.arange(STRIDE, PRODUCTION+1, STRIDE))
    if not np.isfinite(data).all() or np.max(abs(data[:, 1])) > 6*8*n:
        raise ValueError(f"invalid Wilson action in {path}")
    return data[:, 1]


def run(binary, workers):
    def one(job):
        n, node, chain = job
        path = filename(*job)
        if path.exists():
            read(*job)
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run([binary, *map(str, settings(*job))], check=True, capture_output=True)
        partial = path.with_suffix(".partial")
        partial.write_bytes(gzip.compress(proc.stdout, compresslevel=6, mtime=0))
        partial.replace(path)
    jobs = [(n, node, chain) for chain in range(CHAINS) for node in range(NODES) for n in (4, 8)]
    with ThreadPoolExecutor(workers) as pool:
        futures = [pool.submit(one, job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            future.result()
            if i % 68 == 0:
                print(f"{i}/{len(jobs)} nodes saved", flush=True)


def bar(low, high, dbeta):
    """log(Z_high/Z_low) from equilibrium samples, equal numbers on both sides."""
    left, right = dbeta*low, dbeta*high
    def score(log_ratio):
        return expit(left-log_ratio).mean() - expit(log_ratio-right).mean()
    lower, upper = min(left.min(), right.min()), max(left.max(), right.max())
    root = brentq(score, lower-1., upper+1., xtol=2e-13)
    return root, float(2*expit(left-root).mean())


def ladder(action):
    edges = [bar(action[i], action[i+1], BETA/(NODES-1)) for i in range(NODES-1)]
    return sum(x for x, _ in edges), [o for _, o in edges]


def check_bar():
    # Flat prior on actions 0,1 tilted by log(3); the target has weights 1/4,3/4.
    low = np.array([0., 0., 1., 1.])
    high = np.array([0., 1., 1., 1.])
    change, overlap = bar(low, high, np.log(3.))
    reverse, _ = bar(high, low, -np.log(3.))
    np.testing.assert_allclose([change, reverse], [np.log(2.), -np.log(2.)], atol=2e-13)
    assert 0. < overlap <= 1.


def purity(data):
    four, overlap4 = ladder(data[0])
    eight, overlap8 = ladder(data[1])
    return 2*four-eight, min(*overlap4, *overlap8)


def analyze():
    check_bar()
    # Dimensions are period, temperature, chain, chronological observation.
    data = np.array([[[read(n, i, c) for c in range(CHAINS)]
                       for i in range(NODES)] for n in (4, 8)])
    samples = np.array([purity(data[:, :, c, :])[0] for c in range(CHAINS)])
    value, overlap = purity(data)
    se_chain = samples.std(ddof=1)/np.sqrt(CHAINS)
    errors = {}
    for size in (128, 512, 1024):
        n_panels = data.shape[-1]//size
        panels = np.array([[purity(data[:, :, c, j*size:(j+1)*size])[0]
                            for j in range(n_panels)] for c in range(CHAINS)])
        errors[size] = np.sqrt(panels.var(axis=1, ddof=1).mean()/(CHAINS*n_panels))
    err = max(se_chain, *errors.values())
    upper = max(samples.mean(), value) + student.ppf(.975, CHAINS-1)*err
    result = dict(s2_pooled=value, s2_chains=samples.tolist(), s2_mean=samples.mean(),
                  se_chains=se_chain, se_panels=errors, upper_s2=upper,
                  purity_estimate=np.exp(-value), purity_working_lower=np.exp(-upper),
                  min_bar_overlap=overlap,
                  by_batch=[samples[:8].mean(), samples[8:].mean()],
                  by_start=[samples[::2].mean(), samples[1::2].mean()])
    original = json.loads(Path(__file__).with_name("mixed_odd_paired_terminal.json").read_text())
    projected = next(row for row in original if row["side"]==2 and row["period"]==4)
    u4 = projected["terminal_u_upper"]
    cost = u4*np.exp(upper)
    mass = -np.log(cost)/4
    multiplier = 2*np.exp(-mass)
    result.update(u4_working_upper=u4, xi_working_upper=cost, lattice_energy_working_lower=mass,
                  one_step_multiplier=multiplier, first_deficit_upper=np.sqrt(cost),
                  all_layers_mismatch_lower=(1-np.sqrt(cost))/2 if multiplier<=1. else 0.,
                  joint_nominal_failure_upper=.025+.05/24,
                  total_independent_node_chains=2*NODES*CHAINS,
                  production_sweeps=2*NODES*CHAINS*PRODUCTION,
                  raw_action_observations=2*NODES*CHAINS*PRODUCTION//STRIDE)
    (DATA/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run","analyze"))
    parser.add_argument("--binary", default="/tmp/ym-paired-purity-20261129")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    if args.mode == "run":
        run(args.binary, args.workers)
    else:
        analyze()
