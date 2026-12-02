"""Run and analyse independent two-seam Wilson reflection measurements."""

import argparse
import csv
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.stats import t as student


HERE = Path(__file__).resolve().parent
ROOT = HERE / "reflected-sampling"
RAW = ROOT / "raw"
ROOT_KEY = 202611290537
REPLICA = ROOT / "replication"
REPLICATION_KEY = 202611290539
CHAINS, BLOCKS, DRAWS, BURN, INNER = 24, 20, 12, 1536, 96


def seed_for(chain, purpose, root_key=ROOT_KEY):
    key = f"{root_key}:{chain}:{purpose}".encode("ascii")
    return int.from_bytes(hashlib.sha256(key).digest()[:8], "big")


def run_chain(program, chain, destination, root_key, all_reads):
    final = destination / f"chain-{chain:02d}.csv"
    if final.exists():
        return f"{chain:02d} already complete"
    partial = final.with_suffix(".partial")
    start = "hot" if chain % 2 else "cold"
    args = [program, chain, start, seed_for(chain, "outer", root_key), seed_for(chain, "inner", root_key),
            BURN, BLOCKS, DRAWS, INNER]
    if all_reads:
        args.append("--all-reads")
    with partial.open("w") as stream:
        subprocess.run([str(x) for x in args], stdout=stream, check=True)
    with partial.open() as stream:
        records = list(csv.DictReader(stream))
    if len(records) != BLOCKS * DRAWS:
        raise ValueError(f"incomplete chain {chain}")
    partial.replace(final)
    return f"{chain:02d} complete"


def run(program, repetition=False):
    destination = (REPLICA / "raw") if repetition else RAW
    root_key = REPLICATION_KEY if repetition else ROOT_KEY
    destination.mkdir(parents=True, exist_ok=True)
    subprocess.run([str(program), "--self-test"], check=True)
    with ThreadPoolExecutor(max_workers=12) as pool:
        jobs = [pool.submit(run_chain, program, i, destination, root_key, repetition) for i in range(CHAINS)]
        for job in as_completed(jobs):
            print(job.result(), flush=True)


def reflected(w, offset, j, radius):
    """One product always takes its two time differences from opposite half-circles."""
    count, period = w.shape
    rows = np.arange(count)
    total = np.zeros(count)
    for z in (offset, offset + period // 2):
        for s in range(-radius, radius + 1):
            positive = w[rows, (z + j + s + 2) % period] - w[rows, (z + j + s) % period]
            negative = w[rows, (z - j + s - 2) % period] - w[rows, (z - j + s) % period]
            total += positive * negative
    return total / (2 * (2 * radius + 1))


def symmetry_squares(w, offset, j, radius):
    rows = np.arange(len(w))
    even, odd = np.zeros(len(w)), np.zeros(len(w))
    for z in (offset, offset + 12):
        for s in range(-radius, radius + 1):
            x = w[rows, (z + j + s + 2) % 24] - w[rows, (z + j + s) % 24]
            y = w[rows, (z - j + s - 2) % 24] - w[rows, (z - j + s) % 24]
            even += ((x+y)/2)**2
            odd += ((x-y)/2)**2
    count = 2 * (2*radius + 1)
    return even/count, odd/count


def direct(w, j):
    return ((np.roll(w, -2, axis=1) - w) *
            (np.roll(w, 2 * j + 2, axis=1) - np.roll(w, 2 * j, axis=1))).mean(axis=1)


def exact_test():
    period = 16
    paths = (np.arange(2**period)[:, None] >> np.arange(period)) & 1
    transfer = np.array([[1.8, .45], [.45, 1.1]])
    weights = transfer[paths, np.roll(paths, -1, axis=1)].prod(axis=1)
    weights /= weights.sum()
    w = np.where(paths == 0, -.3, .9)
    boundaries = 2 * paths[:, 0] + paths[:, period // 2]
    mass = np.bincount(boundaries, weights)
    means = np.array([np.bincount(boundaries, weights * w[:, t]) / mass for t in range(period)]).T
    for j, radius in enumerate((0, 1, 1, 2), start=1):
        target = weights @ direct(w, j)
        expected = mass @ reflected(means, np.zeros(4, dtype=int), j, radius)
        np.testing.assert_allclose(expected, target, atol=3e-14)
        np.testing.assert_allclose(mass @ reflected(means, np.zeros(4, dtype=int), j, 0),
                                   target, atol=3e-14)
    shared_square = weights @ (w[:, 3] - w[:, 1])**2
    assert shared_square - weights @ direct(w, 1) > .1
    print("All 65,536 paths verify centering, both boundaries and every stencil.")


def collect(chain, destination, root_key, all_reads):
    with (destination / "raw" / f"chain-{chain:02d}.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == BLOCKS * DRAWS
    indices = np.arange(len(rows))
    offset = (5 * indices + chain) % 12
    assert all(int(r["chain"]) == chain and r["start"] == ("hot" if chain % 2 else "cold")
               and int(r["seed_outer"]) == seed_for(chain, "outer", root_key)
               and int(r["seed_inner"]) == seed_for(chain, "inner", root_key)
               and int(r["block"]) == k // DRAWS and int(r["draw"]) == k % DRAWS
               and int(r["offset"]) == offset[k] for k, r in enumerate(rows))
    w, first, last = [np.array([[float(r[f"{name}{t}"]) for t in range(24)] for r in rows])
                      for name in ("w", "first", "last")]
    for series in (w, first, last):
        assert np.isfinite(series).all() and np.max(np.abs(series)) <= 1.00000000001
        for seam in (offset, offset + 12):
            np.testing.assert_allclose(series[indices, seam], w[indices, seam], rtol=0, atol=2e-14)
    readings = {"p": np.array([float(r["p"]) for r in rows]), "w": w.mean(axis=1),
                "z": np.array([float(r["z"]) for r in rows])}
    full = (first + last) / 2
    for j, radius in enumerate((0, 1, 1, 2), start=1):
        readings[f"primary_b{j}"] = reflected(full, offset, j, radius)
        readings[f"center_b{j}"] = reflected(full, offset, j, 0)
        readings[f"direct_b{j}"] = direct(w, j)
        readings[f"first_b{j}"] = reflected(first, offset, j, radius)
        readings[f"last_b{j}"] = reflected(last, offset, j, radius)
        for model, stencil in (("primary", radius), ("center", 0)):
            even, odd = symmetry_squares(full, offset, j, stencil)
            np.testing.assert_allclose(even - odd, readings[f"{model}_b{j}"], rtol=0, atol=2e-18)
            readings[f"{model}_even{j}"], readings[f"{model}_odd{j}"] = even, odd
        if all_reads:
            ordinary = np.array([float(r[f"all_b{j}"]) for r in rows])
            rebuilt = np.array([float(r[f"c{2*j}"]) - 2*float(r[f"c{2*j+2}"])
                                + float(r[f"c{2*j+4}"]) for r in rows])
            np.testing.assert_allclose(ordinary, rebuilt, rtol=0, atol=2e-16)
            readings[f"allreads_b{j}"] = ordinary
    return {key: data.reshape(BLOCKS, DRAWS).mean(axis=1) for key, data in readings.items()}


def estimate(x):
    center, n = float(x.mean()), len(x)
    se = float(x.std(ddof=1) / np.sqrt(n))
    margin = float(student.ppf(.975, n - 1) * se)
    return dict(mean=center, se=se, lo=center - margin, hi=center + margin)


def fieller(x, y):
    u, v = float(x.mean()), float(y.mean())
    n = len(x)
    xx, xy, yy = (np.cov(x, y, ddof=1) / n)[[0, 0, 1], [0, 1, 1]]
    k = student.ppf(.975, n - 1)**2
    a, h, c = u*u - k*xx, k*xy - u*v, v*v - k*yy
    disc = h*h - a*c
    summary = dict(point=v/u if u else None)
    if a == 0:
        if h == 0:
            return dict(summary, kind="all" if c <= 0 else "empty")
        return dict(summary, kind="left_ray" if h > 0 else "right_ray", endpoint=-c/(2*h))
    if disc < 0:
        return dict(summary, kind="all" if a < 0 else "empty")
    roots = sorted(((-h - np.sqrt(disc))/a, (-h + np.sqrt(disc))/a))
    return dict(summary, kind="bounded" if a > 0 else "exterior", lo=roots[0], hi=roots[1])


def welch(a, b):
    va, vb = a.var(ddof=1)/len(a), b.var(ddof=1)/len(b)
    se = np.sqrt(va + vb)
    df = (va + vb)**2 / (va**2/(len(a) - 1) + vb**2/(len(b) - 1))
    center = a.mean() - b.mean()
    margin = student.ppf(.975, df) * se
    return dict(mean=center, se=se, lo=center-margin, hi=center+margin)


def split_rhat(batches):
    a, b = np.split(batches, 2, axis=1)
    split = np.concatenate((a, b))
    n = split.shape[1]
    within = split.var(axis=1, ddof=1).mean()
    return np.sqrt((n - 1)/n + split.mean(axis=1).var(ddof=1)/within)


def old_data():
    path = HERE / "matched" / "longer-time" / "nt4.csv"
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    reps = sorted({int(r["rep"]) for r in rows})
    fields = {f"b{j}": [] for j in range(1, 5)}
    for rep in reps:
        series = [r for r in rows if int(r["rep"]) == rep]
        for j in range(1, 5):
            fields[f"b{j}"].append(np.mean([float(r[f"d{j}ww"]) - float(r[f"d{j+1}ww"])
                                            for r in series]))
    return {k: np.array(v) for k, v in fields.items()}


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def summarize_method(values):
    b1, b2, b4 = (values[f"b{j}"] for j in (1, 2, 4))
    result = {key: estimate(v) for key, v in values.items()}
    contrast = estimate(.5*b2 - b4)
    contrast["one_sided_lower"] = contrast["mean"] - student.ppf(.95, len(b2)-1)*contrast["se"]
    return dict(result, b4_over_b2=fieller(b2, b4), b2_over_b1=fieller(b1, b2),
                half_b2_minus_b4=contrast)


def analyze(repetition=False):
    exact_test()
    destination = REPLICA if repetition else ROOT
    root_key = REPLICATION_KEY if repetition else ROOT_KEY
    seeds = {seed_for(i, k, r) for i in range(CHAINS) for k in ("outer", "inner")
             for r in (ROOT_KEY, REPLICATION_KEY)}
    assert len(seeds) == 4*CHAINS
    archived_seeds = set()
    for path in (HERE / "matched").rglob("nt*.csv"):
        with path.open() as stream:
            for row in csv.DictReader(stream):
                if "seed" in row:
                    archived_seeds.add(int(row["seed"]))
    assert seeds.isdisjoint(archived_seeds)
    data = [collect(i, destination, root_key, repetition) for i in range(CHAINS)]
    batches = {k: np.stack([chain[k] for chain in data]) for k in data[0]}
    chains = {k: values.mean(axis=1) for k, values in batches.items()}
    write_rows(destination / "batches.csv", [dict(chain=i, block=j, **{k: v[i, j] for k, v in batches.items()})
                               for i in range(CHAINS) for j in range(BLOCKS)])
    write_rows(destination / "chains.csv", [dict(chain=i, start="hot" if i % 2 else "cold",
                                   **{k: v[i] for k, v in chains.items()}) for i in range(CHAINS)])
    results = dict()
    methods = ["primary", "center", "direct", "first", "last"]
    if repetition:
        methods.append("allreads")
    for method in methods:
        results[method] = summarize_method({f"b{j}": chains[f"{method}_b{j}"] for j in range(1, 5)})
    old = old_data()
    results["archived"] = summarize_method(old)
    results["current_minus_archived"] = {k: welch(chains[f"primary_{k}"], v) for k, v in old.items()}
    results["diagnostics"] = {}
    for k, v in batches.items():
        s = chains[k]
        if k in ("p", "w", "z") or k.startswith("primary_b"):
            results["diagnostics"][k] = dict(
                value=estimate(s), hot_minus_cold=welch(s[1::2], s[::2]),
                last_minus_first=estimate(v[:, BLOCKS//2:].mean(axis=1) - v[:, :BLOCKS//2].mean(axis=1)),
                split_rhat=split_rhat(v))
    results["inner_last_minus_first"] = {f"b{j}": estimate(chains[f"last_b{j}"] - chains[f"first_b{j}"])
                                         for j in range(1, 5)}
    results["primary_minus_direct"] = {f"b{j}": estimate(chains[f"primary_b{j}"] - chains[f"direct_b{j}"])
                                       for j in range(1, 5)}
    if repetition:
        results["primary_minus_allreads"] = {
            f"b{j}": estimate(chains[f"primary_b{j}"] - chains[f"allreads_b{j}"]) for j in range(1, 5)}
    results["symmetry_squares"] = {}
    for method in ("primary", "center"):
        for j in (2, 4):
            even, odd = chains[f"{method}_even{j}"], chains[f"{method}_odd{j}"]
            results["symmetry_squares"][f"{method}_b{j}"] = dict(
                half_sum_squared=estimate(even), half_difference_squared=estimate(odd),
                correlation=np.corrcoef(even, odd)[0, 1], difference=estimate(even-odd))
    results["metadata"] = dict(root_key=root_key, chains=CHAINS, blocks_per_chain=BLOCKS,
                               outer_per_block=DRAWS, unique_seeds_both_cohorts=len(seeds),
                               unique_checked_archived_seeds=len(archived_seeds))
    with (destination / "summary.json").open("w") as stream:
        json.dump(results, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")
    print("Validated all chain metadata, all frozen readings and all 480 batches.")
    print(json.dumps(results["primary"], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    runner = actions.add_parser("sample")
    runner.add_argument("program", type=Path)
    repeat = actions.add_parser("sample-replication")
    repeat.add_argument("program", type=Path)
    actions.add_parser("verify")
    actions.add_parser("analyze")
    actions.add_parser("analyze-replication")
    arguments = parser.parse_args()
    if arguments.action == "sample":
        run(arguments.program.resolve())
    elif arguments.action == "sample-replication":
        run(arguments.program.resolve(), True)
    elif arguments.action == "verify":
        exact_test()
    elif arguments.action == "analyze":
        analyze()
    elif arguments.action == "analyze-replication":
        analyze(True)
