"""Sample or analyze an independent two-shell measurement of the Wilson midpoint."""

import argparse
import csv
import gzip
import io
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t as student


DIRECTORY = Path(__file__).resolve().parent / "midpoint-modes"
FEATURES = ["P", "W", "Z", "I1", "I2"]


def sample(program, replication):
    directory = DIRECTORY / "replication" if replication else DIRECTORY
    directory.mkdir(parents=True, exist_ok=True)
    settings = dict(L=6, beta=2.299188, r=2, b=2,
                    seed_key=29112654 if replication else 29112653, chains_per_gap=24,
                    workers=12, burn=512, records=320, stride=4, inner=8,
                    held_out_chains=list(range(12, 24)))
    (directory / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")

    def run(job):
        gap, chain = job
        seed = int(np.random.SeedSequence([settings["seed_key"], gap, chain])
                   .generate_state(1, dtype=np.uint64)[0])
        start = "hot" if chain % 2 else "cold"
        args = [gap, seed, start, settings["burn"], settings["records"], settings["stride"],
                settings["inner"], chain]
        result = subprocess.run([str(program.resolve()), *map(str, args)], check=True,
                                capture_output=True, text=True)
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        if [int(row["record"]) for row in rows] != list(range(settings["records"])):
            raise RuntimeError(f"Incomplete chain {job}")
        for row in rows:
            row["seed"] = seed
        return rows

    with ThreadPoolExecutor(max_workers=settings["workers"]) as pool:
        for fold, first in (("train", 0), ("holdout", 12)):
            for gap in (2, 4):
                path = directory / f"{fold}-gap{gap}.csv.gz"
                partial = path.with_name(path.name + ".partial")
                rows = pool.map(run, [(gap, i) for i in range(first, first+12)])
                with gzip.open(partial, "wt", newline="") as destination:
                    writer = None
                    for chain in rows:
                        if writer is None:
                            writer = csv.DictWriter(destination, fieldnames=chain[0].keys())
                            writer.writeheader()
                        writer.writerows(chain)
                partial.replace(path)
                print(f"Finished {path.name}", flush=True)


def load_gap(gap, directory=DIRECTORY):
    fields = FEATURES + ["left", "right", "side2", "left_right"]
    chains = {}
    for fold in ("train", "holdout"):
        with gzip.open(directory / f"{fold}-gap{gap}.csv.gz", "rt") as source:
            for row in csv.DictReader(source):
                chain = int(row["chain"])
                if int(row["record"]) != len(chains.setdefault(chain, [])):
                    raise ValueError("Out-of-order records")
                chains[chain].append([float(row[name]) for name in fields])
    if sorted(chains) != list(range(24)):
        raise ValueError("Expected 24 independent chains for each gap")
    return np.asarray([chains[i] for i in range(24)])


def observables(data):
    x = data[:, :, :5]
    y = data[:, :, 5:7].mean(axis=2, keepdims=True)
    return np.concatenate([x, y], axis=2)


def moments(data):
    h = observables(data)
    means = h.mean(axis=1)
    count = len(means)
    summed = means.sum(axis=0)
    # Distinct chain pairs estimate products of population means independently.
    centers = (np.outer(summed, summed) - means.T @ means) / (count*(count-1))
    second = np.einsum("cri,crj->ij", h, h) / (count * h.shape[1])
    cov = second - centers
    side_variance = data[:, :, 7].mean() - centers[-1, -1]
    transmission = data[:, :, 8].mean() - centers[-1, -1]
    return cov, side_variance, transmission


def projected(data):
    cov, var_y, transmission = moments(data)
    base = cov[:3, :3]
    modes = cov[:3, 3:5]
    cross = cov[:3, 5]
    control = np.linalg.solve(base, modes)
    residual_gram = cov[3:5, 3:5] - modes.T @ control
    residual_cross = cov[3:5, 5] - control.T @ cross
    slopes = np.linalg.solve(residual_gram, residual_cross)
    chol = np.linalg.cholesky(residual_gram)
    signed = np.linalg.solve(chol, residual_cross) / np.sqrt(var_y)
    extra = residual_cross @ slopes
    assert np.isclose(extra/var_y, signed @ signed)
    z_control = np.linalg.solve(base[:2, :2], base[:2, 2])
    z_var = base[2, 2] - z_control @ base[:2, 2]
    z_signed = (cross[2] - z_control @ cross[:2]) / np.sqrt(z_var*var_y)
    return dict(variance=var_y, transmitted=transmission/var_y,
                base=(cross @ np.linalg.solve(base, cross))/var_y, abs_added=extra,
                frac_added=extra/var_y, sign1=signed[0], sign2=signed[1],
                slope1=slopes[0], slope2=slopes[1],
                winding_signed=z_signed, winding_added=z_signed**2,
                mode_corr=residual_gram[0, 1] / np.sqrt(residual_gram[0, 0]*residual_gram[1, 1]))


def fit(data, dimension):
    h = observables(data).reshape(-1, 6)
    x, y = h[:, :dimension], h[:, 5]
    mean = x.mean(axis=0)
    slope = np.linalg.lstsq(x-mean, y-y.mean(), rcond=None)[0]
    return lambda new: y.mean() + (new[:, :, :dimension]-mean) @ slope


def confirmation(train, test):
    base, full = fit(train, 3), fit(train, 5)
    target = observables(test)[:, :, 5]
    gain = ((target-base(test))**2-(target-full(test))**2).mean(axis=1)
    var = projected(train)["variance"]
    return (gain.mean(), gain.mean()/var, gain.std(ddof=1)/np.sqrt(len(test))/var)


def write_table(name, rows, directory=DIRECTORY):
    with (directory/name).open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def projection_summary(gap, data):
    count = len(data)
    estimate = projected(data)
    dropped = [projected(np.delete(data, j, axis=0)) for j in range(count)]
    se = {}
    for name in estimate:
        values = np.array([omitted[name] for omitted in dropped])
        se[name] = np.sqrt((count-1)/count * np.sum((values-values.mean())**2))
    radius = student.ppf(1-.05/(2*4), count-1)
    signs = np.array([estimate["sign1"], estimate["sign2"]])
    half = radius * np.array([se["sign1"], se["sign2"]])
    nearest = np.maximum(0, np.abs(signs)-half)
    farthest = np.abs(signs)+half
    return dict(gap=gap, **estimate, **{k+"_se": v for k, v in se.items()},
                signed_family_multiplier=radius, frac_box_low=nearest@nearest,
                frac_box_high=farthest@farthest)


def analyse(directory):
    results, confirmations, diagnostics = [], [], []
    for gap in (2, 4):
        data = load_gap(gap, directory)
        row = projection_summary(gap, data)
        results.append(row)
        for label, train, test in (("predeclared", data[:12], data[12:]),
                                   ("reverse", data[12:], data[:12])):
            absolute, mean, error = confirmation(train, test)
            # Held-out chains are independent of the trained predictors and denominator.
            rad = student.ppf(.9875, len(test)-1)  # Two predeclared geometries.
            confirmations.append(dict(gap=gap, direction=label, abs_gain=absolute, frac_gain=mean,
                                      se=error, low=mean-rad*error, high=mean+rad*error))
        for label, subset in (("cold", data[::2]), ("hot", data[1::2]),
                              ("first_half", data[:, :data.shape[1]//2]),
                              ("last_half", data[:, data.shape[1]//2:])):
            check = projected(subset)
            mean = observables(subset).mean(axis=(0, 1))
            diagnostics.append(dict(gap=gap, group=label, **dict(zip(FEATURES+["sideW"], mean)),
                                    sign1=check["sign1"], sign2=check["sign2"],
                                    frac_added=check["frac_added"]))
        print(f"{directory.name} gap={gap}: added={row['frac_added']:.8f}, "
              f"family box [{row['frac_box_low']:.8f}, {row['frac_box_high']:.8f}]", flush=True)
        print(f"held-out {confirmations[-2]}", flush=True)
    write_table("estimates.csv", results, directory)
    write_table("validation.csv", confirmations, directory)
    write_table("diagnostics.csv", diagnostics, directory)


def independent_validation():
    rows, combined, sensitivity, drift = [], [], [], []
    for gap in (2, 4):
        train = load_gap(gap)
        test = load_gap(gap, DIRECTORY / "replication")
        absolute, mean, error = confirmation(train, test)
        radius = student.ppf(.9875, len(test)-1)
        rows.append(dict(gap=gap, abs_gain=absolute, frac_gain=mean, se=error,
                         low=mean-radius*error, high=mean+radius*error))
        both = np.concatenate([train, test])
        combined.append(projection_summary(gap, both))
        length = both.shape[1]//2
        for label, subset in (("first", both[:, :length]), ("last", both[:, length:])):
            sensitivity.append(dict(half=label, **projection_summary(gap, subset)))
        values = observables(both)
        diff = values[:, :length].mean(axis=1) - values[:, length:].mean(axis=1)
        for name, deltas in zip(FEATURES+["sideW"], diff.T):
            drift.append(dict(gap=gap, observable=name, first_minus_last=deltas.mean(),
                              se=deltas.std(ddof=1)/np.sqrt(len(deltas))))
    write_table("independent_validation.csv", rows)
    write_table("combined.csv", combined)
    write_table("sensitivity.csv", sensitivity)
    write_table("equilibration.csv", drift)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sampling = sub.add_parser("sample")
    sampling.add_argument("program", type=Path)
    sampling.add_argument("--replicate", action="store_true")
    sub.add_parser("analyse")
    options = parser.parse_args()
    if options.action == "sample":
        sample(options.program, options.replicate)
    else:
        analyse(DIRECTORY)
        if (DIRECTORY / "replication").is_dir():
            analyse(DIRECTORY / "replication")
            independent_validation()
