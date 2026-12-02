"""Sample and compare transported magnetic clovers in the open Wilson midpoint."""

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

from scalar.midpoint_modes import confirmation, moments, observables, projected, write_table


DIRECTORY = Path(__file__).resolve().parent / "transported-curvature"
FEATURES = ["P", "W", "Z", "O1", "O2"]
FIELDS = FEATURES + ["left", "right", "side2", "left_right"]
SEED_KEYS = {"training": 29112655, "holdout": 29112656}
CHAINS = 24
RECORDS = 320
BURN = 512
STRIDE = 4
INNER = 8


def seed_for(batch, gap, chain):
    sequence = np.random.SeedSequence([SEED_KEYS[batch], gap, chain])
    return int(sequence.generate_state(1, dtype=np.uint64)[0])


def sample(program, workers):
    program = program.resolve()
    if not 1 <= workers <= 12:
        raise ValueError("Use between 1 and 12 workers")
    DIRECTORY.mkdir(parents=True, exist_ok=True)
    settings = dict(L=6, beta=2.299188, r=2, b=2, gaps=[2, 4], separations=[1, 2],
                    seed_keys=SEED_KEYS, starts="alternating cold/hot",
                    chains_per_batch_and_gap=CHAINS, workers=workers, records=RECORDS,
                    burn=BURN, stride=STRIDE, inner=INNER, baseline=FEATURES[:3],
                    fixed_order=FEATURES[3:], confirmation="fit training batch, test holdout batch")
    (DIRECTORY / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
    subprocess.run([str(program), "--self-test"], check=True)

    def run(job):
        batch, gap, chain = job
        seed = seed_for(batch, gap, chain)
        start = "hot" if chain % 2 else "cold"
        args = [gap, seed, start, BURN, RECORDS, STRIDE, INNER, chain]
        text = subprocess.run([str(program), *map(str, args)], capture_output=True,
                              text=True, check=True).stdout
        rows = list(csv.DictReader(io.StringIO(text)))
        if [int(r["record"]) for r in rows] != list(range(RECORDS)):
            raise RuntimeError(f"Incomplete output for {job}")
        for r in rows:
            r["seed"] = seed
        return rows

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for batch in SEED_KEYS:
            for gap in (2, 4):
                path = DIRECTORY / f"{batch}-gap{gap}.csv.gz"
                if path.exists():
                    load(batch, gap)
                    print(f"Verified existing {path.name}", flush=True)
                    continue
                partial = path.with_name(path.name + ".partial")
                with gzip.open(partial, "wt", newline="") as out:
                    writer = None
                    for rows in pool.map(run, [(batch, gap, c) for c in range(CHAINS)]):
                        if writer is None:
                            writer = csv.DictWriter(out, fieldnames=rows[0].keys())
                            writer.writeheader()
                        writer.writerows(rows)
                partial.replace(path)
                print(f"Finished {path.name}", flush=True)


def load(batch, gap):
    records = [[] for _ in range(CHAINS)]
    with gzip.open(DIRECTORY / f"{batch}-gap{gap}.csv.gz", "rt") as src:
        for row in csv.DictReader(src):
            chain = int(row["chain"])
            if not 0 <= chain < CHAINS or int(row["gap"]) != gap:
                raise ValueError("Unexpected chain geometry")
            if (int(row["record"]) != len(records[chain]) or
                    row["start"] != ("hot" if chain % 2 else "cold") or
                    int(row["seed"]) != seed_for(batch, gap, chain)):
                raise ValueError("Invalid chain metadata")
            records[chain].append([float(row[name]) for name in FIELDS])
    if not all(len(chain) == RECORDS for chain in records):
        raise ValueError("Incomplete archive")
    result = np.asarray(records)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite data")
    left, right, side2, cross = np.moveaxis(result[:, :, 5:], 2, 0)
    if (np.abs(result[:, :, :7]).max() > 1 + 1e-13 or
            np.abs(left*right-cross).max() > 3e-14 or
            np.min(side2-(left**2+right**2)/2) < -3e-14):
        raise ValueError("Inconsistent bounded probes or conditional moments")
    return result


def jackknife(data):
    estimate = projected(data)
    count = len(data)
    leaves = [projected(np.delete(data, i, axis=0)) for i in range(count)]
    pseudo = {k: np.array([count * estimate[k] - (count - 1) * row[k] for row in leaves])
              for k in estimate}
    return estimate, pseudo


def summarize(data, batch, gap):
    count = len(data)
    point, pseudo = jackknife(data)
    se = {k: v.std(ddof=1) / np.sqrt(count) for k, v in pseudo.items()}
    # Two signed, ordered orthogonal directions in each of two geometries.
    critical = student.ppf(1 - .05 / 8, count - 1)
    signs = np.array([point["sign1"], point["sign2"]])
    widths = critical * np.array([se["sign1"], se["sign2"]])
    low = np.maximum(0., np.abs(signs) - widths)
    high = np.abs(signs) + widths
    repeat = dict.fromkeys(("rep_sign1_low", "rep_sign1_high", "rep_sign2_low", "rep_sign2_high"), "")
    if batch in SEED_KEYS:
        repeat_radius = student.ppf(1-.05/16, count-1)
        for i in (1, 2):
            width = repeat_radius * se[f"sign{i}"]
            repeat[f"rep_sign{i}_low"] = signs[i-1] - width
            repeat[f"rep_sign{i}_high"] = signs[i-1] + width
    return dict(batch=batch, gap=gap, **point, **{k+"_se": v for k, v in se.items()},
                sign1_low=signs[0]-widths[0], sign1_high=signs[0]+widths[0],
                sign2_low=signs[1]-widths[1], sign2_high=signs[1]+widths[1],
                o1_frac=signs[0]**2, o2_conditional_frac=signs[1]**2,
                joint_box_lo=low@low, joint_box_hi=high@high, critical=critical, **repeat)


def group_diagnostics(data, gap):
    names = ["sign1", "sign2"]
    n = len(data)
    parts = dict(cold=data[::2], hot=data[1::2],
                 early=data[:, :data.shape[1]//2], late=data[:, data.shape[1]//2:])
    summaries, means = {}, []
    for label, subset in parts.items():
        point, pseudo = jackknife(subset)
        summaries[label] = (point, pseudo)
        means.append(dict(gap=gap, group=label, **dict(zip(FEATURES + ["target"],
                          observables(subset).mean(axis=(0, 1)))),
                          **{k: point[k] for k in names}))
    contrasts = []
    for name in names:
        cold, hot = summaries["cold"][1][name], summaries["hot"][1][name]
        early, late = summaries["early"][1][name], summaries["late"][1][name]
        variance_hot, variance_cold = hot.var(ddof=1)/len(hot), cold.var(ddof=1)/len(cold)
        vhc = variance_hot + variance_cold
        df = vhc**2 / (variance_hot**2/(len(hot)-1)+variance_cold**2/(len(cold)-1))
        for label, delta, error, degrees in (
            ("hot_minus_cold", hot.mean()-cold.mean(), np.sqrt(vhc), df),
            ("late_minus_early", (late-early).mean(), (late-early).std(ddof=1)/np.sqrt(n), n-1),
        ):
            width = student.ppf(1-.05/16, degrees) * error
            contrasts.append(dict(gap=gap, direction=name, comparison=label,
                                  difference=delta, se=error, low=delta-width, high=delta+width))
    return means, contrasts


def input_diagnostics(data, gap):
    observations = observables(data)
    by_chain = observations.mean(axis=1)
    cold, hot = by_chain[::2], by_chain[1::2]
    vh = hot.var(axis=0, ddof=1)/len(hot)
    vc = cold.var(axis=0, ddof=1)/len(cold)
    degrees = (vh+vc)**2 / (vh**2/(len(hot)-1) + vc**2/(len(cold)-1))
    half = observations.shape[1]//2
    change = observations[:, half:].mean(axis=1) - observations[:, :half].mean(axis=1)
    rows = []
    for label, delta, error, df in (
        ("hot_minus_cold", hot.mean(axis=0)-cold.mean(axis=0), np.sqrt(vh+vc), degrees),
        ("late_minus_early", change.mean(axis=0), change.std(axis=0, ddof=1)/np.sqrt(len(change)),
         np.full(change.shape[1], len(change)-1)),
    ):
        width = student.ppf(1-.05/48, df) * error
        for i, name in enumerate(FEATURES+["target"]):
            rows.append(dict(gap=gap, field=name, comparison=label, difference=delta[i],
                             se=error[i], low=delta[i]-width[i], high=delta[i]+width[i]))
    return rows


def analyse():
    estimates, holdout, groups, contrasts, inputs = [], [], [], [], []
    for gap in (2, 4):
        train, test = [load(batch, gap) for batch in SEED_KEYS]
        both = np.concatenate((train, test))
        for label, data in (("training", train), ("holdout", test), ("pooled", both)):
            estimates.append(summarize(data, label, gap))
        pooled = estimates[-1]
        estimates.append(summarize(both[:, RECORDS//2:], "pooled_last_half", gap))
        absolute, fraction, error = confirmation(train, test)
        width = student.ppf(1-.05/4, len(test)-1) * error
        holdout.append(dict(gap=gap, abs_mse_gain=absolute, training_side_variance=moments(train)[1],
                            normalized_mse_gain=fraction, se=error, low=fraction-width,
                            high=fraction+width))
        m, c = group_diagnostics(both, gap)
        groups.extend(m)
        contrasts.extend(c)
        inputs.extend(input_diagnostics(both, gap))
        print(f"Gap {gap}: pooled added {pooled['frac_added']:.8f}, "
              f"holdout {fraction:.8f} [{fraction-width:.8f}, {fraction+width:.8f}]")
    for filename, table in (("estimates.csv", estimates), ("holdout-gain.csv", holdout),
                            ("groups.csv", groups), ("group-contrasts.csv", contrasts),
                            ("input-contrasts.csv", inputs)):
        write_table(filename, table, DIRECTORY)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    command = parser.add_subparsers(dest="command", required=True)
    sampling = command.add_parser("sample")
    sampling.add_argument("program", type=Path)
    sampling.add_argument("--workers", type=int, default=12)
    command.add_parser("analyse")
    args = parser.parse_args()
    if args.command == "sample":
        sample(args.program, args.workers)
    else:
        analyse()
