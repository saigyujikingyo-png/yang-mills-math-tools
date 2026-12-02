"""Reproduce the ordinary-seam Wilson bridge pilot at matched physical widths."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t


HERE = Path(__file__).resolve().parent
DIR = HERE / "paired_survival_orbit_data"
BINARY = "/tmp/ym-weighted-orbit-strata-20261202"
ORDINARY_BINARY = "/tmp/ym-weighted-orbit-frozen-ordinary-check"


def settings(side, chain):
    warm = (512 if side == 3 else 320) * (1 + (chain >= 4))
    return [side, chain, warm, 96 if side == 3 else 24, 12, 256 if side == 3 else 1024]


def archive(side, chain, stratum=0):
    return DIR / f"l{side}_{('ordinary','axial','diagonal')[stratum]}_c{chain}.csv.gz"


def load(side, chain, stratum=0):
    path = archive(side, chain, stratum)
    content = gzip.decompress(path.read_bytes())
    text = content.splitlines()
    metadata = dict(zip(text[0].decode().split()[1::2], text[0].decode().split()[2::2]))
    cfg = settings(side, chain)
    for label, expected in zip(("side", "chain", "warm", "records", "stride", "stages"), cfg):
        if int(metadata[label]) != expected:
            raise ValueError(f"unexpected {label} in {path}")
    if int(metadata.get("stratum", 0)) != stratum:
        raise ValueError("incorrect total seam class")
    rows = np.genfromtxt(BytesIO(b"\n".join(text[1:])), delimiter=",", names=True)
    if len(rows) != cfg[3] or not np.array_equal(rows["root"], np.arange(cfg[3])):
        raise ValueError(f"incomplete roots in {path}")
    for width in ("early", "late"):
        for mirror in ("left", "right"):
            prefix = f"{width}_{mirror}_"
            a, b, measured = [rows[prefix + key] for key in ("a", "b", "loss")]
            if np.any((a < 0) | (a > 1) | (b < 0) | (b > 1)) or not np.allclose(
                (a + b - a * b) / 2, measured, rtol=1e-14, atol=1e-16
            ):
                raise ValueError("invalid switch probabilities")
    return rows


def run(job, binary):
    side, chain, stratum = job
    path = archive(side, chain, stratum)
    if not path.exists():
        options = settings(side,chain) + ([stratum] if stratum else [])
        raw = subprocess.check_output([binary, "run", *map(str, options)])
        tmp = path.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
        tmp.replace(path)
    load(side, chain, stratum)
    return f"L={side} seam={stratum} chain={chain} complete"


def readout(rows):
    columns = [rows["plaquette"]]
    for width in ("early", "late"):
        l, r = [rows[f"{width}_{mirror}_loss"] for mirror in ("left", "right")]
        columns.append((l + r) / 2)
    return np.stack(columns, axis=-1)


def positive_coordinates(rows):
    # d is one minus the nonnegative finite-update upper readout.
    e, f, l, r = [
        2*rows[f"{width}_{arm}_loss"]
        for width in ("early","late") for arm in ("left","right")
    ]
    return np.stack((l*r, 2*(e+f)-e*f, e+f-e*f), axis=-1)


def stratum_result(side, stratum):
    files = [load(side, c, stratum) for c in range(8)]
    rows = np.stack([positive_coordinates(item) for item in files])
    chains = rows.mean(axis=1)
    mean = chains.mean(axis=0)
    se = chains.std(axis=0,ddof=1)/np.sqrt(len(chains))
    mid = rows.shape[1]//2
    half_differences = rows[:,mid:].mean(axis=1)-rows[:,:mid].mean(axis=1)
    base = np.stack([readout(item).mean(axis=0) for item in files])
    even,odd=chains[::2],chains[1::2]
    return dict(coordinates=["late_product_A","early_denominator_reduction_B","early_product_deficit_C"],
                roots=int(rows.shape[0]*rows.shape[1]),mean=mean.tolist(),chain_se=se.tolist(),
                lower=np.maximum(0,mean-t.isf(.05/18,7)*se).tolist(),
                chain_means=chains.tolist(),hot_minus_cold=(odd.mean(0)-even.mean(0)).tolist(),
                hot_minus_cold_se=np.sqrt((odd.var(0,ddof=1)+even.var(0,ddof=1))/4).tolist(),
                temporal_difference=half_differences.mean(0).tolist(),
                temporal_difference_se=(half_differences.std(0,ddof=1)/np.sqrt(8)).tolist(),
                plaquette_and_deficits_mean=base.mean(0).tolist(),
                plaquette_and_deficits_se=(base.std(0,ddof=1)/np.sqrt(8)).tolist(),
                raw_sha256={archive(side,c,stratum).name:sha256(archive(side,c,stratum).read_bytes()).hexdigest() for c in range(8)})


def bounds(intervals):
    corners=[]
    for axial, diagonal in product((0,1),repeat=2):
        weights=np.array((3,8*axial,5*diagonal),dtype=float)
        a,b,c=np.average(intervals,axis=0,weights=weights)
        corners.append(dict(axial=axial, diagonal=diagonal, M_upper=4-b, M_over_four_upper=(4-b)/4,
                            posterior_mismatch_direct_lower=.5*a/(4-b),
                            posterior_mismatch_inherited_lower=.5*(c/(4-b))**2))
    direct=min(row["posterior_mismatch_direct_lower"] for row in corners)
    inherited=min(row["posterior_mismatch_inherited_lower"] for row in corners)
    loss=1.5*max(direct,inherited)
    return dict(corners=corners, second_mismatch_direct_lower=direct, second_mismatch_inherited_lower=inherited,
                second_relative_loss_lower=loss, second_retention_interval=[.25,1-loss],
                first_mass_interval=[.25,max(row["M_over_four_upper"] for row in corners)])


def combined(side):
    results=[stratum_result(side,j) for j in range(3)]
    lower=np.array([part["lower"] for part in results])
    ordinary_only=lower.copy()
    ordinary_only[1:]=0.
    return dict(side=side, beta=2.299188 if side==3 else 2.510363,
                ordinary_axial_diagonal=results, working=bounds(lower), only_ordinary_working=bounds(ordinary_only))


def summarize(side):
    values = np.stack([readout(load(side, chain)) for chain in range(8)])
    chains = values.mean(axis=1)
    mean, se = chains.mean(axis=0), chains.std(axis=0, ddof=1) / np.sqrt(len(chains))
    mid = values.shape[1] // 2
    halves = values[:, mid:].mean(axis=1) - values[:, :mid].mean(axis=1)
    # Primary comparison uses the two early-arm coordinates, one per spacing.
    ordinary_lower = max(0., float(mean[1] - t.isf(.025, 7) * se[1]))
    p = (3 / 16) * ordinary_lower
    inherited = .5 * (p / (2 - 3 * p)) ** 2
    return dict(side=side, columns=["plaquette", "early_deficit_over_two", "late_deficit_over_two"],
                mean=mean.tolist(), chain_se=se.tolist(), chain_means=chains.tolist(),
                signed_hot_minus_cold=(chains[1::2].mean(axis=0)-chains[::2].mean(axis=0)).tolist(),
                signed_second_minus_first_half=halves.mean(axis=0).tolist(),
                half_difference_se=(halves.std(axis=0, ddof=1)/np.sqrt(8)).tolist(),
                ordinary_early_working_lower=ordinary_lower, original_first_mismatch_lower=p,
                original_second_mismatch_lower=inherited, second_relative_loss_lower=1.5*inherited,
                second_retention_upper=1-1.5*inherited,
                source_sha256=sha256(gzip.decompress((DIR/"ordinary_source.cpp.gz").read_bytes())).hexdigest(),
                raw_sha256={archive(side,c).name:sha256(archive(side,c).read_bytes()).hexdigest() for c in range(8)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "analyze","combine"))
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--side", type=int, choices=(3,6), nargs="+", default=(3,6))
    parser.add_argument("--stratum", type=int, choices=(0,1,2), nargs="+", default=(0,1,2))
    parser.add_argument("--binary", default=BINARY)
    parser.add_argument("--ordinary-binary", default=ORDINARY_BINARY)
    args = parser.parse_args()
    if args.mode == "run":
        DIR.mkdir(exist_ok=True)
        # Alternate spacings so the fine runs start immediately.
        jobs = [(side,c,k) for c in range(8) for k in args.stratum for side in args.side]
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            for message in executor.map(lambda job:run(job,args.binary if job[2] else args.ordinary_binary), jobs):
                print(message, flush=True)
    elif args.mode=="analyze":
        reports = [summarize(side) for side in args.side]
        (DIR/"results.json").write_text(json.dumps(reports, indent=2, allow_nan=False)+"\n")
        for report in reports:
            print(report["side"], report["mean"], report["second_retention_upper"])
    else:
        reports=[combined(side) for side in args.side]
        (DIR/"strata.json").write_text(json.dumps(reports,indent=2,allow_nan=False)+"\n")
        for r in reports:
            print(r["side"],r["working"]["second_relative_loss_lower"],r["working"]["first_mass_interval"])
