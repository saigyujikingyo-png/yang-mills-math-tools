"""Run and summarize Wilson bridge readouts for three equal-width merges."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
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
DATA = HERE / "paired_survival_equal_third_data"
BINARY = "/tmp/ym-equal-third-20261202"
NAMES = ("ordinary", "axial", "diagonal")
FROZEN = {
    "scalar/paired_survival_orbit.cpp": "70feaf0e493fe4836b0ecd4dc2bc506d54257a004be3528f8c513152e355bd97",
    "scalar/paired_survival_orbit.py": "c4ada310c93430f194f3e8fc3f6c4c3d42853b2a734c057886ea7a0294c4fd7c",
    "scalar/paired_survival_orbit_data/strata.json": "28a69045e6ae9e9ea58c20c06c06e4cfb1ff00b389cce75c74aa92f9722c6cbf",
    "scalar/mixed_slice_measure.cpp": "25ee8fe940eeafa9059f0121209a597289783c9d175c9cb58b301af4797e1859",
    "slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def settings(side, chain):
    warm = (512 if side == 3 else 480) * (1 + (chain >= 8))
    return [side, chain, warm, 48 if side == 3 else 16, 12, 256 if side == 3 else 1024]


def archive(side, chain, seam):
    return DATA / f"l{side}_{NAMES[seam]}_c{chain}.csv.gz"


def load(side, chain, seam):
    path = archive(side, chain, seam)
    lines = gzip.decompress(path.read_bytes()).splitlines()
    header = lines[0].decode().split()[1:]
    meta = dict(zip(header[::2], header[1::2]))
    unit = side // 3
    expected = dict(zip(("side", "chain", "warm", "records", "stride", "stages"), settings(side, chain)))
    expected.update(N=16*unit, early=3*unit, late=7*unit, middle=2*unit, stratum=seam, hot=chain%2,
                    seed=1406324731909+1847549*side+376127*chain+148917121*seam)
    if any(int(meta[key]) != value for key, value in expected.items()):
        raise ValueError(f"mismatched header in {path}")
    if float(meta["beta"]) != (2.299188 if side == 3 else 2.510363):
        raise ValueError(f"mismatched coupling in {path}")
    rows = np.genfromtxt(BytesIO(b"\n".join(lines[1:])), names=True, delimiter=",")
    if not np.array_equal(rows["root"], np.arange(expected["records"])):
        raise ValueError(f"incomplete set of roots in {path}")
    for width in ("early", "late"):
        for arm in ("left", "right"):
            prefix = f"{width}_{arm}_"
            a, b, readout = (rows[prefix + col] for col in ("a", "b", "loss"))
            if not ((a >= 0) & (a <= 1) & (b >= 0) & (b <= 1)).all():
                raise ValueError(f"invalid acceptance in {path}")
            np.testing.assert_allclose((a+b-a*b)/2, readout, rtol=1e-14, atol=1e-16)
    return rows


def freeze():
    sources = {name: digest(HERE.parent / name) for name in FROZEN}
    if sources != FROZEN:
        raise ValueError("historical source or result fingerprints changed")
    for name in ("paired_survival_equal_third.cpp", "paired_survival_equal_third_design.md"):
        sources["scalar/" + name] = digest(HERE / name)
    flags = ["-O3", "-march=native", "-std=c++17"]
    subprocess.run(["g++", *flags, str(HERE / "paired_survival_equal_third.cpp"), "-o", BINARY], check=True)
    error = float(subprocess.check_output([BINARY, "check"], text=True))
    original_data = HERE / "paired_survival_orbit_data"
    provenance = dict(
        source_sha256=sources, old_archive_sha256={f.name: digest(f) for f in sorted(original_data.iterdir()) if f.is_file()},
        build_flags=flags, compiler=subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
        binary_sha256=digest(Path(BINARY)), action_max_absolute_error=error,
        chain_seed="1406324731909+1847549*side+376127*chain+148917121*seam",
        inner_seed_offset=19173441, labels_seed_offset=54417791,
    )
    dest = DATA / "provenance.json"
    if dest.exists():
        if json.loads(dest.read_text()) != provenance:
            raise ValueError("existing production provenance does not match this build")
    else:
        write_json(dest, provenance)


def produce(job):
    side, chain, seam = job
    file = archive(*job)
    if not file.exists():
        output = subprocess.check_output([BINARY, "run", *map(str, settings(side, chain)), str(seam)])
        temp = file.with_suffix(".partial")
        temp.write_bytes(gzip.compress(output, compresslevel=6, mtime=0))
        temp.replace(file)
    load(*job)
    return file.name


def run(workers):
    DATA.mkdir(exist_ok=True)
    freeze()
    jobs = [(side, chain, seam) for chain in range(16) for seam in range(3) for side in (6, 3)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for completed in as_completed([pool.submit(produce, job) for job in jobs]):
            print(completed.result(), flush=True)


def coordinates(rows):
    e, f, left, right = (2 * rows[f"{width}_{arm}_loss"]
                         for width in ("early", "late") for arm in ("left", "right"))
    return np.stack((left*right, 2*(e+f)-e*f, rows["plaquette"]), axis=-1)


def difference(first, second):
    return dict(mean=(first.mean(0)-second.mean(0)).tolist(),
                se=np.sqrt(first.var(0, ddof=1)/len(first) + second.var(0, ddof=1)/len(second)).tolist())


def summarize_stratum(side, seam):
    rows = np.stack([coordinates(load(side, c, seam)) for c in range(16)])
    chains = rows.mean(axis=1)
    overall, se = chains.mean(axis=0), chains.std(axis=0, ddof=1)/4
    nonnegative = chains[:, :2]
    q = .05/24
    geometric = np.zeros(2)
    positive = (nonnegative > 0).all(axis=0)
    geometric[positive] = np.exp((np.log(q)+np.log(nonnegative[:, positive]).sum(0))/16)
    student = np.maximum(0, overall[:2] - t.isf(q, 15)*se[:2])
    mid = rows.shape[1]//2
    splits = rows[:, mid:].mean(axis=1) - rows[:, :mid].mean(axis=1)
    return dict(stratum=NAMES[seam], roots=int(rows.shape[0]*rows.shape[1]),
                columns=["late_A", "early_B", "plaquette"], mean=overall.tolist(), chain_se=se.tolist(),
                whole_chain_means=chains.tolist(), product_lower=geometric.tolist(), student_lower=student.tolist(),
                working_lower=np.maximum(geometric, student).tolist(),
                diagnostics=dict(hot_minus_cold=difference(chains[1::2], chains[::2]),
                                 long_minus_short_warmup=difference(chains[8:], chains[:8]),
                                 second_minus_first_half=dict(mean=splits.mean(0).tolist(),
                                                              se=(splits.std(0, ddof=1)/4).tolist())),
                raw_sha256={archive(side, c, seam).name: digest(archive(side, c, seam)) for c in range(16)})


def certificate(lowers):
    corners = []
    for axial, diagonal in product((0, 1), repeat=2):
        late, early = np.average(lowers, weights=(3, 8*axial, 5*diagonal), axis=0)
        corners.append(dict(axial=axial, diagonal=diagonal, late_A_lower=late, early_B_lower=early))
    # Minimize the two affine-fractional coordinates separately before using the
    # nonlinear inequality. Their minimizing seam mixtures need not coincide.
    z = min(row["late_A_lower"] for row in corners)
    b = min(row["early_B_lower"] for row in corners)
    h1 = 1-b/4
    p1 = .5*(b/(3*(4-b)))**2
    h2 = h1*(1-1.5*p1)
    s = np.sqrt(z)
    simple = 3*z*z/(64*h1*(2-s)**2)
    improved = z*z*(2+s)/(64*h2*(2-s))
    return dict(seam_corners=corners, late_z_lower=z, early_B_lower=b, h1_upper=h1,
                second_mismatch_lower=p1, h2_upper=h2, baseline_third_loss_lower=simple,
                denominator_only_third_loss_lower=simple*h1/h2,
                third_relative_loss_lower=improved, third_relative_retention_interval=[.25, 1-improved])


def analyze():
    reports = []
    for side in (3, 6):
        strata = [summarize_stratum(side, seam) for seam in range(3)]
        report = dict(side=side, period=16*side//3, cuts=[x*side//3 for x in (1,3,5,7)], strata=strata)
        for key in ("product", "working"):
            lows = np.array([s[key+"_lower"] for s in strata])
            report[key] = certificate(lows)
            lows[1:] = 0
            report["ordinary_only_"+key] = certificate(lows)
        reports.append(report)
        print(side, report["product"]["third_relative_loss_lower"],
              report["working"]["third_relative_loss_lower"], report["working"]["h2_upper"])
    write_json(DATA / "results.json", reports)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("mode", choices=["run", "analyze"])
    args.add_argument("--workers", type=int, default=18)
    opts = args.parse_args()
    if opts.mode == "run":
        run(opts.workers)
    else:
        analyze()
