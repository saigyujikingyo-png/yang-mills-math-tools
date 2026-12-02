"""Run and analyze the four-block C3 orbit experiment from its frozen study design."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import expit
from scipy.stats import t

from .paired_survival_joint_coverage import product_bounds

HERE = Path(__file__).resolve().parent
DATA = HERE / "cyclic_bridge_barker_data"
BINARY = "/tmp/ym-cyclic-barker-20261202"
FLAGS = ["-std=c++17", "-O3", "-march=native"]


def archive(side, seam, chain):
    return DATA / f"l{side}_seam{seam}_chain{chain}.csv.gz"


def read(side, seam, chain):
    lines = gzip.decompress(archive(side, seam, chain).read_bytes()).splitlines()
    header = lines[0].decode().split()[1:]
    meta = dict(zip(header[::2], header[1::2]))
    records = 40 if side == 3 else 20
    expected = dict(side=side, period=8*side//3, width=2*side//3, chain=chain, seam=seam,
                    warm=(384 if side == 3 else 512)*(1+(chain>=6)), records=records,
                    stages=128 if side == 3 else 512,
                    seed=6075289094623+2524589*side+329267*chain+52957001*seam)
    assert all(int(meta[k]) == v for k, v in expected.items())
    assert float(meta["beta"]) == (2.299188 if side == 3 else 2.510363)
    table = np.genfromtxt(BytesIO(b"\n".join(lines[1:])), names=True, delimiter=",")
    assert np.array_equal(table["root"], np.arange(records))
    assert np.all(np.abs(table["twist"]) == seam)
    assert np.all((table["origin"] >= 0) & (table["origin"] < expected["period"]))
    for i in range(4):
        assert np.isin(table[f"shift{i}"], (0,1,2)).all() and np.isin(table[f"dir{i}"], (-1,1)).all()
    work = np.array([table[f"w{i}"] for i in range(4)]).T
    assert np.isfinite(work).all()
    acceptance = expit(work)
    # expit(-work) computes 1-A without cancellation near one.
    loss = -np.expm1(np.log(expit(-work)).sum(1))
    fourier_loss = 1 - np.maximum(0., 1-1.2*acceptance).prod(1)
    return np.column_stack((acceptance.mean(1), loss, fourier_loss, table["plaquette"]))


def run_one(job):
    side, seam, chain = job
    path = archive(*job)
    if not path.exists():
        content = subprocess.check_output([BINARY, "run", *map(str, job)])
        partial = path.with_suffix(".partial")
        partial.write_bytes(gzip.compress(content, mtime=0))
        partial.replace(path)
    read(side, seam, chain)
    return path.name


def run(workers):
    DATA.mkdir(exist_ok=True)
    subprocess.run(["g++", *FLAGS, str(HERE / "cyclic_bridge_barker.cpp"), "-o", BINARY], check=True)
    error = float(subprocess.check_output([BINARY, "check"]))
    sources = [HERE / name for name in ("cyclic_bridge_barker.cpp", "cyclic_bridge_barker_design.md",
               "paired_survival_orbit.cpp", "mixed_slice_measure.cpp")]
    sources.append(HERE.parent / "slabs/heatbath.cpp")
    manifest = dict(source_sha256={str(p.relative_to(HERE.parent)): sha256(p.read_bytes()).hexdigest()
                                  for p in sources}, compiler=subprocess.check_output(["g++","--version"],
                                  text=True).splitlines()[0], flags=FLAGS, geometry_error=error,
                    binary_sha256=sha256(Path(BINARY).read_bytes()).hexdigest())
    frozen = DATA / "provenance.json"
    if frozen.exists():
        assert json.loads(frozen.read_text()) == manifest
    else:
        frozen.write_text(json.dumps(manifest, indent=2) + "\n")
    jobs = [(side, seam, c) for c in range(12) for seam in (0, 1) for side in (6,3)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for name in pool.map(run_one, jobs):
            print(name, flush=True)


def diagnostic(first, second):
    difference = first.mean(0)-second.mean(0)
    se = np.sqrt(first.var(0, ddof=1)/len(first) + second.var(0, ddof=1)/len(second))
    return (difference/se).tolist()


def stratum(side, seam):
    data = np.stack([read(side, seam, chain) for chain in range(12)])
    chains = data.mean(1)
    middle = data.shape[1]//2
    differences = data[:, middle:].mean(1) - data[:, :middle].mean(1)
    tail = .05/24
    product = product_bounds(chains[:, :3], tail)
    student = chains.mean(0)[:3] - t.isf(tail, 11)*chains.std(0, ddof=1)[:3]/np.sqrt(12)
    return dict(chains=chains.tolist(), roots=data.shape[0]*data.shape[1],
                product=product.tolist(), working=np.maximum(product, student).tolist(),
                hot_cold_se=diagnostic(chains[1::2], chains[::2]),
                long_short_warmup_se=diagnostic(chains[6:], chains[:6]),
                second_first_half_se=(differences.mean(0)*np.sqrt(12)/differences.std(0, ddof=1)).tolist(),
                raw_sha256={archive(side,seam,c).name:sha256(archive(side,seam,c).read_bytes()).hexdigest()
                            for c in range(12)})


def analyze():
    result = []
    for side in (3,6):
        parts = [stratum(side,seam) for seam in (0,1)]
        entry = dict(side=side, strata=parts)
        for method in ("product", "working"):
            ordinary, axial = (np.array(p[method]) for p in parts)
            # Each measured payoff is averaged over the true (1,2R) seam law.
            entry[method] = np.minimum(ordinary, (ordinary+2*axial)/3).tolist()
        result.append(entry)
        print(side, entry["product"], entry["working"])
    (DATA/"results.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "analyze"))
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()
    if args.mode == "run":
        run(args.workers)
    else:
        analyze()
