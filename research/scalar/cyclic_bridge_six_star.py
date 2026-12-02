"""Simulate and analyze the registered four-block Wilson C6 star experiment."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t

from .paired_survival_joint_coverage import product_bounds

HERE = Path(__file__).resolve().parent
DATA = HERE / "cyclic_bridge_six_star_data"
SOURCES = ("scalar/cyclic_bridge_six_star.cpp", "scalar/cyclic_bridge_six_star_design.md",
           "scalar/paired_survival_orbit.cpp", "scalar/mixed_slice_measure.cpp", "slabs/heatbath.cpp")
NAMES = ("mean_overlap", "four_overlap_loss", "four_character1_loss", "four_character2_loss",
         "four_character3_loss")
TAIL = .05/40
FLAGS = ("-std=c++17", "-O3", "-march=native")


def archive(seam, chain):
    return DATA / f"seam{seam}_chain{chain}.csv.gz"


def load_chain(seam, chain):
    path = archive(seam, chain)
    with gzip.open(path, "rt") as source:
        fields = source.readline().split()[1:]
        meta = dict(zip(fields[::2], fields[1::2]))
        expected = dict(side=6, period=16, width=4, seam=seam, chain=chain,
                        seed=8506413093811+22390663*seam+802381*chain,
                        warm=512*(1+(chain >= 4)), stride=12, records=12, stages=128)
        assert all(int(meta[key]) == value for key, value in expected.items())
        assert float(meta["beta"]) == 2.299188
        rows = list(csv.DictReader(source))
    assert [int(row["root"]) for row in rows] == list(range(12))
    logs = np.empty((12, 4, 6))
    plaq = np.empty(12)
    for j, row in enumerate(rows):
        assert int(row["origin"]) in range(16) and abs(int(row["twist"])) == seam
        plaq[j] = float(row["plaquette"])
        for i in range(4):
            assert int(row[f"shift{i}"]) in range(6)
            logs[j, i] = [float(row[f"w{i}_{g}"]) for g in range(6)]
    assert np.isfinite(logs).all() and np.isfinite(plaq).all()
    return logs, plaq


def accumulate_loss(loss):
    total = np.zeros(len(loss))
    for piece in loss.T:
        total += (1-total)*piece
    return total


def scores(logs):
    prob = np.exp(logs-logs.max(axis=2, keepdims=True))
    prob /= prob.sum(axis=2, keepdims=True)
    overlaps = []
    for d in (1, 2, 3):
        q = np.roll(prob, -d, axis=2)
        low, high = np.minimum(prob, q), np.maximum(prob, q)
        ratio = np.divide(low, high, out=np.zeros_like(low), where=high > 0)
        overlaps.append((low/(1+ratio)).sum(axis=2))
    c = np.min(overlaps, axis=0)
    measures = [c.mean(axis=1), accumulate_loss(c)]
    # Compute 1-r via (1-r*r)/(1+r), retaining tiny losses near a point mass.
    powers = np.array([1+0j,.5+.5j*np.sqrt(3),-.5+.5j*np.sqrt(3),-1+0j,
                       -.5-.5j*np.sqrt(3),.5-.5j*np.sqrt(3)])
    chord = (0, 1, 3, 4, 3, 1)
    for ell in (1, 2, 3):
        r = np.abs((prob*powers[ell*np.arange(6)%6]).sum(axis=2))
        square_loss = sum(chord[(ell*(g-h))%6]*prob[:,:,g]*prob[:,:,h]
                          for g in range(6) for h in range(g))
        measures.append(accumulate_loss(np.clip(square_loss/(1+r), 0, 1)))
    return np.column_stack(measures)


def run_one(binary, seam, chain):
    path = archive(seam, chain)
    if not path.is_file():
        # A unique temporary folder allows concurrent or interrupted reruns.
        with TemporaryDirectory(prefix=f".seam{seam}_chain{chain}_", dir=DATA) as folder:
            raw = Path(folder)/"running.csv"
            with raw.open("wb") as output:
                subprocess.run([binary, "run", str(seam), str(chain)], check=True, stdout=output)
            zipped = Path(folder)/"result.csv.gz"
            zipped.write_bytes(gzip.compress(raw.read_bytes(), mtime=0))
            zipped.replace(path)
    load_chain(seam, chain)
    return path.name


def run(workers):
    DATA.mkdir(exist_ok=True)
    root = HERE.parent
    with TemporaryDirectory(prefix="ym-six-star-") as folder:
        binary = Path(folder)/"cyclic_bridge_six_star"
        subprocess.run(["g++", *FLAGS, root/SOURCES[0], "-o", binary], check=True)
        geometry, reverse = map(float, subprocess.check_output([binary, "check"], text=True).split())
        manifest = dict(source_sha256={p: sha256((root/p).read_bytes()).hexdigest() for p in SOURCES},
                        compiler=subprocess.check_output(["g++","--version"],text=True).splitlines()[0],
                        flags=FLAGS, binary_sha256=sha256(binary.read_bytes()).hexdigest(),
                        geometry_max_abs=geometry, reverse_path_max_abs=reverse)
        frozen = DATA/"provenance.json"
        payload = json.dumps(manifest, indent=2)+"\n"
        if frozen.exists():
            assert frozen.read_text()==payload, "Production source or binary differs from archived build"
        else:
            frozen.write_text(payload)
        print("geometry", geometry, "reverse", reverse, flush=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(run_one, binary, seam, chain) for chain in range(8) for seam in range(4)]
            for future in as_completed(jobs):
                print(future.result(), flush=True)


def diagnostic(a, b):
    spread = np.sqrt(a.var(axis=0, ddof=1)/len(a) + b.var(axis=0, ddof=1)/len(b))
    return ((a.mean(axis=0)-b.mean(axis=0))/spread).tolist()


def stratum(seam):
    data = []
    for chain in range(8):
        logs, plaq = load_chain(seam, chain)
        data.append(np.column_stack((scores(logs),plaq)))
    data = np.stack(data)
    chains = data.mean(axis=1)
    x = chains[:,:len(NAMES)]
    lower = product_bounds(x, TAIL)
    critical = brentq(lambda value:t.sf(value,7)-TAIL, 0.,20.,xtol=1e-14)
    student = x.mean(axis=0)-critical*x.std(axis=0,ddof=1)/np.sqrt(8)
    halves = data[:,6:].mean(axis=1)-data[:,:6].mean(axis=1)
    return dict(seam=seam, roots=96, chains=chains.tolist(),
                product=lower.tolist(), student=student.tolist(), working=np.maximum(lower,student).tolist(),
                hot_cold_se=diagnostic(chains[1::2],chains[::2]),
                long_short_warmup_se=diagnostic(chains[4:],chains[:4]),
                second_first_half_se=(halves.mean(axis=0)*np.sqrt(8)/halves.std(axis=0,ddof=1)).tolist(),
                raw_sha256={archive(seam,c).name:sha256(archive(seam,c).read_bytes()).hexdigest()
                            for c in range(8)})


def analyze():
    parts = [stratum(seam) for seam in range(4)]
    result = dict(names=NAMES, tail=TAIL, strata=parts)
    for method in ("product", "working"):
        bounds = np.array([part[method] for part in parts])
        corners = list(product((0,1),repeat=3))
        mixed = []
        for r1,r2,r3 in corners:
            weights = np.array([1,2*r1,2*r2,r3])
            mixed.append(weights @ bounds/weights.sum())
        index = np.argmin(mixed, axis=0)
        result[method] = np.min(mixed,axis=0).tolist()
        result[method+"_worst_r"] = [corners[i] for i in index]
    (DATA/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("product",result["product"],"working",result["working"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run","analyze"))
    parser.add_argument("--workers",type=int,default=16)
    args=parser.parse_args()
    if args.mode=="run":
        run(args.workers)
    else:
        analyze()
