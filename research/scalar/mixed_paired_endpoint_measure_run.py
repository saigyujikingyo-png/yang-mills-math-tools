"""Generate independent pairs of ordinary Wilson circle ensembles, resumably."""
import argparse
import gzip
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "mixed_paired_endpoint_measure_data"
# m, beta, target seed index, chain count per circle, readings, bridge depth, outer sweeps
DESIGN = {
    "cold6": (6, 2.299188, 31, 16, 384, 10, 5),
    "hot6": (6, 2.510363, 47, 16, 384, 10, 5),
    "cold12": (12, 2.510363, 59, 12, 120, 6, 6),
}


def filename(tag, copies, chain):
    return OUT / f"{tag}_t{copies}_c{chain:02d}.txt.gz"


def read(tag, copies, chain):
    m, _, _, _, count, _, _ = DESIGN[tag]
    a = np.loadtxt(filename(tag, copies, chain)).reshape(count, 2*copies, 16)
    assert np.isfinite(a).all()
    assert np.all(a[:, :, 0] == np.arange(count)[:, None])
    assert np.all(a[:, :, 1] == np.arange(2*copies))
    assert np.all(a[:, :, 2] == a[:, :1, 2]) and np.all((a[:, :, 2]>=0)&(a[:, :, 2]<m//2))
    assert np.max(np.abs(a[:, :, 3:])) <= 1 + 1e-11
    for left, right in ((5,6),(7,8),(10,13),(11,14),(12,15)):
        assert np.array_equal(np.roll(a[:, :, left], -1, axis=1), a[:, :, right])
    return a


def training(chain):
    # Each set has the same counts of hot/cold starts and of the two burn lengths.
    return (chain % 4 in (0, 3)) != bool((chain // 4) % 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--targets", nargs="+", choices=DESIGN, default=list(DESIGN))
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    jobs = [(tag, c, i) for i in range(max(DESIGN[t][3] for t in args.targets))
            for tag in args.targets for c in (2, 1) if i < DESIGN[tag][3]]

    def one(job):
        tag, copies, chain = job
        m, beta, seed, _, count, depth, stride = DESIGN[tag]
        burn = (640 if chain % 4 < 2 else 1024) if m==12 else (384 if chain%4<2 else 768)
        path = filename(tag, copies, chain)
        if not path.exists():
            command = [args.binary, m, m*copies, chain, burn, count, depth, stride, beta, seed]
            raw = subprocess.check_output(list(map(str, command)))
            if raw.count(b"\n") != 1 + count*2*copies:
                raise RuntimeError(f"incomplete output {path.name}")
            partial = path.with_suffix(".part")
            partial.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
            partial.replace(path)
        read(tag, copies, chain)
        print(path.name, flush=True)

    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(one, jobs))


if __name__ == "__main__":
    main()
