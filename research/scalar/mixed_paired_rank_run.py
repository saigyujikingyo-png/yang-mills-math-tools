"""Generate, validate and archive ordinary four-dimensional rank-probe ensembles."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from pathlib import Path
import subprocess

import numpy as np


DIR=Path(__file__).parent/"mixed_paired_rank_data"
BOXES={"coarse_small":(3,48,2.299188,1),"fine_small":(6,96,2.510363,2),
       "coarse_large":(6,48,2.299188,1)}


def settings(box,group):
    seed=7244063170709+list(BOXES).index(box)*93700193+group*290441
    return (*BOXES[box],1024 if group<8 else 2048,4096,8,seed,group%2)


def path(box,group):
    return DIR/box/f"group{group:02d}.txt.gz"


def read(box,group):
    with gzip.open(path(box,group),"rt") as handle:
        words=handle.readline().split()[1:]
        meta=dict(zip(words[::2],words[1::2],strict=True))
        fields="L N beta jump warm measured stride seed hot".split()
        if tuple(float(meta[k]) for k in fields)!=settings(box,group):
            raise ValueError("wrong ordinary rank ensemble")
        data=np.loadtxt(handle)
    if (data.shape!=(512,19) or not np.array_equal(data[:,0],np.arange(8,4097,8))
            or not np.isfinite(data).all() or np.max(np.abs(data[:,1:]))>1+1e-12):
        raise ValueError("missing or invalid rank measurement")
    return data[:,1:]


def run(binary,workers):
    def one(job):
        box,i=job
        target=path(*job)
        if not target.exists():
            raw=subprocess.check_output([binary,*map(str,settings(*job))])
            target.parent.mkdir(parents=True,exist_ok=True)
            part=target.with_suffix(".partial")
            part.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            part.replace(target)
        read(*job)
    jobs=[(box,i) for i in range(16) for box in ("fine_small","coarse_large","coarse_small")]
    seeds=[settings(box,i)[-2]+j*974359 for box,i in jobs for j in range(3)]
    assert len(set(seeds))==144
    with ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(one,job) for job in jobs]
        for k,future in enumerate(as_completed(futures),1):
            future.result()
            if k%4==0:print(f"{k}/48 independent triplets",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary",default="/tmp/ym-scalar-rank")
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    run(args.binary,args.workers)
