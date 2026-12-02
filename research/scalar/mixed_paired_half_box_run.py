"""One sewn pair and three single circles in the same expanded SU(2) spatial box."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from pathlib import Path
import subprocess

import numpy as np

from scalar.mixed_paired_center_replication import read_ladder
from scalar.mixed_wilson_measure import load_chain


HERE=Path(__file__).parent
DIR=HERE/"mixed_paired_half_box_data"
BETA=2.299188
SIZES=(3,6,12)


def settings(kind,time,i):
    seed=4192703821007+epoch(kind)*10300317+time*702997+i*203977
    if kind=="pair":
        if time!=3:
            raise ValueError("the archived ordinary six-step ensemble is reused")
        return (41,4096 if i<8 else 8192,12288,4,seed,i%2,6,time,BETA)
    return (6,time,BETA,17,8192 if i<8 else 16384,24576,4,seed,i%2,1)


def epoch(kind):
    return {"pair":0,"circle":1}[kind]


def file(kind,time,i):
    return DIR/f"{kind}{time}"/f"ladder{i:02d}.txt.gz"


def read(kind,time,i):
    path=file(kind,time,i)
    schema=settings(kind,time,i)
    if kind=="circle":
        return read_ladder(path,schema)
    raw=load_chain(path)
    fields=("K","warm","measured","stride","seed","hot","L","T","beta")
    if tuple(float(raw["meta"][k]) for k in fields)!=schema or raw["meta"].get("sewn")!="1":
        raise ValueError("incorrect ordinary pair geometry")
    if raw["score"].shape!=(schema[2]//schema[3],schema[0]) or not np.isfinite(raw["score"]).all():
        raise ValueError("incomplete ordinary sewing history")
    raw["batch"]="a" if i<8 else "b"
    return raw


def run(pair,circle,workers):
    def one(job):
        kind,t,i=job
        dst=file(*job)
        if not dst.exists():
            exe=pair if kind=="pair" else circle
            raw=subprocess.check_output([exe,*map(str,settings(*job))])
            dst.parent.mkdir(parents=True,exist_ok=True)
            part=dst.with_suffix(".partial")
            part.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            part.replace(dst)
        read(*job)
    # Long single circles and new pairs dominate runtime.
    order=list(range(8,16))+list(range(8))
    jobs=[("circle",12,i) for i in order]+[("pair",3,i) for i in order]
    jobs+=[("circle",t,i) for i in order for t in (6,3)]
    with ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(one,job) for job in jobs]
        for count,future in enumerate(as_completed(futures),1):
            future.result()
            if count%4==0:
                print(f"{count}/64 complete",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pair",default="/tmp/ym-matched-sewn-20261129")
    p.add_argument("--circle",default="/tmp/ym-center-temper")
    p.add_argument("--workers",type=int,default=20)
    args=p.parse_args()
    run(args.pair,args.circle,args.workers)
