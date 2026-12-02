"""Preserve all open-arc thermalization and production slice measurements."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time

DIR=Path(os.environ.get("YM_FREE_ARC_BOUNDARY_DIR",
    Path(__file__).with_name("mixed_paired_free_arc_boundary_data")))


def path(m,n,c):
    return DIR/f"arc_m{m}_t{n}_c{c:02d}.csv.gz"


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def one(job):
        m,n,c=job;out=path(m,n,c)
        if out.exists():raise FileExistsError(out)
        result=subprocess.check_output([binary,"run",*map(str,job)])
        warm=(384 if c%4<2 else 768) if m==6 else (512 if c%4<2 else 896)
        records=192 if m==6 else 96
        if len(result.splitlines())!=1+warm//64+records:
            raise ValueError("incomplete open Wilson arc")
        tmp=out.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(result,compresslevel=5,mtime=0));tmp.replace(out)
        return job
    order=[(m,n,c) for c in (0,3,1,2,5,6,4,7,8,11,9,10)
           for m,n in ((12,24),(12,12),(6,12),(6,6))]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(one,j) for j in order]
        for i,job in enumerate(as_completed(jobs),1):
            print(f"{i}/48 {job.result()} {time.monotonic()-start:.1f}s",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("binary")
    p.add_argument("--workers",type=int,default=6,choices=range(1,7))
    args=p.parse_args();run(args.binary,args.workers)
