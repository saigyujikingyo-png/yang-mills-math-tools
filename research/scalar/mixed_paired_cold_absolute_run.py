"""Generate the 64 independent segments of the ordinary 12^3 cold-box sewing path."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time


DIR=Path(os.environ.get("YM_COLD_ABSOLUTE_DIR",Path(__file__).with_name("mixed_paired_cold_absolute_data")))


def path(segment,replica):
    return DIR/f"p{segment}_r{replica}.txt.gz"


def config(segment,replica):
    return [13,segment/8,(segment+1)/8,256 if replica<4 else 512,1024,4,
            31407811920673+replica*204733+segment*131071,replica%2,0]


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def one(job):
        segment,replica=job
        dst=path(*job)
        if dst.exists():
            raise FileExistsError(f"existing production file {dst}")
        raw=subprocess.check_output([binary,*map(str,config(*job))])
        records=raw.splitlines()
        if len(records)!=260 or not records[-2].startswith(b"# swaps") or not records[-1].startswith(b"# elapsed"):
            raise ValueError("incomplete production segment")
        tmp=dst.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
        tmp.replace(dst)
        return segment,replica
    order=[(s,r) for s in (3,4,0,7,2,5,1,6) for r in (4,0,5,1,6,2,7,3)]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tasks=[pool.submit(one,job) for job in order]
        for i,future in enumerate(as_completed(tasks),1):
            s,r=future.result()
            print(f"{i:2d}/64 segment={s} replica={r} elapsed={time.monotonic()-start:.1f}s",flush=True)


if __name__=="__main__":
    opts=argparse.ArgumentParser()
    opts.add_argument("binary")
    opts.add_argument("--workers",type=int,default=8)
    args=opts.parse_args()
    if not 1<=args.workers<=8:raise ValueError("production supports at most eight processes")
    run(args.binary,args.workers)
