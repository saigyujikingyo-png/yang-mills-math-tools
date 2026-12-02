"""Run the two ordinary-circle ensembles and preserve their two complete block maps per pair."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time

DIR=Path(os.environ.get("YM_SPATIAL_INFORMATION_DIR",Path(__file__).with_name("mixed_paired_spatial_information_probe_data")))
ENTRIES=5*216+3


def name(m,c):
    return DIR/f"m{m}_chain{c:02d}.f32.gz"


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def one(job):
        m,c=job;path=name(m,c)
        if path.exists():raise FileExistsError(path)
        p=subprocess.run([binary,"run",str(m),str(c)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
        nd=384 if m==6 else 256
        if len(p.stdout)!=4*nd*2*(3+2*ENTRIES):raise ValueError("incomplete block trajectory")
        tmp=path.with_suffix(".part");tmp.write_bytes(gzip.compress(p.stdout,compresslevel=3,mtime=0))
        tmp.replace(path)
        (DIR/f"m{m}_chain{c:02d}_warm.csv").write_bytes(p.stderr)
        return job
    order=(0,3,6,9,12,15,18,21,1,2,4,7,5,8,10,11,13,14,16,17,19,20,22,23)
    jobs=[(m,c) for c in order for m in (12,6)]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(one,job) for job in jobs]
        for i,f in enumerate(as_completed(futures),1):
            print(i,len(jobs),f.result(),f"{time.monotonic()-start:.1f}s",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("binary");p.add_argument("--workers",type=int,default=8,choices=range(1,9))
    a=p.parse_args();run(a.binary,a.workers)
