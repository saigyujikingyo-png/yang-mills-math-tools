"""Keep every anchor's two separate signed arm scores for the reflected seams."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time

DIR=Path(os.environ.get("YM_REFLECTED_SEAM_DIR",Path(__file__).with_name("mixed_paired_reflected_seams_data")))


def path(s,c,t=None):
    tag=f"diag{int(100*s):02d}" if t is None or t==s else f"joint{int(100*s):02d}_{int(100*t):02d}"
    return DIR/f"{tag}_c{c:02d}.csv.gz"


def run(binary,s,workers,aux,t=None):
    DIR.mkdir(parents=True,exist_ok=True)
    def one(c):
        p=path(s,c,t)
        if p.exists():raise FileExistsError(p)
        command=[binary,"aux" if aux else "run",str(c),str(s)]
        if t is not None and t!=s:command.append(str(t))
        out=subprocess.check_output(command)
        if len(out.splitlines())!=(65 if aux else 129):raise ValueError("short trajectory")
        tmp=p.with_suffix(".part")
        tmp.write_bytes(gzip.compress(out,compresslevel=5,mtime=0));tmp.replace(p)
        return c
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        order=(0,3,1,2,4,7,5,6,8,11,9,10)
        jobs=[pool.submit(one,c) for c in (order[:8] if aux else order)]
        for i,job in enumerate(as_completed(jobs),1):print(i,job.result(),time.monotonic()-start,flush=True)


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("binary");a.add_argument("s",type=float,choices=[0,.25,.5])
    a.add_argument("--workers",type=int,default=4,choices=range(1,7))
    a.add_argument("--aux",action="store_true")
    a.add_argument("--t",type=float,choices=[0,.25,.5,.75])
    p=a.parse_args();run(p.binary,p.s,p.workers,p.aux,p.t)
