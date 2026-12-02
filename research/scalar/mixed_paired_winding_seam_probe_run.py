"""Execute the 72 preregistered homogeneous and masked Wilson chains."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time


DIR=Path(os.environ.get("YM_WINDING_SEAM_PROBE_DIR",
                        Path(__file__).with_name("mixed_paired_winding_seam_probe_data")))


def chain_path(n,level,c):
    return DIR/f"n{n}_v{level}_c{c:02d}.csv.gz"


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def execute(job):
        dest=chain_path(*job)
        if dest.exists():
            raise FileExistsError(dest)
        raw=subprocess.check_output([binary,*map(str,job)])
        if len(raw.splitlines())!=193:
            raise ValueError("incomplete masked Wilson run")
        tmp=dest.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
        tmp.replace(dest)
        return job
    jobs=[(n,l,c) for l in (1,0,2) for i in range(6)
          for c in (i,i+6) for n in (12,6)]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tasks=[pool.submit(execute,job) for job in jobs]
        for i,task in enumerate(as_completed(tasks),1):
            n,l,c=task.result()
            print(f"{i}/72 period={n} level={l} chain={c} elapsed={time.monotonic()-start:.1f}s",
                  flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("binary")
    p.add_argument("--workers",type=int,default=6,choices=range(1,7))
    args=p.parse_args()
    run(args.binary,args.workers)
