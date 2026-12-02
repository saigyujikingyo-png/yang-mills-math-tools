"""Generate the independent root snapshots and signed conditional trajectories."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time

DIR=Path(os.environ.get("YM_INTERNAL_RESPONSE_DIR",Path(__file__).with_name("mixed_paired_internal_response_data")))


def run(stage,binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def sample(job):
        r,k,h=job
        stem=f"root{r:02d}"+("_h5" if h==5 else "")
        root=DIR/f"{stem}.f64"
        if stage in ("roots","roots5"):
            if root.exists():raise FileExistsError(root)
            temp=root.with_suffix(".partial")
            msg=subprocess.check_output([binary,str(r),str(temp),str(h)])
            if temp.stat().st_size!=4*12**3*3*4*8:raise ValueError("incorrect root size")
            temp.replace(root)
            (DIR/f"{stem}.csv").write_bytes(msg)
        else:
            deep=stage=="deep"
            path=DIR/(f"deep_h{h}_r{r:02d}_c{k}.csv.gz" if deep else f"root{r:02d}_chain{k}.csv.gz")
            if path.exists():raise FileExistsError(path)
            command=[binary,"deep" if deep else "run",str(r),str(k),str(root)]
            if deep:command.append(str(h))
            msg=subprocess.check_output(command)
            if len(msg.splitlines())!=(257 if deep else 769):raise ValueError("incomplete conditional trajectory")
            tmp=path.with_suffix(".part")
            tmp.write_bytes(gzip.compress(msg,compresslevel=5,mtime=0));tmp.replace(path)
        return job
    if stage in ("roots","roots5"):
        jobs=[(r,0,5 if stage=="roots5" else 3) for r in range(12)]
    else:
        hs=(3,5) if stage=="deep" else (3,)
        jobs=[(r,k,h) for k in range(4) for r in range(12) for h in hs]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(sample,job) for job in jobs]
        for j,f in enumerate(as_completed(futures),1):
            print(f"{stage} {j}/{len(jobs)} {f.result()} {time.monotonic()-start:.1f}s",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",choices=["roots","inner","roots5","deep"]);p.add_argument("binary")
    p.add_argument("--workers",type=int,default=6,choices=range(1,7))
    a=p.parse_args();run(a.stage,a.binary,a.workers)
