"""Produce an independent ensemble of single Wilson circles with tempered twist sheets."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from pathlib import Path
import subprocess

from scalar.mixed_paired_matched import COUPLINGS


HERE=Path(__file__).parent
DIR=HERE/"mixed_paired_center_temper_data"


def settings(space,time,i):
    return (space,time,COUPLINGS[space],9 if space==3 else 17,
            8192 if i<8 else 16384,24576,4,
            881090371003+4007087*space+2231057*time+188417*i,i%2,1)


def output(space,time,i):
    return DIR/f"l{space}"/f"n{time}"/f"ladder{i:02d}.txt.gz"


def sample(binary,workers):
    def one(job):
        l,n,i=job
        dst=output(l,n,i)
        if not dst.exists():
            args=[str(v) for v in settings(l,n,i)]
            raw=subprocess.check_output([binary,*args])
            records=[line for line in raw.splitlines() if line.strip() and not line.startswith(b"#")]
            if len(records)!=6144 or any(len(line.split())!=13 for line in records):
                raise ValueError(f"incomplete single-circle output for {job}")
            dst.parent.mkdir(parents=True,exist_ok=True)
            partial=dst.with_suffix(".partial")
            partial.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            partial.replace(dst)
    # Schedule long fine circles first, with short circles interleaved to balance the tail.
    jobs=[(6,12,i) for i in range(8,16)]+[(6,12,i) for i in range(8)]
    jobs+=[(6,6,i) for i in range(8,16)]+[(6,6,i) for i in range(8)]
    jobs+=[(3,n,i) for i in range(16) for n in (6,3)]
    with ThreadPoolExecutor(workers) as pool:
        tasks=[pool.submit(one,job) for job in jobs]
        for i,future in enumerate(as_completed(tasks),1):
            future.result()
            if i%4==0:
                print(f"{i}/64 complete",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary",default="/tmp/ym-center-temper")
    parser.add_argument("--workers",type=int,default=20)
    cfg=parser.parse_args()
    sample(cfg.binary,cfg.workers)
