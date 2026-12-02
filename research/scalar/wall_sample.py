"""Full and wall-tangential Wilson plaquette correlations at matched spacings."""

import argparse
import csv
import io
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from scalar.matched_sample import CRITICAL,chain_means
from scalar.periodic_sample import interval,ratio_interval
from slabs.sample import save


ROOT=Path(__file__).resolve().parent/"walls"


def sample(program,nt,rep):
    b=nt//2
    L,T=3*b,8*b
    start=("cold","hot")[rep%2]
    seed=int(np.random.SeedSequence([28112644,nt,rep]).generate_state(1,dtype=np.uint64)[0])
    settings=[L,T,b,b,CRITICAL[nt][0],seed,start,512,16,24,4]
    run=subprocess.run([str(program),"--wall",*map(str,settings)],text=True,capture_output=True,check=True)
    rows=list(csv.DictReader(io.StringIO(run.stdout)))
    if len(rows)!=16:
        raise RuntimeError("Incomplete wall ensemble")
    for row in rows:
        row.update(nt=nt,L=L,T=T,spacing=b,step=b,beta=CRITICAL[nt][0],rep=rep,
                   start=start,seed=seed,burn=512,batch=24,stride=4)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program",type=Path)
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    if args.workers<1:
        parser.error("A positive worker count is required")
    ROOT.mkdir(exist_ok=True)
    summary=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for n in (4,6,8):
            rows=[r for run in pool.map(lambda j:sample(args.program.resolve(),n,j),range(8)) for r in run]
            save(ROOT/f"nt{n}.csv",rows)
            for lag in range(4):
                full,alias=chain_means(rows,[f"full{lag}",f"alias{lag}"]).T
                ratio,lo,hi=ratio_interval(full+alias,alias)
                a,a_lo,a_hi=interval(alias)
                summary.append(dict(nt=n,lag=lag,full=full.mean(),alias=a,
                                    alias_lo=a_lo,alias_hi=a_hi,share=ratio,share_lo=lo,share_hi=hi))
            print(f"Nt={n}, saved {len(rows)} batches",flush=True)
    save(ROOT/"summary.csv",summary)


if __name__=="__main__":
    main()
