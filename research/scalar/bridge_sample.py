"""Measure lower bounds on the conditional variance in periodic Wilson bridges."""

import argparse
import csv
import io
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from scalar.matched_sample import CRITICAL, ROOT, chain_means
from slabs.sample import save


def read_center(nt):
    with (ROOT/f"nt{nt}-pilot.csv").open() as f:
        return chain_means(csv.DictReader(f), ("p", "w", "z")).mean(axis=0)


def sample(program, nt, width, rep, center, args):
    b=nt//2
    L,T=3*b,8*b
    beta=CRITICAL[nt][0]
    seed=int(np.random.SeedSequence([args.seed,nt,width,rep]).generate_state(1,dtype=np.uint64)[0])
    start=("cold","hot")[rep%2]
    settings=[L,T,b,width*b,beta,seed,start,args.burn,args.blocks,args.batch,args.stride,args.depth]
    result=subprocess.run([str(program),"--bridge",*map(str,settings),*map(str,center)],
                          text=True,capture_output=True,check=True)
    rows=list(csv.DictReader(io.StringIO(result.stdout)))
    if len(rows)!=args.blocks:
        raise RuntimeError(f"Incomplete Wilson chain {nt}, {width}, {rep}")
    for row in rows:
        row.update(nt=nt,L=L,T=T,b=b,half_width=width*b,beta=beta,rep=rep,start=start,
                   seed=seed,burn=args.burn,batch=args.batch,stride=args.stride,depth=args.depth,
                   center_p=center[0],center_w=center[1],center_z=center[2])
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program",type=Path)
    parser.add_argument("--out",type=Path,default=ROOT.parent/"bridges")
    parser.add_argument("--nt",type=int,nargs="+",default=[4,6,8],choices=[4,6,8])
    parser.add_argument("--widths",type=int,nargs="+",default=[1,2],choices=[1,2])
    parser.add_argument("--workers",type=int,default=12)
    parser.add_argument("--replicates",type=int,default=10)
    parser.add_argument("--burn",type=int,default=768)
    parser.add_argument("--blocks",type=int,default=12)
    parser.add_argument("--batch",type=int,default=24)
    parser.add_argument("--stride",type=int,default=6)
    parser.add_argument("--depth",type=int,default=8)
    parser.add_argument("--seed",type=int,default=28112639)
    args=parser.parse_args()
    if (args.workers<1 or args.replicates<4 or args.replicates%2 or args.blocks<4 or
        args.burn<0 or args.stride<1 or args.batch<1 or args.batch%args.stride or args.depth<1):
        parser.error("Check the sweep counts and the even number of independent replicates.")
    cases=[(n,w) for n in sorted(set(args.nt)) for w in sorted(set(args.widths))]
    centers={nt:read_center(nt) for nt in args.nt}
    raw={case:{} for case in cases}
    args.out.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs={pool.submit(sample,args.program.resolve(),n,w,r,centers[n],args):(n,w,r)
              for n,w in cases for r in range(args.replicates)}
        for job in as_completed(jobs):
            n,w,r=jobs[job]
            runs=raw[n,w]
            runs[r]=job.result()
            if len(runs)==args.replicates:
                rows=[row for rep in sorted(runs) for row in runs[rep]]
                save(args.out/f"nt{n}-width{w}.csv",rows)
                print(f"Nt={n}, half-width={w} physical steps, {len(rows)} batches",flush=True)


if __name__=="__main__":
    main()
