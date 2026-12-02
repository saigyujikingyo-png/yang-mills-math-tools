"""Periodic four-dimensional Wilson pilot for positive-time scalar differences."""

import argparse
import csv
import io
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from slabs.sample import save, split_rhat


CASES = ((4,16,2.4),(4,16,2.6),(4,24,2.6),(6,16,2.6))
ROOT = Path(__file__).resolve().parent / "periodic"


def chain(program, job, burn, blocks, batch, stride, inner):
    L,T,beta,rep,seed = job
    start = ("cold","hot")[rep%2]
    argv = ["--periodic",L,T,beta,seed,start,burn,blocks,batch,stride]
    if inner:
        argv[0] = "--multilevel"
        argv.append(inner)
    output = subprocess.run([str(program),*map(str,argv)],text=True,capture_output=True,check=True)
    rows = list(csv.DictReader(io.StringIO(output.stdout)))
    if len(rows)!=blocks:
        raise RuntimeError(f"Incomplete periodic chain {job}")
    for r in rows:
        r.update(L=L,T=T,beta=beta,rep=rep,seed=seed,start=start,burn=burn,batch=batch,stride=stride)
        if inner:
            r["inner"] = inner
    return rows


def interval(values):
    mean = values.mean()
    margin = student.ppf(.975,len(values)-1)*values.std(ddof=1)/np.sqrt(len(values))
    return mean, mean-margin, mean+margin


def ratio_interval(x,y,confidence=.95):
    """Fieller interval using independent chain means for the pair (denominator,numerator)."""
    mean_x,mean_y = x.mean(),y.mean()
    k = student.ppf((1+confidence)/2,len(x)-1)**2
    xx,xy,yy = (np.cov(x,y,ddof=1)/len(x))[[0,0,1],[0,1,1]]
    A = mean_x**2-k*xx
    half_b = k*xy-mean_x*mean_y
    C = mean_y**2-k*yy
    disc = half_b**2-A*C
    ratio = mean_y/mean_x if mean_x!=0 else np.nan
    if A<=0 or disc<0:
        return ratio,np.nan,np.nan
    return ratio,(-half_b-np.sqrt(disc))/A,(-half_b+np.sqrt(disc))/A


def summarize(rows):
    grouped = {}
    for r in rows:
        key = int(r["L"]),int(r["T"]),float(r["beta"])
        grouped.setdefault(key,{}).setdefault(int(r["rep"]),[]).append(r)
    summary = []
    for (L,T,beta),runs in sorted(grouped.items()):
        ordered = [sorted(run,key=lambda row:int(row["block"])) for _,run in sorted(runs.items())]
        for pair in ("rr","rs","ss"):
            for n in (1,2,3):
                values = [np.array([[float(r[f"d{m}{pair}"]) for r in run] for run in ordered])
                          for m in (n,n+1)]
                x,y = [a.mean(axis=1) for a in values]
                raw,lo,hi = interval(x)
                rat,rlo,rhi = ratio_interval(x,y)
                diff,dlo,dhi = interval(L**3*(.5*x-y))
                summary.append(dict(L=L,T=T,beta=beta,pair=pair,n=n,chains=len(ordered),
                                    d_n=raw,d_lo=lo,d_hi=hi,ratio=rat,ratio_lo=rlo,ratio_hi=rhi,
                                    volume_half_D_minus_next=diff,contrast_lo=dlo,contrast_hi=dhi,
                                    rhat_den=split_rhat(values[0]),rhat_num=split_rhat(values[1]),
                                    hot_minus_cold_contrast=L**3*((.5*x-y)[1::2].mean()-
                                                                  (.5*x-y)[::2].mean())))
    return summary


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program",type=Path)
    parser.add_argument("--out",type=Path,default=ROOT)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--seed",type=int,default=11282026)
    parser.add_argument("--replicates",type=int,default=8)
    parser.add_argument("--burn",type=int,default=1024)
    parser.add_argument("--blocks",type=int,default=32)
    parser.add_argument("--batch",type=int,default=96)
    parser.add_argument("--stride",type=int,default=4)
    parser.add_argument("--inner",type=int,default=0,
                        help="Conditional sweeps per measurement with spatial cuts four slices apart.")
    parser.add_argument("--primary-only",action="store_true",
                        help="Repeat the prespecified 6^3 by 16, beta=2.6 measurement.")
    args=parser.parse_args()
    if (args.replicates<4 or args.replicates%2 or args.blocks<6 or args.burn<0 or
        args.batch<1 or args.stride<1 or args.batch%args.stride or args.workers<1 or args.inner<0):
        parser.error("Use even independent replicates, at least six batches, and a stride dividing the batch.")
    jobs=[]
    for L,T,beta in (CASES[-1:] if args.primary_only else CASES):
        for rep in range(args.replicates):
            seed=int(np.random.SeedSequence([args.seed,L,T,round(beta*100),rep])
                     .generate_state(1,dtype=np.uint64)[0])
            jobs.append((L,T,beta,rep,seed))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        batches=list(pool.map(lambda job:chain(args.program.resolve(),job,args.burn,
                                               args.blocks,args.batch,args.stride,args.inner),jobs))
    rows=[r for batch in batches for r in batch]
    args.out.mkdir(parents=True,exist_ok=True)
    save(args.out/"chains.csv",rows)
    summary=summarize(rows)
    save(args.out/"summary.csv",summary)
    for r in summary:
        if r["pair"]=="ss" and r["n"] in (1,2):
            print("L={L} T={T} beta={beta:g} n={n} Dnext/D={ratio:.4f} "
                  "CI=[{ratio_lo:.4f},{ratio_hi:.4f}] "
                  "volume*(D/2-Dnext)={volume_half_D_minus_next:.8f} "
                  "CI=[{contrast_lo:.8f},{contrast_hi:.8f}]".format(**r))
