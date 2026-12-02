"""Independent-chain inference for physical Wilson bridge covariance forms."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import t as student

from scalar.matched_analysis import batch_array
from scalar.matched_sample import PAIRS, chain_means
from scalar.periodic_sample import ratio_interval
from slabs.sample import save, split_rhat


ROOT=Path(__file__).resolve().parent/"bridges"
TARGET=.25


def matrix(entries):
    a,b,c,d,e,f=np.asarray(entries).T
    return np.array([[a,b,c],[b,d,e],[c,e,f]]).T


def check_form(b,s,tests,level=.95,target=TARGET):
    """Simultaneous entrywise t intervals imply this lower eigenvalue margin."""
    n=len(b)
    diff=b-target*s
    scale=np.sqrt(np.diag(matrix(s.mean(axis=0))))
    norm=np.outer(scale,scale)
    if n<2 or np.min(scale)<=0:
        raise ValueError("Independent chains with positive marginal second moments required")
    width=student.ppf(1-(1-level)/(2*tests),n-1)*diff.std(axis=0,ddof=1)/np.sqrt(n)
    avg=matrix(diff.mean(axis=0))/norm
    err=matrix(width)/norm
    # Any symmetric error matrix bounded entrywise by err has operator norm
    # at most the Perron eigenvalue of the symmetric nonnegative matrix err.
    return float(eigvalsh(avg)[0]-eigvalsh(err)[-1])


def analyze(path,cases):
    with path.open() as f:
        rows=list(csv.DictReader(f))
    first=rows[0]
    meta={k:int(first[k]) for k in ("nt","L","T","b","half_width","depth")}
    s=chain_means(rows,["s"+p for p in PAIRS])
    details=[]
    for label in ("b1","bm"):
        b=chain_means(rows,[label+p for p in PAIRS])
        for i,name in ((0,"P"),(3,"W"),(5,"Z")):
            value,lo,hi=ratio_interval(s[:,i],b[:,i])
            details.append(dict(**meta,inner=(1 if label=="b1" else meta["depth"]),probe=name,
                                ratio=value,lo=lo,hi=hi,
                                hot_ratio=b[1::2,i].mean()/s[1::2,i].mean(),
                                cold_ratio=b[::2,i].mean()/s[::2,i].mean(),
                                rhat_s=split_rhat(batch_array(rows,"s"+PAIRS[i])),
                                rhat_b=split_rhat(batch_array(rows,label+PAIRS[i]))))
    full=chain_means(rows,["bm"+p for p in PAIRS])
    eigen=eigvalsh(matrix(full.mean(axis=0)),matrix(s.mean(axis=0)))
    form=dict(**meta,runs=len(s),batches=len(rows),target=TARGET,
              minimum=eigen[0],middle=eigen[1],maximum=eigen[2],
              per_geometry_margin=check_form(full,s,6),joint_margin=check_form(full,s,6*cases))
    return details,form


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=ROOT)
    args=parser.parse_args()
    paths=sorted(args.source.glob("nt*-width*.csv"))
    if not paths:
        parser.error("No raw Wilson bridge chains found")
    scalar,forms=[],[]
    for path in paths:
        details,form=analyze(path,len(paths))
        scalar.extend(details)
        forms.append(form)
        w=next(r for r in details if r["probe"]=="W" and r["inner"]==r["depth"])
        print(f'{path.stem} W {w["ratio"]:.4f} [{w["lo"]:.4f}, {w["hi"]:.4f}]'
              f'   min {form["minimum"]:.4f}   simultaneous margin {form["joint_margin"]:.4f}')
    save(args.source/"ratios.csv",scalar)
    save(args.source/"forms.csv",forms)


if __name__=="__main__":
    main()
