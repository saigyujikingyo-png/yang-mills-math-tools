"""Independent one-direction lower bound on the full open-slab covariance norm."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.stats import t

from scalar.open_gram_analysis import read_tables
from scalar.open_gram_sample import ROOT
from scalar.slab_partition_joint import load_group, window_jackknife
from slabs.sample import save


def partition_holdout(directory):
    paths=sorted(directory.glob("holdout-*.npz"))
    if len(paths)!=16:
        raise ValueError(f"The preselected batch requires all 16 histories, found {len(paths)}")
    beta,data=load_group(directory,"holdout")
    result=[window_jackknife(data[s],beta) for s in (4,6,8)]
    coeff=np.array([1.,-2.,1.])
    variances=np.array([record[2] for record in result])*coeff[:,None]**2
    var=variances.sum()
    df=var**2/(variances**2).sum()*15
    return coeff@np.array([record[1] for record in result]), np.sqrt(var), df


def check(name,root,partition):
    logj,sj,dj=partition
    d=read_tables(root)
    v,p=d[4,1,1]
    w,q=d[4,1,2]
    n=len(p)
    def log_moment(a,b):
        return np.log(b[...,6]+(a[...,1]-b[...,1])**2)-np.log(a[...,6])
    raw=log_moment(v,w)
    deletes=log_moment((n*v-p)/(n-1),(n*w-q)/(n-1))
    pseudo=n*raw-(n-1)*deletes
    probese=pseudo.std(ddof=1)/np.sqrt(n)
    angle=pseudo.mean()
    logvalue=logj+angle
    var=sj**2+probese**2
    df=var**2/(sj**4/dj+probese**4/(n-1))
    width=t.ppf(.975,df)*np.sqrt(var)
    # A second, preselected one-sided 95% construction with four basic inputs.
    def halfwidth(pv):
        return t.ppf(1-.05/4,n-1)*pv.std(ddof=1)/np.sqrt(n)
    jlo=max(1.,np.exp(logj-t.ppf(1-.05/4,dj)*sj))
    k2lo=max(0.,w[6]-halfwidth(q[:,6]))
    dlow=max(0.,v[1]-w[1]-halfwidth(p[:,1]-q[:,1]))
    k1hi=v[6]+halfwidth(p[:,6])
    if k1hi<=0:
        raise ValueError("Unresolved denominator in the positive norm test")
    return dict(series=name,histories=n,logj=logj,logj_se=sj,partition_df=dj,j=np.exp(logj),
                probe_factor=np.exp(angle),probe_log_se=probese,raw_probe_factor=np.exp(raw),
                log_ratio=logvalue,log_ratio_se=np.sqrt(var),effective_df=df,
                norm_witness=np.exp(logvalue),witness_lo=np.exp(logvalue-width),
                witness_hi=np.exp(logvalue+width),norm_one_sided_box_lower=jlo*(k2lo+dlow**2)/k1hi,
                raw_cov1=v[6],raw_cov2=w[6],raw_mean_drop=v[1]-w[1])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partition-dir",type=Path,default=ROOT/"norm-check"/"partition")
    args=parser.parse_args()
    old=Path(__file__).with_name("slab-partition")/"combined-joint-estimates.csv"
    with old.open() as source:
        info=next(row for row in csv.DictReader(source) if row["r"]=="2" and row["n"]=="2")
    previous=tuple(float(info[k]) for k in ("jackknife_log_j","window_se","effective_df"))
    target=ROOT/"norm-check"
    hold=partition_holdout(args.partition_dir)
    rows=[check("discovery",ROOT/"replication",previous),check("holdout",target,hold)]
    save(target/"full-norm.csv",rows)
    for row in rows:
        print(f"{row['series']}, j={row['j']:.6f}, probe factor {row['probe_factor']:.6f}, "
              f"norm witness={row['norm_witness']:.5f} [{row['witness_lo']:.5f},{row['witness_hi']:.5f}], "
              f"four-input one-sided lower={row['norm_one_sided_box_lower']:.5f}")


if __name__=="__main__":
    main()
