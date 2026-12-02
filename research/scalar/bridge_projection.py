"""Reflection and a measured equal-time proxy for a time-filtered Wilson square."""

import csv
from math import sqrt

import numpy as np
from scipy.stats import t as student

from scalar.bridge_analysis import ROOT
from scalar.matched_sample import ROOT as MATCHED, chain_means
from scalar.periodic_sample import ratio_interval
from slabs.sample import save


def angle_bound(kappa,overlap_squared):
    """Sharp lower form on a unit vector given a witness and their overlap."""
    if not (0<=kappa<=1 and 0<=overlap_squared<=1):
        raise ValueError("Both normalized inputs must lie in [0,1]")
    return max(0.,sqrt(kappa*overlap_squared)-sqrt((1-kappa)*(1-overlap_squared)))**2


def one_sided(samples,comparisons,upper):
    n=len(samples)
    half=student.ppf(1-.05/comparisons,n-1)*samples.std(ddof=1)/sqrt(n)
    return samples.mean()+(half if upper else -half)


def projection_tables(root=ROOT):
    # S,kappa at 6 geometries and D,U for k=0,1 on each of 3 geometries
    # estimated twice, with independent samplers of the same periodic law.
    comparisons=36
    rows=[]
    for n in (4,6,8):
        with (root/"filter"/f"nt{n}.csv").open() as f:
            forward=chain_means(csv.DictReader(f),["ww0","uww0","ww1","uww1"])
        prior=(MATCHED/"replication" if n==4 else MATCHED)/f"nt{n}.csv"
        with prior.open() as f:
            diffs=chain_means(csv.DictReader(f),[f"d{k}ww" for k in range(4)])
        for width in (1,2):
            with (root/"replication"/f"nt{n}-width{width}.csv").open() as f:
                s,b=chain_means(csv.DictReader(f),["sww","bmww"]).T
            s_hi=one_sided(s,comparisons,True)
            # Fieller inversion keeps the strong within-chain covariance of the
            # second moment and the clone variance in the one-sided lower end.
            _,kappa,_=ratio_interval(s,b,confidence=1-2*.05/comparisons)
            if not np.isfinite(kappa):
                kappa=0.
            if not (s_hi>0 and kappa<=1):
                raise ValueError("Bridge confidence bounds conflict with positivity")
            kappa=max(0.,kappa)
            for k in (0,1):
                d,u=forward[:,2*k:2*k+2].T
                earlier_d=diffs[:,k]
                earlier_u=diffs[:,2*k]-diffs[:,2*k+1]
                direct_lo=one_sided(d,comparisons,False)
                direct_hi=one_sided(u,comparisons,True)
                d_lo=max(0.,direct_lo,one_sided(earlier_d,comparisons,False))
                u_hi=min(direct_hi,one_sided(earlier_u,comparisons,True))
                if u_hi<=0:
                    raise ValueError("The upper confidence bound conflicts with a positive norm")
                overlap=d_lo**2/(s_hi*u_hi)
                if overlap>1:
                    raise ValueError("The confidence rectangle excludes the Hilbert-space bound")
                point=d.mean()**2/(s.mean()*u.mean()) if u.mean()>0 else float("nan")
                rows.append(dict(nt=n,width=width,k=k,h=1,bridge_point=b.mean()/s.mean(),
                                 overlap_squared_point=point,D=d.mean(),U=u.mean(),
                                 earlier_D=earlier_d.mean(),earlier_U=earlier_u.mean(),
                                 direct_D_lower=direct_lo,direct_U_upper=direct_hi,
                                 D_lower=d_lo,U_upper=u_hi,S_upper=s_hi,kappa_lower=kappa,
                                 overlap_squared_lower=overlap,
                                 filtered_lower=angle_bound(kappa,overlap)))
    return rows


if __name__=="__main__":
    rows=projection_tables()
    save(ROOT/"filter"/"projection.csv",rows)
    for r in rows:
        print("Nt={nt} width={width} k={k}  D={D:.7g}  U={U:.7g}  overlap²>={overlap_squared_lower:.4g}"
              "  filtered bridge>={filtered_lower:.4g}".format(**r))
