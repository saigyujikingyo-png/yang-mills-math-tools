"""Combine independent Dirichlet partition ratios and probe covariances."""

import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from scalar.open_gram_analysis import matrices, read_tables, uncertainty
from scalar.open_gram_sample import ROOT
from slabs.sample import save


def bounds_for_capture(covariance, cov_width, column, col_width):
    # v' A^-1 v is jointly convex in v,A on A>0 and decreases in the PSD order.
    # Entry boxes of dimension six are cheap enough to check at every vertex.
    est = np.linalg.solve(covariance, column)
    low = max(0., column @ est - 2*abs(est) @ col_width - abs(est) @ cov_width @ abs(est))
    upper = 0.
    for off in product((-1,1),repeat=3):
        matrix=covariance-np.diag(np.diag(cov_width))
        for sign,(i,j) in zip(off,((0,1),(0,2),(1,2))):
            matrix[i,j]+=sign*cov_width[i,j]
            matrix[j,i]=matrix[i,j]
        if np.linalg.eigvalsh(matrix)[0]<=0:
            return low,np.inf
        for signs in product((-1,1),repeat=3):
            v=column+signs*col_width
            upper=max(upper,v@np.linalg.solve(matrix,v))
    return low,upper


def loss(data, info, buffer, lag):
    v0,p0=data[4,buffer,0]
    v,p=data[4,buffer,lag]
    v2,p2=data[4,buffer,2*lag]
    # Six K0 entries, three cross entries, K2_WW, one mean difference and log j.
    family=12
    K0=matrices(v0[3:9])
    width0=matrices(uncertainty(p0[:,3:9],family))
    V=K0[1,1]
    vlo,vhi=V-width0[1,1],V+width0[1,1]
    col=matrices(v[3:9])[:,1]
    colwidth=matrices(uncertainty(p[:,3:9],family))[:,1]
    d,dw=v2[1]-v[1],uncertainty(p2[:,1]-p[:,1],family)
    k2,w2=v2[6],uncertainty(p2[:,6],family)
    est=col@np.linalg.solve(K0,col)
    estlo,esthi=bounds_for_capture(K0,width0,col,colwidth)
    logj,se,df=(float(info[k]) for k in ("jackknife_log_j","window_se","effective_df"))
    logwidth=student.ppf(1-.05/(2*family),df)*se
    j=np.exp(logj)
    # Intersect with the exact properties j>=1, K2_WW>=0 and L>=0 only for the intervals.
    jlo,jhi=max(1.,np.exp(logj-logwidth)),np.exp(logj+logwidth)
    warm=k2+d*d
    warmlo=max(0.,k2-w2)+max(0.,abs(d)-dw)**2
    warmhi=max(0.,k2+w2)+(abs(d)+dw)**2
    if vlo<=0 or vhi<=0 or jhi<jlo:
        raise ValueError("The interval does not resolve the reference variance or the partition bound.")
    total=j*warm/V
    return dict(buffer=buffer,lag=lag,j=j,j_lo=jlo,j_hi=jhi,
                transmitted_norm_squared=total,captured_norm_squared=est/V,
                full_norm_lower=np.sqrt(jlo*warmlo/vhi),
                outside_fraction=1-est/(j*warm) if j*warm>0 else np.nan,
                outside_fraction_lo=max(0.,1-esthi/(jlo*warmlo)) if warmlo>0 else 0.,
                outside_fraction_hi=min(1.,1-estlo/(jhi*warmhi)) if warmhi>0 else 1.,
                outside_three=total-est/V,
                outside_three_lo=max(0.,jlo*warmlo/vhi-esthi/vlo),
                outside_three_hi=max(0.,jhi*warmhi/vlo-estlo/vhi),
                outside_w_only=total-(col[1]/V)**2,
                outside_w_only_lo=max(0.,jlo*warmlo/vhi-((abs(col[1])+colwidth[1])/vlo)**2),
                outside_w_only_hi=max(0.,jhi*warmhi/vlo-(max(0.,abs(col[1])-colwidth[1])/vhi)**2))


def main():
    summary=Path(__file__).with_name("slab-partition")/"combined-joint-estimates.csv"
    with summary.open() as source:
        partition={(int(x["r"]),int(x["n"])):x for x in csv.DictReader(source)}
    for root in (ROOT,ROOT/"replication"):
        data=read_tables(root)
        result=[]
        for (r,n),info in partition.items():
            buf,lag=r//2,n//2
            if (4,buf,2*lag) in data:
                row=loss(data,info,buf,lag)
                result.append(row)
                print(f"{root.name}, r={r}, n={n}, outside W/P/Z={row['outside_three']:.5f} "
                      f"[{row['outside_three_lo']:.5f}, {row['outside_three_hi']:.5f}]")
        if result:
            save(root/"leakage.csv",result)


if __name__=="__main__":
    main()
