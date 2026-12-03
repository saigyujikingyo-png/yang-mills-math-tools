"""Numerical reader of the bounds. Inputs are population values or separate certified endpoints."""
import argparse
from math import exp, log, sqrt, expm1, isfinite, log1p
import json
import numpy as np

def table(D):
    D=np.asarray(D,dtype=float)
    if D.ndim!=2 or D.size==0 or not np.all(np.isfinite(D)) or np.any(D<0) or abs(D.sum()-1)>1e-11:
        raise ValueError('nonnegative joint probability table needed')
    return np.sqrt(D)
def diagonal(D):
    C=table(D)
    if C.shape[0]!=C.shape[1]:raise ValueError('common labels required')
    return float(np.trace(C))
def table_upper(D):
    C=table(D)
    return float(np.sum((C@C.T)**2))
def calibrated(coarse,fine,gamma):
    if not all(map(isfinite,(coarse,fine,gamma))) or min(coarse,fine)<1-1.e-11 or gamma<0:
        raise ValueError('invalid diagonal sums or oscillation budget')
    gap=log(coarse)-log(fine)
    lower=max(0.,-expm1(gap))
    upper=-expm1(2*gap-gamma/8)
    if upper<lower-1.e-10:raise ValueError('incompatible with the supplied terminal bound')
    return dict(eta_lower=lower,eta_upper=max(0.,upper),purity_lower=exp(-gamma/8)/fine**2,
                purity_upper=min(1.,1./fine**2),log_defect=gamma/8-2*gap)
def posterior(D,group,gamma):
    C=table(D)
    group=np.asarray(group)
    if C.shape[0]!=C.shape[1] or group.shape!=(len(C),) or gamma<0:
        raise ValueError('common fine labels and their parents required')
    b=C.diagonal()
    v=0.
    for a in set(group):
        ix=np.flatnonzero(group==a)
        w=np.sqrt(b[ix])
        if np.dot(w,w)>0:v+=(w@C[np.ix_(ix,ix)]@w)/np.dot(w,w)
    v/=b.sum()
    ell=exp(-gamma/16.)
    return dict(V=float(v),eta_upper=min(1.,max(0.,1.-ell**2*v+sqrt(2*(1-ell)))),
                eta_lower=max(0.,1-v/ell**2) if ell>1e-140 else 0.)
def heavy(e,q,r,A):
    if r<1 or not (0<=e<=1 and 0<=q<=1) or A<=0:raise ValueError('invalid test')
    b=(2*r*q/A)**.25
    return min(1.,((b+sqrt(b*b+4*sqrt(e)))/2)**4)
def cooled(D,s,eta,u_upper=1.):
    C=table(D)
    r=len(C)
    if r!=C.shape[1] or s<4 or not 0<=eta<1 or not 0<u_upper<=1:
        raise ValueError('invalid group estimate')
    z=np.linalg.svd(C,compute_uv=False)
    z=(z/z[0])**s
    p=z/z.sum()
    xi=min(2.,4*s*r**(1-1/s)*u_upper**.25*sqrt(eta)/(1-eta))
    return p,xi
if __name__=='__main__':
    p=argparse.ArgumentParser()
    subs=p.add_subparsers(dest='kind',required=True)
    a=subs.add_parser('short')
    for n in ('coarse','fine','gamma'):a.add_argument(n,type=float)
    b=subs.add_parser('long')
    for n,t in [('miss',float),('false_match',float),('rank',int),('A',float)]:b.add_argument(n,type=t)
    x=p.parse_args()
    if x.kind=='short':
        print(json.dumps(calibrated(x.coarse,x.fine,x.gamma),indent=2))
    else:
        print(json.dumps(dict(heavy_mass_upper=heavy(x.miss,x.false_match,x.rank,x.A)),indent=2))
