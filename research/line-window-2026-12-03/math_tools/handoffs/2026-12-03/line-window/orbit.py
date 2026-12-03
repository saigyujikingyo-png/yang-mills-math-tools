"""Reuse the 28 original endpoints and the two ordinary collision-purity inputs only."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations,product
from math import exp
from scipy.stats import t
import numpy as np
import json,sys

HERE=Path(__file__).resolve().parent
UP=HERE.parent/'line-transfer'
ROOT=HERE.parents[3]
sys.path.insert(0,str(HERE.parent/'band-loss'))
from band import coeff
UNIT=10**14


def ceil(x,d=10**10):
    return -((-x*d)//1)


def cap(z,g):
    return (1+g*z*z)/(1+g*z)**2


def root(p,b,g):
    # Least multiple of 1e-10 with cap below the input.
    lo,hi=0,10**10
    assert cap(Q(1),g)<p<1
    while hi-lo>1:
        m=(lo+hi)//2
        if cap(Q(m,10**10)**b,g)<p:hi=m
        else:lo=m
    assert cap(Q(lo,10**10)**b,g)>=p>cap(Q(hi,10**10)**b,g)
    return hi


def orbit(k,L):
    return {tuple(x*s%L for x,s in zip(p,sgn)) for p in permutations(k)
            for sgn in product((1,-1),repeat=3)}


def dim(L,i):
    return min(len(orbit((i,j,k),L)) for j,k in product(range(L),repeat=2) if 2*j%L)


def work(L):
    # Reconstruct the frozen event with real Fourier characters. No new statistical rows.
    v=np.load(UP/f'box{L}.npz',allow_pickle=False)['x']
    assert v.shape==(64,56,2,5,4)
    r=np.arange(4)
    weights=[]
    for j in range(L//2+1):
        a=np.cos(2*np.pi*j*r/L)*2
        a[0]=1
        a[L//2]/=2
        a[L//2+1:]=0
        assert np.max(abs(a-a.round()))<1e-12
        weights.append(a.round().astype(int))
    orig=json.loads((UP/'sample.json').read_text())[str(L)]['arms']
    beta=Q(43,100) if L==4 else Q(27,100)
    N,b=(224,8) if L==4 else (132,6)
    pad=ceil(8*L*beta**((N-3)//b),UNIT)
    assert pad==orig['pad']
    # Separately contract time and space in extended precision and compare to frozen integers.
    x=v[:,:,1].astype(np.longdouble).mean(axis=1)
    y=x@np.array(weights).T
    q=y[:,:3]-3*y[:,1:4]
    av=q.mean(0)
    se=np.sqrt(((q-av)**2).sum(0)/(64*63))
    crit=t.isf(.02/28,63)
    lo=np.floor((av-crit*se)*UNIT).astype('int64')-pad
    hi=np.ceil((av+crit*se)*UNIT).astype('int64')+pad
    rows=[]
    for j,m in enumerate(orig['endpoints']):
        a,c,d=m['lower']
        h=m['upper_cross']
        assert (lo[:,j]==[a,c,d]).all() and hi[1,j]==h
        assert a*d>max(c*c,h*h)
        rows.append(a-24*h+144*d)
    assert min(rows)==(1847163509251 if L==4 else 1897616081801)
    bound=(1-Q(min(rows),UNIT)/Q(L,2))/81
    assert ceil(bound)==(122316566 if L==4 else 122675879)
    return dict(row_lower_e14=rows,ratio_upper_e10=ceil(bound),
                frozen_shift_e14=min(x['floor_Aover3_minus_H'] for x in orig['endpoints']))


def run():
    assert coeff(3,Q(1,3))==[0,27,-216,432]
    assert 3*Q(3,4)*(12*Q(3,4)-3)**2==81
    out={}
    for L,b,p,path,name in [(4,8,Q(58,100),'math_tools/frontier_2026/midpoint-purity-seam.json','log_estimate'),
                             (6,6,Q(67,100),'scalar/mixed_paired_expansion_data/sewn.json','log_ratio')]:
        a=json.loads((ROOT/path).read_text())
        if L==6:assert a['projected']==False and a['T']==a['L']==6
        low=exp(a[name]-t.isf(.015,15)*a['se_working'])
        assert low>float(p)
        dims=[dim(L,j) for j in range(L//2+1)]
        assert all(n==(6 if j in (0,L//2) else 8) for j,n in enumerate(dims))
        assert cap(Q(3,4)**b,6)<p
        assert root(p,b,6)<(6944480000 if L==4 else 5793700000)
        out[L]=dict(working_p=float('%.11g'%low),rounded_p=str(p),period=b,
                    min_dimension=dims,p_needed_for_three_quarters=str(cap(Q(3,4)**b,6)),
                    X_upper_e10=[root(p,b,g) for g in (6,8)],**work(L))
    checks=0
    for L in range(4,20,2):
        for k in product(range(L),repeat=3):
            d=sum(2*r%L!=0 for r in k)
            if not d:continue
            assert len(orbit(k,L))>=(6 if d==1 else 8)
            checks+=1
    return dict(orbit_checks=checks,boxes=out)


if __name__=='__main__':print(json.dumps(run(),indent=2))
