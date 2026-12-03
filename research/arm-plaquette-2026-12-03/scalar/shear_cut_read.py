"""Read only the archived two-arm products. No new Monte Carlo chains."""
from fractions import Fraction as F
from pathlib import Path
from math import comb, sqrt
from hashlib import sha256
from scipy.stats import f as fisher
import numpy as np
import json
base=Path(__file__).resolve().parents[1]/'math_tools/handoffs/2026-12-03'
data=base/'innovation-strata/cuts.npz'

def positive(a):
    a=a.copy()
    for i in range(len(a)):
        if a[i,i]<=0:return False
        for j in range(i+1,len(a)):
            a[j,i+1:]-=a[i,i+1:]*(a[j,i]/a[i,i])
    return True

def rational_poly(rows):
    # chains x directions x powers. Factor 96 is common to all contrasts.
    return np.array([[[sum(map(F.from_float,t[:,i,j])) for j in range(3)]
                      for i in range(rows.shape[2])] for t in rows],dtype=object)

def directional(rows,u,cone=False):
    # For all real combinations and any fixed u in the whole stated interval.
    # Certify positivity by all degree-four Bernstein coefficients of the matrix polynomial.
    n=len(rows)
    s=rows.sum(0)
    B=[]
    for l in range(5):
        gram=np.zeros((rows.shape[1],rows.shape[1]),dtype=object)
        sq=gram.copy()
        for i in range(3):
            j=l-i
            if 0<=j<=2:
                gram+=u**l*(rows[:,:,i].T@rows[:,:,j])
                sq+=u**l*np.outer(s[:,i],s[:,j])
        B.append((n*gram-sq,(n-1)*sq))
    checks=[]
    for i in range(5):
        x,y=(sum((F(comb(i,j),comb(4,j))*B[j][c] for j in range(i+1))) for c in (0,1))
        assert positive(x)
        checks.append((x,y))
    def ok(k):
        q=F(k,10000)**2
        if cone:return all(((q*x-y)>0).all() for x,y in checks)
        return all(positive(q*x-y) for x,y in checks)
    lo,hi=0,100000
    assert ok(hi)
    while hi-lo>1:
        k=(lo+hi)//2
        if ok(k):hi=k
        else:lo=k
    assert not ok(lo)
    return hi/10000

def assess(x,L):
    u=F(str(json.loads((base/'z2-color-paths/reference.json').read_text())['boxes'][str(L)]['u'][1]))
    assert x.shape==(32,96,20,5)
    assert np.array_equal(x[:,:,3],x[:,:,4]) and np.array_equal(x[:,:,18],x[:,:,19])
    # literal storage: 5 one cuts, then (i,j) in upper-triangular order including i=j.
    idx=[0,1,2,4]
    pairs=[(i,j) for i in range(5) for j in range(i,5)]
    ix=[5+pairs.index((i,4)) for i in idx]
    assert ix==[9,13,16,19]
    A=x[:,:,idx,:]
    B=x[:,:,ix,:]
    a,b=map(rational_poly,[A[:,:,:,2:],B[:,:,:,2:]])
    d=3*L**3*F('2.299188')
    degrees=[2*int(F(p,200)*d) for p in (55,60,65)]+['full']
    def summary(x):
        t=x.mean(1)
        return [[round(float(q),13),round(float(r),13)] for q,r in zip(t.mean(0),t.std(0,ddof=1)/sqrt(len(t)))]
    row=3.75*A-4*B
    return dict(L=L,chains=32,frames_per_chain=96,u_max=str(u),degrees=degrees,
                t_bound_A=directional(a,u),t_bound_B=directional(b,u),
                t_bound_difference=directional(4*(a-b),u),
                t_bound_threshold=directional(F(15,4)*a-4*b,u),
                hotelling95_display=round(sqrt(31*4/28*fisher.isf(.05,4,28)),8),
                threshold_mean_chainSE=dict(M=summary(row[:,:,:,0]),Pv=summary(row[:,:,:,1]),
                    Pz2_at_zero=summary(row[:,:,:,2]),Pz2_at_max=summary(row[:,:,:,2:]@np.array([1,float(u),float(u)**2]))))
if __name__=='__main__':
    assert sha256(data.read_bytes()).hexdigest()=='b0e21ceb267c0240ca14fd83142c2000ab0629775cb2828d5662b09a5a4736b8'
    arr=np.load(data,allow_pickle=False)['frames']
    assert arr.shape==(2,32,96,20,5)
    print(json.dumps([assess(x,L) for x,L in zip(arr,[4,6])],indent=2))
