"""Massless field certificate for an entire cubic observation and two signed times."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import comb
import json
import numpy as np
from scipy.linalg import solve
from scipy.special import ive, roots_legendre

here=Path(__file__).resolve().parent
dat=json.loads((here/'heat.json').read_text())
D=dat['scale']
err=dat['error_units']
assert D==2**42 and err==4


def scalar(r,t):
    key=','.join(map(str,(*sorted(map(abs,r)),t)))
    return dat['green'][key]


def check_numeric():
    z,t=roots_legendre(36)
    cuts=[0]+[2.**i for i in range(45)]
    x=np.array([a+(b-a)*(z+1)/2 for a,b in zip(cuts,cuts[1:])]).ravel()
    w=np.array([t*(b-a)/4 for a,b in zip(cuts,cuts[1:])]).ravel()
    b=ive(np.arange(11)[:,None],x)
    # At very large arguments scipy may be out of range, bound those tails separately.
    mask=x < 2**27
    assert np.isfinite(b[:,mask]).all()
    for key,a in dat['green'].items():
        i,j,k,l=map(int,key.split(','))
        u=(w*b[i]*b[j]*b[k]*b[l])[mask].sum()
        assert abs(a/D-u)<2e-10, key


def asin_interval(x):
    # All certified ratios are small and positive. No floating point enters the test.
    assert 0<x<Q(1,16)
    s=sum(Q(comb(2*j,j),4**j*(2*j+1))*x**(2*j+1) for j in range(9))
    return s,s+x**19/(1-x*x)


def ratio(a,e,g,eg):
    return asin_interval((a-e)/(g+eg))[0],asin_interval((a+e)/(g-eg))[1]


def certify(r):
    # Odd combinations phi(x)-phi(Sx), one per non-fixed pair.
    pts=np.array([v for v in product(range(-r,r+1),repeat=3) if v[0]>v[1]],dtype=int)
    n=len(pts)
    tab=np.array([scalar(v,0) for v in product(range(11),repeat=3)],dtype=np.int64).reshape([11]*3)
    def gram(x):
        return tab[tuple(np.moveaxis(abs(x),-1,0))]
    M=2*(gram(pts[:,None]-pts[None,:])-gram(pts[:,None]-pts[None,:,[1,0,2]]))
    X=np.array([[2*(scalar(x-[1,0,0],j)-scalar(x-[0,1,0],j)) for j in (1,2)] for x in pts],dtype=np.int64)
    def c(h):return 2*(scalar((0,0,0),h)-scalar((0,1,1),h))
    eps=4*err
    g=Q(c(0),D)
    V=[ratio(Q(c(h),D),Q(eps,D),g,Q(eps,D)) for h in (2,3,4)]
    T=2**28
    G=np.rint(solve(M.astype(float),X.astype(float),assume_a='pos')*T).astype(np.int64)
    # Re-evaluate every entry of the residual using unbounded integers.
    F=G.astype(object)
    L=[int(x) for x in abs(F).sum(axis=0)]
    residual=T*X.astype(object)-M.astype(object)@F
    upper=sum((abs(residual[i,j])+eps*(T+L[j]))**2 for i in range(n) for j in range(2))
    upper=Q(8*int(upper),(D*T)**2)
    A=F.T@(T*X.astype(object)+residual)
    # F^T(2T X-MF) must be symmetrized in the off-diagonal.
    assert A[0,0]>0 and A[1,1]>0
    C=[]
    for i,j in [(0,0),(0,1),(1,1)]:
        h=Q(int(A[i,j]+A[j,i]),2*D*T*T)
        d=Q(eps*(T*(L[i]+L[j])+L[i]*L[j]),D*T*T)+upper
        C.append(ratio(h,d,g,Q(eps,D)))

    def check(x):
        t=Q(x,10**6)
        # Predicted Gram minus (1-t) times the whole Gram.
        w=[(l-(1-t)*b,h-(1-t)*a) for (l,h),(a,b) in zip(C,V)]
        a,b,c=w
        if a[0]>0 and c[0]>0 and a[0]*c[0]>max(b[0]**2,b[1]**2): return 1
        if min(a[1],c[1])<0 or (b[0]*b[1]>0 and max(a[1],0)*max(c[1],0)<min(b[0]**2,b[1]**2)):return -1
        return 0
    lo,hi={4:(20475,20477),5:(7279,7282)}[r]
    assert check(lo)==-1 and check(hi)==1,(r,check(lo),check(hi))
    assert check(10000)==(-1 if r==4 else 1)
    assert upper<Q(1,10**10)
    assert V[0][0]*V[2][0]>V[1][1]**2
    return dict(radius=r,odd_coordinates=n,worst_squared_ppm=[lo,hi],pass_1_percent=r==5,
                residual_cost_lt='1e-10',central_field='all measurable functions')


if __name__=='__main__':
    check_numeric()
    print(json.dumps(dict(green_rows=len(dat['green']),radii=[certify(r) for r in (4,5)]),indent=2))
