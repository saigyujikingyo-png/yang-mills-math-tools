"""Rational spectral/bridge tests and numerical independent kernel factor checks."""
from pathlib import Path
from fractions import Fraction as Q
import itertools as it
import json
import numpy as np
from scipy.stats import t
from math import factorial
from numpy.polynomial.hermite_e import hermegauss
root=Path(__file__).resolve().parents[4]

def old():
    def read(s):
        return json.loads((root/'scalar'/('mixed_paired_spatial_resumed_'+s+'.json')).read_text())
    x,y=read('discrimination'),read('remainder')
    assert x['raw_hash_by_old_extra_coupled_folder']==y['original_input_sha256']
    assert len(x['roots'])==len(y['roots'])==24
    def data(z,k):
        return np.array([np.mean(r['fine']['full']['coupled_weight_2'][k]) for r in z['roots']])
    h=data(x,'linear')+data(y,'residual_upper')
    upper=h.mean()+t.ppf(.95,23)*h.std(ddof=1)/np.sqrt(24)
    assert abs(upper-.0001644728700850)<1e-15
    return dict(root_count=len(h),upper=round(float(upper),16),budget=y['budget'],factor=round(float(upper/y['budget']),7))

def gaussian():
    # The unconstrained core is valid for any collection of Euclidean points.
    # Independent quadrature of S and R in dimension one, nonconstant magnetic weight.
    g,w=hermegauss(120)
    x=np.array([-.83,-.37,.48,.91])
    b=2.299188
    z=1/b
    m=np.array([.73,.62,1.07,.84])
    v=g[:,None]/np.sqrt(b)-x
    S=np.sqrt(w[:,None]/np.sqrt(2*np.pi))*m*np.exp(np.sqrt(b)*g[:,None]*x-b*x*x/2)
    f=np.polynomial.Polynomial([.1,-1,.4,.7,-.6])
    R=S*(f(v)-z*f.deriv(2)(v)/2+z*z*f.deriv(4)(v)/8)
    T=m[:,None]*m*np.exp(b*np.outer(x,x))
    M=np.diag(f(x))
    J=sum(z**j/factorial(j)*np.outer(f.deriv(j)(x),f.deriv(j)(x)) for j in range(1,5))
    for u,v in [(S.T@S,T),(S.T@R,M@T),(R.T@R,M@T@M+T*J)]:
        np.testing.assert_allclose(u,v,rtol=1e-11,atol=1e-11)
    C=M@T-T@M
    E=T*(f(x)[:,None]-f(x))**2
    eig=np.linalg.eigvalsh(T*J-E-C.T@np.linalg.solve(T,C))
    assert min(eig)>0 and min(np.linalg.eigvalsh(E))<0
    for n in (4,6,12):
        L=np.linalg.matrix_power
        d=np.trace(L(T,n+1)@M@np.linalg.inv(T)@M)-np.trace(L(T,n-1)@M@T@M)
        assert 0<d<=np.trace(L(T,n-1)@(T*J))<=np.trace(L(T,n)@np.diag(np.diag(J)))
    return dict(orders=[4,6,12],slack_min=round(float(min(eig)),8))

def curve():
    def h(t,n):
        a=[Q(0),Q(1)]
        for _ in range(n-1):a.append(a[-1]*t-a[-2])
        return a
    tests=0
    for n in range(3,17):
        prev={}
        for t0 in [Q(2)+Q(i,19) for i in range(43)]:
            a=h(t0,n)
            z=a[n]/a[n-1]
            for j in range(1,n-1):
                v=a[n-1-j]/a[n-1]
                if j in prev:
                    z0,v0,k=prev[j]
                    slope=(v-v0)/(z-z0)
                    assert (k is None or slope>k) and slope<0
                    tests+=1
                else:slope=None
                prev[j]=z,v,slope
    return tests

def bridge():
    # Enumerate full periodic paths. O at time 0, X=(0,n), Y=(-1,n-1), L=(-1,n).
    T=[[4,1,1],[1,5,2],[1,2,3]]
    f=[-1,2,3]
    n=3
    table=[]
    for x in it.product(range(3),repeat=2*n):
        w=1
        for i in range(2*n):w*=T[x[i-1]][x[i]]
        table.append((x,w))
    Z=sum(w for x,w in table)
    def project(ab,r):
        num,den={},{}
        for x,w in table:
            p=(x[ab[0]],x[ab[1]])
            num[p]=num.get(p,0)+w*f[x[r]]
            den[p]=den.get(p,0)+w
        return {x:Q(num[x[a],x[b]],den[x[a],x[b]]) for x,w in table for a,b in [ab]}
    def losses(r):
        A=project((0,n),r)
        B=project((-1,n-1),r)
        G=project((-1,n),r)
        l=sum(w*(A[x]-G[x])**2 for x,w in table)/Z
        h=sum(w*(B[x]-G[x])**2 for x,w in table)/Z
        diff=sum(Q(w*f[x[r]]*(f[x[-r]]-f[x[-r-2]]),Z) for x,w in table)
        assert l-h==diff
        return [l,h,diff]
    a,b,c=[losses(r) for r in range(n)]
    assert a[0]>a[1]>0 and c[2]==-a[2] and b[0]==b[1]>0
    return [[str(x) for x in t] for t in [a,b,c]]

def spectator():
    # Keep the largest transfer below 1 in each finite test and then let it tend to 1.
    ls=[]
    for k in (1,2,8,32):
        x=1-Q(1,k+1)
        assert (1-x*x)/x < 2
        ls.append(str(x))
    return ls

if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print(json.dumps(dict(gaussian=gaussian(),secants=curve(),bridge=bridge(),stage265=old(),slow=spectator()),indent=2))
