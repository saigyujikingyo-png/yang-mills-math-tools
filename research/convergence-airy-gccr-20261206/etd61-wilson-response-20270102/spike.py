"""Finite sanity checks on the PK construction. No sampling of Wilson fields."""
import numpy as np
from itertools import product
from math import exp, gcd, lcm, log

def layouts(L):
    n = L**3//4
    keys = set()
    shifts = 0
    for normal in range(3):
        a,b = (normal+1)%3, (normal+2)%3
        for v in product(range(L),repeat=3):
            key = (normal,v[a]%2,v[b]%2)
            keys.add(key)
            if key==(2,0,0) and any(v):
                order = lcm(*(L//gcd(L,x) for x in v))
                assert order>=2 and n%order==0
                assert (n//order)*(order//2)>=n/3
                shifts += 1
    assert len(keys)==12 and shifts==n-1
    faces = set()
    for normal,i,j in keys:
        a,b = (normal+1)%3, (normal+2)%3
        edges = set()
        for v in product(range(L),repeat=3):
            if (v[a]%2,v[b]%2)!=(i,j): continue
            assert (normal,v) not in faces
            faces.add((normal,v))
            for axis,other in ((a,b),(b,a)):
                top = list(v)
                top[other] = (top[other]+1)%L
                edges.update(((axis,v),(axis,tuple(top))))
        assert len(edges)==4*n
    assert len(faces)==3*L**3
    return shifts

def binary(n,p):
    words = np.array(list(product((0,1),repeat=n)))
    dist = np.sum(words[:,None,:]!=words,axis=2)
    q = p**dist*(1-p)**(n-dist)
    N = len(words)
    R = N*q
    assert np.allclose(R.mean(0),1)
    tv = .5*abs(.5*(q[:,None,:]+q[None,:,:])-1/N).sum(-1).mean()
    for gam in (.1,.5,1.,1.5):
        cut = 2*exp(-gam)
        low = np.where(R<=cut,R,0.)
        assert low.var(axis=0).mean()/2<=exp(-gam)+1e-14
        fail = q[R>cut].sum()/N
        assert tv<=fail+.5*exp(-gam/2)
        threshold = 4*exp(gam)
        miss = q[R<threshold].sum()/N
        fp = (R>=threshold).mean(0)
        assert np.all(fp<=1/threshold+1e-12)
        assert miss + np.mean(1-(1-fp)**2)<=miss+exp(-gam)
    return N*N

def positive(h,tau,eps):
    d = np.array([[1.,eps],[eps,1.]])/np.hypot(1.,eps)
    D = np.diag([1.,exp(-tau/(2*h))])@d
    T = D@D.T
    K = D.T@np.linalg.matrix_power(T,h//2-1)@D
    z = np.trace(np.linalg.matrix_power(T,h))
    exact = K*K
    main = (d*d).T@np.diag([1.,exp(-tau)])@(d*d)
    assert np.isclose(exact.sum(),z,rtol=1.e-13,atol=1.e-13)
    assert (exact-main).min()>-2.e-14
    assert abs((exact-main).sum())<50*h*h*eps**2
    a,b = np.linalg.eigvalsh(T)
    assert abs(h*log(b/a)-tau)<60*h*h*eps**2
    prev = 2
    for p in (0.,.1,.3,.5):
        law = np.array([[1-p,p],[p,1-p]])@exact/z
        marginal_product = np.outer(law.sum(1),law.sum(0))
        info = (law*np.log(law/marginal_product)).sum()
        assert -1e-12<=info<=prev+1e-12
        prev = info

if __name__ == "__main__":
    shifts = sum(layouts(L) for L in (4,8,12,16))
    pairs = sum(binary(n,p) for n in (3,4) for p in (.06,.12,.35))
    for h,tau,eps in product((4,6,8),(.5,1.,2.),(.001,.0001)):
        positive(h,tau,eps)
    print(f"PK: 48 layouts, {shifts} fixed-point-free shifts, {pairs} binary pairs, 18 rank-two transfers.")
