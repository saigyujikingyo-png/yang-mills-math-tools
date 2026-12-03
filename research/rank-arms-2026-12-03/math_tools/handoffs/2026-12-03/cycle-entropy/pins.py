"""Small direct quadratures of the SU(2) one-link comparison, not production data."""
import numpy as np
from budget import address
from math import sqrt, log
def mul(a,b):
    t=a[0]*b[0]-a[1:]@b[1:]
    return np.r_[t,a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def unit(x):return x/np.linalg.norm(x)
def test():
    rng=np.random.default_rng(33001533)
    cases=0
    for lev in (0,2,5,9):
        h=min(2,2*sqrt(3)/2**lev)
        for beta in (2.299188,2.510363):
            for _ in range(12):
                def same(count):
                    coords=(rng.integers(0,2**lev,3)+rng.random((count,3)))*2**(1-lev)-1
                    z=np.array([unit(np.r_[1.,a]) for a in coords])
                    assert len({address(q,lev) for q in z})==1
                    return z
                x=same(6)
                # Each of 12 neighbouring spatial edges is inside a shared cell.
                # Both laws have three arbitrary completions with unequal weights.
                S=np.array([[same(6) for i in range(3)] for j in range(4)])
                magnetic=np.array([sum(mul(mul(a[0,i],a[1,i]),a[2,i]) for a in S)
                                    for i in range(6)])
                electric=np.array([sum(unit(rng.normal(size=4)) for _ in range(2))
                                    for i in range(6)])
                w=rng.uniform(.1,1,6)
                z=np.exp(beta*x@(magnetic+electric).T)*w
                p=z[:,:3].sum(1)
                q=z[:,3:].sum(1)
                p/=p.sum()
                q/=q.sum()
                bound=beta*h*(4+4*min(2,3*h))
                assert np.ptp(np.log(p/q))<=bound+2.e-12
                assert p@np.log(p/q)<=bound**2/8+2.e-12
                assert -log(np.sqrt(p*q).sum())<=bound**2/32+2.e-12
                cases+=1
    return cases
if __name__=='__main__':print('one-link SU(2) completions', test())
