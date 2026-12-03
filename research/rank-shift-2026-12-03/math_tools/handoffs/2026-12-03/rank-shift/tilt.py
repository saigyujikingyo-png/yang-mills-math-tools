"""Ordered magnetic comparison. Exact commuting and numerical noncommuting tests."""
from fractions import Fraction as F
from itertools import combinations, product
import json


def diagonal():
    count=0
    for k0 in ((8,7,3,2),(4,4,2,1),(1,1,1,1)):
        k=list(map(F,k0))
        for m in product((F(1,3),F(1),F(5)),repeat=4):
            for r in (2,3,5):
                a=sorted((x*y for x,y in zip(k,m)),reverse=True)
                b=sorted((x*y**r for x,y in zip(k,m)),reverse=True)
                ratios=sorted((x**r/y**(r-1) for x,y in zip(a,k)),reverse=True)
                for j in range(1,5):
                    assert prod(ratios[:j])<=prod(b[:j])
                    for n in (1,2,8):
                        assert sum(x**n for x in ratios[:j])<=sum(x**n for x in b[:j])
                count+=1
    return count


def prod(xs):
    y=1
    for x in xs:
        y*=x
    return y


def joint():
    import numpy as np
    rng=np.random.default_rng(11874)
    count=0
    for n in range(2,10):
        for m in sorted({n,n-1,max(1,n//2)}):
            for rep in range(5):
                z=rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
                c=np.linalg.qr(z)[0]
                k=np.exp(-np.sort(rng.integers(0,6,size=m))/4)
                y=rng.uniform(-.7,.7,size=n)
                f=c*k**.5
                def logev(t):
                    return np.log(np.linalg.eigvalsh(f.conj().T@(np.exp(t*y)[:,None]*f))[::-1])
                for r in (1.1,1.5,2.,4.):
                    u=np.sort(r*logev(1)-(r-1)*np.log(k))[::-1]
                    v=logev(r)
                    assert np.all(np.cumsum(u)<=np.cumsum(v)+1.e-10)
                    for L in (1,4,10):
                        assert np.all(np.cumsum(np.exp(L*(u-v[0])))<=np.cumsum(np.exp(L*(v-v[0])))+1.e-9)
                    count+=1
    return count


def center():
    # Six faces of an open cube. Their sole nonempty even subset is the boundary.
    edges=[(i,i^(1<<j)) for i in range(8) for j in range(3) if not i&(1<<j)]
    faces=[[i for i,(x,y) in enumerate(edges) if (x>>j)&1==b and (y>>j)&1==b]
           for b,j in product((0,1),range(3))]
    assert all(len(face)==4 for face in faces)
    v=[F(i,17) for i in [3,-2,-7,2,1,4]]
    z=sum(prod(1+w*prod(s[i] for i in face) for face,w in zip(faces,v))
          for s in product((-1,1),repeat=12))/4096
    assert z==1+prod(v)
    return str(z)


def column():
    # Exact opposite-site multiplicity check, independent of continuum expansion.
    checks=0
    for N,r in product((4,6,12,20,32), (F(1,3),F(9,10),F(127,128))):
        g=r**4
        z=sum(g**min(abs(i-j),N-abs(i-j)) for i,j in product(range(N), repeat=2))
        assert z==N*(1+g)*(1-g**(N//2))/(1-g)
        checks+=1
    from scipy.special import ive
    for k in (1.,1.5,2.):
        P=80
        for a in (.001,.0001):
            N=round(P/a)
            g=(ive(2,k/a)/ive(1,k/a))**4
            y=3*P*(1+g)*(1-g**(N//2))/(8*N*(1-g))
            assert abs(y-k/8)<a
    return checks


def audit():
    return dict(ordered_exact=diagonal(),ordered_matrix_float=joint(),center=str(center()),
                circle_exact=column())


if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
