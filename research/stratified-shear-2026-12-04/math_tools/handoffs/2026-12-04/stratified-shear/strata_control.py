"""Exact sign, rank and old-label controls on a positive reversible four-bit chain."""
from fractions import Fraction as F
from itertools import product
import sympy as sp

def run():
    states=list(product((-1,1),repeat=4))
    E=lambda f:sum(f,F())/16
    q=[F(1,4),F(1,2),F(3,4),F(1,3)]
    P=sp.Matrix([[sp.prod([sp.Rational(1+x*y*h,2) for x,y,h in zip(s,t,q)])
                  for t in states] for s in states])
    assert P==P.T and all(x>0 for x in P)
    assert all(sum(P.row(j))==1 for j in range(16))
    v=sp.Matrix([sum(s[:3]) for s in states])
    m=sp.Matrix.hstack(*(P**i*v for i in [1,2,3]))
    D=m.T*m/16
    assert D.is_positive_definite
    tests=[]
    for active in (False,True):
        label=[s[0]*s[1] if active else s[3] for s in states]
        g=sp.Matrix.hstack(v,sp.Matrix([s[0] for s in states]),sp.Matrix([x*y for x,y in zip(label,v)]))
        R,W=g.T*m/16,g.T*g/16
        for k in (-1,1):
            mask=[i for i,a in enumerate(label) if a==k]
            assert len(mask)==8 and all(sum(g[i,j] for i in mask)==0 for j in range(3))
            assert all(sum(m[i,j] for i in mask)==0 for j in range(3))
        capture=R.T*W.inv()*R
        lam=sorted((D.inv()*capture).eigenvals())
        assert lam[0]==(sp.Rational(1,3) if active else 0)
        # Two positive strata partition the raw and centered original cross exactly.
        for j in range(3):
            d=[E([(1+k*a)*v[i]*m[i,j] for i,a in enumerate(label)]) for k in [-1,1]]
            assert (d[1]-d[0])/2==R[2,j]
        tests.append(dict(active=active,minimum=str(lam[0]),rank=int(R.rank()),
                          determinant=str(R.det())))
    return tests
if __name__=='__main__':
    print(run())
