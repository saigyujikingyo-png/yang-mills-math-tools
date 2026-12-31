"""Exact algebraic checks for Mirror.md. No integration or field sampling."""
from fractions import Fraction as F
from itertools import product


def moments():
    trials=0
    for h,hp in product(range(1,18),repeat=2):
        rho0={i:1 for i in range(-h,0)}
        rho1={**{i:F(hp,h) for i in range(-h,0)},**{i:-1 for i in range(hp)}}
        assert sum(rho1.values())==0
        assert sum(q*w for q,w in rho1.items())==-F(hp*(h+hp),2)
        assert sum((p-q)*u*v for p,u in rho0.items() for q,v in rho1.items())==F(h*hp*(h+hp),2)
        trials+=1
    return trials


def prod(a,b):
    x,y,z=a
    p,q,r=b
    return (y*r-z*q, z*p-x*r, x*q-y*p)


def skew():
    tests=0
    unit=((1,0,0),(0,1,0),(0,0,1))
    for a in product(range(-3,4),repeat=3):
        val=tuple(sum(v) for v in zip(*(prod(prod(a,x),x) for x in unit)))
        assert val==tuple(-2*x for x in a)
        tests+=1
    return tests


def signs():
    # For rational poles, D(j) = -b**abs(j) mimics a single nonzero Fourier mode.
    tests=0
    for h,hp,b in product((1,2,3,4),(1,2,3,4),(F(1,3),F(4,5),F(19,20))):
        rho1={**{i:F(hp,h) for i in range(-h,0)},**{i:-1 for i in range(hp)}}
        def kernel(j):
            return sum(-w*b**abs(j+p-q) for p in range(-h,0) for q,w in rho1.items())
        assert kernel(20)>0>kernel(-20)
        tests+=1
    return tests


if __name__=='__main__':
    print('strip moments',moments(),'cross products',skew(),'Fourier-mode signs',signs())
