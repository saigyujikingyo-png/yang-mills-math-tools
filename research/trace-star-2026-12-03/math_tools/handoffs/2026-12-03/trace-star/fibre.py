"""Rational checks of the characteristic-polynomial and two-frequency constants."""
from fractions import Fraction as Q
from math import comb
from itertools import product
import json

def Laurent(g):
    z={0:1}
    for r in g:
        zz={}
        for i,c in z.items():
            for k,s in ((r,1),(-r,-1)):
                zz[i+k]=zz.get(i+k,0)+s*c
        z=zz
    return Q(z.get(0,0),(-4)**(len(g)//2))
def prod(a,b):
    z=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def value(c,x):
    t=Q(0)
    for a in reversed(c):t=t*x+a
    return t
def main():
    assert __debug__
    mixed=[comb(6,j)*Laurent([1]*(6-j)+[2]*j) for j in range(7)]
    lower=[Q(5,16)*comb(3,j//2) if j%2==0 else 0 for j in range(7)]
    assert mixed==[Q(5,16),0,Q(75,32),0,Q(45,16),0,Q(5,16)]
    assert all(u>=v for u,v in zip(mixed,lower))
    target=Q(5,16)
    old=Q(1,432*4*comb(4,2)**3)
    new=target/(3*4)
    assert new/old==9720
    n=0
    # Arbitrary real roots. No restriction of the roots to the range of q is used here.
    for u,v in product(range(-2,3),repeat=2):
        norm=u*u+v*v
        if not norm:continue
        for shifts in product([Q(-3,2),0,Q(5,7),2],repeat=3):
            r=[Q(1)]
            for l in shifts:r=prod(r,[-l,u,v])
            assert sum(a*a for a in r)>=target*norm**3
            n+=1
    # Self-adjoint compression on three disjoint two-atom fibres.
    cases=0
    for d in range(2,7):
        for u,v in product(range(-2,3),repeat=2):
            norm=u*u+v*v
            if not norm:continue
            q=[0,u]+[0]*(d-2)+[v]
            s=[Q(j,7) for j in range(1,7)]
            y=[value(q,t) for t in s]
            eig=[(a+b)/2 for a,b in zip(y[::2],y[1::2])]
            err=[(a-b)**2/4 for a,b in zip(y[::2],y[1::2])]
            assert (max(y+eig)-min(y+eig))**2<=2*norm
            roots=[Q(1)]
            for l in eig:roots=prod(roots,[-l]+q[1:])
            assert sum(z*z for z in roots)>=Q(1,8)*norm**3
            for j in range(3):
                r=sum(value(roots,t)**2 for t in s[2*j:2*j+2])/2
                assert r<=(2*norm)**2*err[j]
                cases+=1
    return dict(mixed=[str(x) for x in mixed],subtracted=[str(x-y) for x,y in zip(mixed,lower)],
     old=str(old),new=str(new),improvement=int(new/old),coefficient_tests=n,paired_tests=cases,
     general_squared_lower='1/8',shear_cost=4)
if __name__=='__main__':print(json.dumps(main(),indent=2))
