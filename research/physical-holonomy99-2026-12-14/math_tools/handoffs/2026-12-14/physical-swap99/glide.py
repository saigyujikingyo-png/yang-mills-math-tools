"""Exact site/bond and rotated checks of the glide partition functions.
Standard library only. Short abelian toy box. No stochastic estimates.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod


def weight(n):
    return 1 if n % 3 else 4


@lru_cache(None)
def magnetic(x):
    return prod(1 if (a-b) % 3 else 2 for a,b in zip(x,x[1:]+x[:1]))


def entrance(x,y):
    return magnetic(x)*magnetic(y)*prod(weight(a-b) for a,b in zip(x,y))


def matrix_product(a,b):
    bt=list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in a]


def matrix_vec(a,v):
    return [sum(x*y for x,y in zip(row,v)) for row in a]


def diag(a):
    return sum(row[i] for i,row in enumerate(a))


@lru_cache(None)
def twisted_scalar(width,shift,flip):
    # x length 4, hence x-time is two steps. First take one reflected
    # endpoint y. The intermediate row is summed by a 3-state ring.
    total=0
    for x in product(range(3),repeat=width):
        y=tuple((-x[(shift-i if flip else shift+i)%width])%3 for i in range(width))
        # For a translation instead of a reflection one must NOT invert
        # the spectator link. That case is not used here.
        assert flip
        c=[[int(i==j) for j in range(3)] for i in range(3)]
        for a,b in zip(x,y):
            d=[[weight(i-j)*weight(j-a)*weight(j-b) for j in range(3)] for i in range(3)]
            c=matrix_product(c,d)
        total+=magnetic(x)*magnetic(y)*diag(c)
    return total


def toy():
    # L=4, transverse lengths both 1. The four-dimensional Z3 Wilson law
    # factorizes into one 2D gauge factor and two independent clock factors.
    # Both spectator directions are reflected, including link inversion.
    rows=list(product(range(3),repeat=4))
    k=[[entrance(x,y) for y in rows] for x in rows]
    k2=matrix_product(k,k)
    k4=matrix_product(k2,k2)
    z2=F(2**8+2)*F(diag(k2),3**8)**2
    z4=F(2**16+2)*F(diag(k4),3**16)**2
    p=z4/z2**2
    # Site and bond cap vectors in the original time direction.
    site=[int((x[0]+x[2])%3==0 and (x[1]+x[3])%3==0) for x in rows]
    bond=[magnetic(x)*weight(x[0]+x[2])*weight(x[1]+x[3]) for x in rows]
    # The gauge part has cap factor h_1=2^2. On a site cap, holonomy
    # doubles in Z3, a bijection. No independent time keys at a bond.
    for u,v in product(range(3),repeat=2):
        r=F(sum(weight(u+g-h)*weight(v+h+g)
                for g,h in product(range(3),repeat=2)),9)
        assert r==4
    sv=matrix_vec(k,site)
    bv=bond
    Aa={}
    sites=[]
    for n in range(2,10):
        sv=matrix_vec(k,sv)
        bv=matrix_vec(k,bv)
        x=sum(a*b for a,b in zip(site,sv))
        y=sum(a*b for a,b in zip(bond,bv))
        if n<=3:
            rr=[twisted_scalar(2*n,j,True) for j in range(2*n)]
            assert rr==[x,y]*n and x!=y
            sites.append([n,x,y])
        # Each circle contributes 3^(4n) from normalizing its clock Haar
        # sums. The normalized gauge factor is 2^(4n).
        Aa[n]=F((x*x+y*y)*2**(4*n),2*3**(8*n))
    for n in range(3,9):
        assert Aa[n]**2<=Aa[n-1]*Aa[n+1]
    q=[Aa[n+2]/(Aa[n]*z2) for n in range(2,8)]
    assert all(x<y for x,y in zip(q,q[1:]))
    assert 0<q[-1]**2<p<1
    return dict(site_bond=sites, ratios_micro=[int(x*10**6) for x in q],
                purity_micro=int(p*10**6))


def momentum():
    # Eight parity classes, each conjugate to one full reflection class.
    # In the momentum basis reflection takes n to -n. The signed average
    # only acts on self-negative momenta, where every character is +/-1.
    sizes=(6,8,4)
    ok=0
    for n in product(*(range(s) for s in sizes)):
        if any((2*j)%s for j,s in zip(n,sizes)):
            continue
        v=sum((-1)**sum(2*j*e//s for j,e,s in zip(n,h,sizes))
              for h in product(range(2),repeat=3))
        assert v==8*int(not any(n))
        ok+=1
    return ok


def run():
    return dict(momentum=momentum(),**toy())


if __name__=='__main__':
    print(run())

