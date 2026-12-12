"""Cross-check the three-edge formula via one-edge determinant updates."""
from math import comb
from collections import Counter
from mag import F
from visits import LIMIT,series
from pairs import second_moments,orbits


def product(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]


def quotient(a,b):
    assert b[0]==1
    out=[]
    for i,x in enumerate(a):
        out.append(x-sum(y*b[i-j] for j,y in enumerate(out)))
    return out


def check_three(nu,sums):
    Z,*dirs=series(nu,())
    second=second_moments(nu)
    pairs=orbits(nu)[0]
    predicted=[comb(2*i,3)*x for i,x in enumerate(Z)]
    for d,T in enumerate(dirs):
        # T counts all occurrences in direction d. Subtract all marks on other edges.
        pair=[(2*i-1)*x for i,x in enumerate(T)]
        scales=Counter()
        for (a,b),key in pairs.items():
            scales[key]+=(a%3==d)+(b%3==d)
        for key,factor in scales.items():
            row=second[key]
            pair=[x-factor*v[0] for x,v in zip(pair,row)]
        assert all(v%64==0 for v in pair)
        q=quotient([F(x,128) for x in T],Z)
        first=product(q,pair)
        cube=product(product(q,q),T)
        # 64*(-5 a^3 Z) = -(5/2)*a^2*T where T=128 a Z.
        for i in range(len(Z)):
            predicted[i]-=(i-1)*pair[i]
            predicted[i]+=3*first[i]-5*cube[i]
    predicted[2]-=4*192*4
    assert sums==predicted,(nu,next((i for i in range(len(Z)) if sums[i]!=predicted[i]),None))

