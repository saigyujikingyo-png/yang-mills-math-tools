#!/usr/bin/env python3
"""Independent tiny review controls, not replay of the other head's missing scripts."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from math import log,sqrt,tanh,pi

def chi(sig,support):
    value=1
    for i in support: value*=sig[i]
    return value

def xor_support(supports):
    ans=set()
    for supp in supports: ans.symmetric_difference_update(supp)
    return ans

def prod(items):
    ans=Q(1)
    for x in items: ans*=x
    return ans

rng=Random(2026121301)
for case in range(64):
    k=4
    r=[rng.choice((Q(1,2),Q(2,3),Q(3,4))) for _ in range(k)]
    b=[rng.choice((-1,1))*r[i]*rng.choice((Q(1),Q(1,2))) for i in range(k)]
    supports=[tuple(i for i in range(k) if (mask>>i)&1) for mask in (3,5,7,15)]
    chosen=[rng.choice(supports) for _ in range(4)]
    u=[rng.choice((-1,1))*Q(rng.randint(1,3),200) for _ in chosen]
    numerator=denominator=Q(0)
    for sig in product((-1,1),repeat=k):
        w=prod((1+b[i]*sig[i])/2 for i in range(k))
        w*=prod(1+ur*chi(sig,supp) for ur,supp in zip(u,chosen))
        denominator+=w
        numerator+=w*prod(sig)
    ne=de=Q(0)
    for mask in range(1<<len(chosen)):
        ids=[j for j in range(len(chosen)) if (mask>>j)&1]
        xx=xor_support(chosen[j] for j in ids)
        coeff=prod(u[j] for j in ids)
        ne+=coeff*prod(b[i] for i in range(k) if i not in xx)
        de+=coeff*prod(b[i] for i in xx)
    assert ne==numerator and de==denominator
    bound=prod(r)*prod((1+abs(ur)/prod(r[i] for i in supp))/(1-abs(ur)) for ur,supp in zip(u,chosen))
    assert abs(numerator/denominator)<=min(Q(1),bound)
    assert denominator>=prod(1-abs(ur) for ur in u)
print('CMH2: 64 independently generated signed repeated-hyperedge systems: EXACT Fraction XOR, denominator and bound PASS')
example=Q(12,19)**24
assert example<Q(1,40000)
print('CMH2 24-mark example exact inequality PASS; decimal',float(example))

# Independent float/log identity controls; not certified intervals.
worst=0.
for case in range(64):
    w=[rng.randint(1,20) for _ in range(8)]
    ratios=[rng.choice((.25,.5,1.,2.,4.)) for _ in w]
    zp=sum(a*b for a,b in zip(w,ratios))
    zm=sum(a/b for a,b in zip(w,ratios))
    z0=sum(w)
    affine_numerator=0.
    refund_moment=0.
    for y in range(3):
        ix=[i for i in range(8) if i%3==y]
        wy=sum(w[i] for i in ix)
        yp=sum(w[i]*ratios[i] for i in ix)
        ym=sum(w[i]/ratios[i] for i in ix)
        cy=.5*log((yp/wy)*(ym/wy))
        assert cy>=-1e-14
        affine_numerator+=2*sqrt(yp*ym)
        refund_moment+=sqrt(yp*ym)/z0
    ay=affine_numerator/(zp+zm)
    cut=log((zp+zm)/(2*z0))
    refund=log(refund_moment)
    err=abs(-log(ay)-(cut-refund))
    worst=max(worst,err)
    assert err<1e-12
print('CFR1: 64 independent float/log identity diagnostics PASS; max residual',worst)

lo,hi=2.,3.
for _ in range(80):
    mid=(lo+hi)/2
    if mid*tanh(mid)<pi*pi/4: lo=mid
    else: hi=mid
print('CF1 root decimal diagnostic', (lo+hi)/2)
print('Scope: independent finite analytical review and tiny controls; NO replay of ETD13 archived scripts, no CI2 certificate audit.')
