"""Diagonal entropy regression: 4D periodic real free field + finite spectra."""
from math import log, exp, log1p, floor, log2
from random import Random
from functools import lru_cache
from itertools import product
import numpy as np

# Transfer identity: per spatial mode, log Z=-t*w/2-log(1-exp(-t*w)).
# Compare direct four-dimensional determinant; additive linear volume terms cancel.
def axis(n):
    return 4*np.sin(np.pi*np.arange(n)/n)**2
@lru_cache(None)
def heat(shape,m):
    t,b,c,d=shape
    w=2*np.arcsinh(.5*np.sqrt(m*m+axis(b)[:,None,None]+axis(c)[None,:,None]+axis(d)))
    x=t*w
    f=-np.log(-np.expm1(-x))
    return float(np.sum(f-x/2)),float(np.sum(f+x/np.expm1(x)))
def direct(shape,m):
    a,b,c,d=shape
    den=m*m+axis(a)[:,None,None,None]+axis(b)[None,:,None,None]+axis(c)[None,None,:,None]+axis(d)
    return float(-np.sum(np.log(den))/2)
def cube(j,m):
    return heat((j,)*4,m)
def ratio(j,h,m):
    q=1+h/j
    return (q**4*cube(j,m)[0]-cube(j+h,m)[0])/(q**4-1)
rng=Random(404)
for _ in range(25):
    l=tuple(rng.randrange(4,11) for i in range(4))
    m=0.01+rng.random()
    v=direct(l,m)
    for k in range(4):
        assert abs(heat(l[k:]+l[:k],m)[0]-v)<1e-8
checks=0
for j in [8,9,12,16,27]:
    for mass in [.2,1.,2.]:
        m=mass/j
        r=j//2
        M=8**4*(16*cube(r,m)[0]-cube(2*r,m)[0])
        assert M>0
        B=4*M*M+8*M+8
        for h in (1,2,3,j//2,j):
            d=floor(log2(j/h))
            err=abs(ratio(j,h,m)-cube(j,m)[1])
            assert err<=h/(4*j)*(140*M+(2+9*d)*B)
            # Unscaled discrete mixed difference and dyadic enlargement,
            # remove the volume part numerically via a common additive baseline.
            def z(a,b):
                l=(j,j,j+a,j+b)
                return heat(l,m)[0]-cube(j,m)[0]*np.prod(l)/(j**4)
            def mixed(v):
                return z(v,v)-z(0,v)-z(v,0)+z(0,0)
            if 2*h<=j:
                pure1=z(2*h,h)-2*z(h,h)+z(0,h)-z(2*h,0)+2*z(h,0)-z(0,0)
                pure2=z(2*h,2*h)-2*z(2*h,h)+z(2*h,0)-z(0,2*h)+2*z(0,h)-z(0,0)
                assert abs(mixed(2*h)/4-mixed(h)-pure1/2-pure2/4)<1e-7
            checks+=1
for mass in (.2,1.,2.):
    errors=[]
    for j in [8,16,32,64]:
        m=mass/j
        errors.append(abs(ratio(j,1,m)-cube(j,m)[1]))
    assert all(a>b>0 for a,b in zip(errors,errors[1:]))
    print("mass times length",mass,"single-step errors",*(round(x,7) for x in errors))

def entropy(weights):
    Z=sum(weights)
    return log(Z)-sum(w*log(w) for w in weights)/Z
for tries in range(300):
    x=exp(-rng.uniform(.01,6))
    m=rng.randrange(2,11)
    w=[1]+[rng.uniform(x,1) for _ in range(m-1)]
    w.extend(rng.uniform(.001*x,x) for _ in range(7))
    bound=min(entropy([1]*k+[x]*(m-k)) for k in range(1,m+1))
    assert entropy(w)>=bound-1e-12
print("100 spectral/determinant identities;",checks,"diagonal tests; 300 multiplicity bounds")
