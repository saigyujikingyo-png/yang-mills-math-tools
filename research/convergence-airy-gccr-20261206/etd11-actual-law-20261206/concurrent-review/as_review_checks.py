#!/usr/bin/env python3
"""Small exact interface controls; not the other head's code or Wilson MC."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
import json

count=0
def check(x):
    global count
    if not x:
        raise AssertionError('exact review control failed')
    count+=1

T=((3,1),(1,3))
psi={}
for a,b,g,h in product(range(2),repeat=4):
    psi[a,b,g,h]=F(T[a][b^g]*T[b][a^h],4)
z=sum(psi.values())
psi={x:w/z for x,w in psi.items()}
push=defaultdict(F)
orig=[]
for a,b in product(range(2),repeat=2):
    mass=sum(w for (aa,bb,g,h),w in psi.items() if aa==a and bb==b)
    numerator=sum(((-1)**(g+h))*w for (aa,bb,g,h),w in psi.items() if aa==a and bb==b)
    check(mass==F(1,4))
    check(numerator/mass==F(1,4))
    orig.append({'A':a,'B':b,'mass':str(mass),'sign_mean':str(numerator/mass)})
for (a,b,g,h),w in psi.items():
    push[a,b^g,g^h]+=w
for a,b,t in product(range(2),repeat=3):
    check(push[a,b,t]==F(T[a][b]*T[b][a^t],2*z))
canonical=[]
for a,b in product(range(2),repeat=2):
    mass=sum(push[a,b,t] for t in range(2))
    moment=(push[a,b,0]-push[a,b,1])/mass
    check(mass==(F(3,8) if a==b else F(1,8)))
    check(moment==(F(1,2) if a==b else F(-1,2)))
    canonical.append({'A':a,'B_relocated':b,'mass':str(mass),'sign_mean':str(moment)})
check(sum(((-1)**t)*w for (a,b,t),w in push.items())==F(1,4))

# Conditional moment argument with e^X=2^i, so every assertion is rational.
weights=(1,2,3,4)
W=sum(weights)
M=sum(F(weights[i],W)*2**i for i in range(4))
for bits in product((0,1),repeat=4):
    G=[i for i in range(4) if bits[i]]
    if not G:
        continue
    wg=sum(weights[i] for i in G)
    m=F(wg,W)
    eg=sum(F(weights[i],wg)*2**i for i in G)
    upper=1+(M-1)/m
    check(eg<=upper)
    check(upper**m.numerator<=M**m.denominator)
    for sign in (-1,1):
        mr=sum(F(weights[i],wg)*F(2)**(sign*i) for i in G)
        check(mr**m.numerator<=M**m.denominator)
        check(mr**m.numerator*M**m.denominator>=1)

# Same-observation restriction for mixture affinity; no layer independence.
mu=[F(w,W) for w in weights]
v=[F(i*i-1,i*i+1) for i in range(2,6)]
phi=[F(2*i,i*i+1) for i in range(2,6)]
A=sum(m*f for m,f in zip(mu,phi))
eps=sum(m*(1-abs(x))/2 for m,x in zip(mu,v))
check(A*A<=4*eps)
for bits in product((0,1),repeat=4):
    G=[i for i in range(4) if bits[i]]
    if not G:
        continue
    m=sum(mu[i] for i in G)
    ag=sum(mu[i]*phi[i] for i in G)/m
    check(A>=m*ag)
    check(ag*ag<=4*eps/(m*m))

print(json.dumps({'assertions':count,'original_reflected_endpoints':orig,
                  'canonical_torus_endpoints':canonical,
                  'scope':'New small rational interface checks only; no concurrent ZIP/code replay, no Wilson MC, no extra ETD cycle.'},indent=2))
