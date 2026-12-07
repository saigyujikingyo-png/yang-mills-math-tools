#!/usr/bin/env python3
"""Deterministic candidate generator only; correctness is checked by ds_checks.py."""
from pathlib import Path
from fractions import Fraction as F
import json
import mpmath as mp

mp.mp.dps = 80
N = 24
DEN = 10**35

def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,v in enumerate(a): c[i]+=v
    for i,v in enumerate(b): c[i]+=v
    return c
def scale(a,s): return [s*v for v in a]
def deriv(a): return [i*a[i] for i in range(1,len(a))] or [0]
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def gen(a,h):
    d=deriv(a)
    return add(mul([1,0,-1],deriv(d)),mul([h,-3,-h],d))
def val(p,x):
    out=mp.mpf(0)
    for c in reversed(p): out=out*x+c
    return out

T=[[1],[0,1]]
for j in range(2,N+1): T.append(add([0]+scale(T[-1],2),scale(T[-2],-1)))
nodes=[mp.cos(mp.pi*(2*i+1)/(2*(N+1))) for i in range(N+1)]
out={'candidate_only':True,'degree':N,'precision_digits':80,'rational_denominator':str(DEN),'sectors':[]}
for h,sign in [(6,1),(4,-1)]:
    cols=[[1]]+[gen(T[j],h) for j in range(1,N+1)]
    mat=mp.matrix([[val(col,x) for col in cols] for x in nodes])
    rhs=mp.matrix([1/(1+mp.exp(sign*2*x)) for x in nodes])
    sol=mp.lu_solve(mat,rhs)
    coeff=[F(int(mp.nint(v*DEN)),DEN) for v in sol]
    f=[F(0)]*(N+1)
    for j in range(1,N+1):
        for k,t in enumerate(T[j]): f[k]+=coeff[j]*t
    out['sectors'].append({'h':h,'sign':sign,'c':str(coeff[0]),'f_power':[str(x) for x in f]})
Path(__file__).with_name('poisson_candidate.json').write_text(json.dumps(out,indent=2)+'\n')
print('Wrote rational candidate; no numerical fit is treated as a certificate.')
