#!/usr/bin/env python3
"""Independent reconstruction from ETD13 CI2 prose, NOT original SHA replay.
Exact rational/large-integer reference Ising calculations. No Wilson Haar MC.
"""
import hashlib
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path

SPINS=list(itertools.product((-1,1), repeat=4))
FLIP=[SPINS.index(tuple(-x for x in u)) for u in SPINS]

def c_trans(u,k):
    c=0
    for x0 in range(2):
        for x1 in range(2):
            for d in (0,1):
                y0=(x0+1)%2 if d==0 else x0
                y1=(x1+1)%2 if d==1 else x1
                twist=-1 if k and d==0 and x0==1 else 1
                c+=int(twist*u[2*x0+x1]*u[2*y0+y1]==1)
    return c

def transfer(A,B,k):
    return [[A**(c_trans(u,k)+sum(a==b for a,b in zip(u,v)))*B**(12-c_trans(u,k)-sum(a==b for a,b in zip(u,v))) for v in SPINS] for u in SPINS]

def matmul(X,Y):
    cols=list(zip(*Y))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in X]

def power(X,n):
    R=[[int(i==j) for j in range(16)] for i in range(16)]
    while n:
        if n&1: R=matmul(R,X)
        n>>=1
        if n: X=matmul(X,X)
    return R

def traces(A,B,n):
    sums=[]
    for k in (0,1):
        P=power(transfer(A,B,k),n)
        sums.append([sum(P[i][i] for i in range(16)),sum(P[i][FLIP[i]] for i in range(16))])
    return sums

def ratio(A,B,n):
    zs=traces(A,B,n)
    return F(zs[0][0]+zs[1][0]-zs[0][1]-zs[1][1],sum(sum(z) for z in zs))

def exp_upper(q,N=40):
    term=F(1); s=term
    for j in range(1,N+1):
        term*=q/j;s+=term
    nxt=term*q/(N+1)
    # successive ratios in the omitted series <= q/(N+2).
    assert q/(N+2)<1
    return s+nxt/(1-q/(N+2))

def direct_2cubed(A,B,k,m):
    coords=list(itertools.product(range(2),repeat=3))
    idx={x:i for i,x in enumerate(coords)}
    total=0; terms=0
    for u in itertools.product((-1,1),repeat=8):
        satisfied=0
        for x in coords:
            for d in range(3):
                y=list(x);y[d]=(y[d]+1)%2;y=tuple(y)
                sign=-1 if ((d==0 and x[0]==1 and k) or (d==2 and x[2]==1 and m)) else 1
                satisfied+=int(sign*u[idx[x]]*u[idx[y]]==1)
        total+=A**satisfied*B**(24-satisfied)
        terms+=1
    return total,terms

def emit(d):print(json.dumps(d,sort_keys=True))

if __name__=='__main__':
    emit({'id':'provenance','scope':'independent reconstruction from prose, not original script replay','baseline':'c04b5db83c1d8f2bdf0c2735df1235d62ce7164c','script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
    # Parallel-edge sanity: k=1 leaves exactly one satisfied time bond per pair.
    assert sorted(set(c_trans(u,1) for u in SPINS))==[2,4,6]
    # k=0 counts all eight oriented positive transverse bonds, including parallel pairs.
    assert min(c_trans(u,0) for u in SPINS)==0 and max(c_trans(u,0) for u in SPINS)==8
    A,B=3,2; zs=traces(A,B,2); checked=0
    for k,m in itertools.product((0,1),repeat=2):
        z,count=direct_2cubed(A,B,k,m)
        assert z==zs[k][m]
        checked+=count
        emit({'id':'2cubed-direct-v-transfer','k':k,'m':m,'exact_integer_partition':z,'direct_configs':count,'equal':True})
    assert checked==1024
    for J,x,n in [(F(3,10),F(183,100),6),(F(1,2),F(68,25),16),(F(3,4),F(9,2),46),(F(1),F(15,2),130)]:
        up=exp_upper(2*J)
        assert up<x
        r=ratio(x.numerator,x.denominator,n)
        b=r**n
        assert F(0)<=r<=F(1)
        assert b<F(1,40000)
        rp=ratio(x.numerator,x.denominator,n-2)
        bp=rp**(n-2)
        assert bp>=F(1,40000)
        emit({'id':'CI2-rational-strip','J':str(J),'x':str(x),'n':n,'exp_upper_below_x_exact':True,'exp_upper':float(up),'r':float(r),'b_upper':float(b),'gate_exact':True,'previous_even_n':n-2,'previous_b_upper':float(bp),'previous_gate_exact':False,'r_numerator_bits':r.numerator.bit_length(),'r_denominator_bits':r.denominator.bit_length(),'r_fraction_sha256':hashlib.sha256((str(r.numerator)+'/'+str(r.denominator)).encode()).hexdigest()})
    print('ALL_INDEPENDENT_RECONSTRUCTION_CHECKS_PASSED')
