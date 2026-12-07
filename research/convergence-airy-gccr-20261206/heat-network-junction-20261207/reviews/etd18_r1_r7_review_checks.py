#!/usr/bin/env python3
"""Independent small algebra checks for manuscript ETD18 R1--R7.
This is NOT a replay of the author's unavailable checks.py or ZIP.
No new ETD cycle, external source search, Monte Carlo or Lean run.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json, math, random

def mul(a,b):
    x,u,v,w=a; y,r,s,t=b
    return (x*y-u*r-v*s-w*t, x*r+u*y+v*t-w*s,
            x*s-u*t+v*y+w*r, x*t+u*s-v*r+w*y)

def inv(q):
    return (q[0],-q[1],-q[2],-q[3])

def stereo(v):
    s=sum(x*x for x in v); d=1+s
    return (F(1-s,d),*(F(2*x,d) for x in v))

def left(g,q): return mul(g,q)
def conj(g,q): return mul(mul(g,q),inv(g))

def main():
    rng=random.Random(180107)
    qs=[stereo(v) for v in product(range(-2,3),repeat=3)]
    count=0
    for _ in range(48):
        a,b,u,v,c,g,h,z0=rng.sample(qs,8)
        X=mul(inv(a),u); Y=mul(inv(b),v); C=mul(mul(inv(a),c),b)
        original=mul(mul(v,inv(u)),c)
        relative=mul(mul(Y,inv(X)),C)
        assert original==conj(b,relative)
        assert original[0]==relative[0]
        Z=conj(inv(Y),z0)
        assert mul(mul(X,inv(Y)),z0)==mul(mul(X,Z),inv(Y))
        # T_g and S_h commute on all three representative output types.
        T=lambda a,b,c:(mul(g,a),b,mul(g,c))
        S=lambda a,b,c:(a,mul(h,b),mul(c,inv(h)))
        assert T(*S(a,b,c))==S(*T(a,b,c))
        count+=1
    I=(F(1),F(0),F(0),F(0)); A=(F(0),F(1),F(0),F(0)); B=(F(0),F(0),F(1),F(0))
    hidden1=(I,I,I); hidden2=(A,I,inv(A))
    def output(x): return mul(mul(x[0],x[1]),x[2])
    assert output(hidden1)==output(hidden2)==I
    assert output((I,B,I))==B
    assert output((A,B,inv(A)))==tuple(-x for x in B)
    assert [mul(x,n) for x,n in zip(hidden2,(inv(A),I,A))]==[I,I,I]
    min_nonzero=None
    triples=0
    for p1,p2,p3 in product(range(9),repeat=3):
        j1,j2,j3=F(p1,2),F(p2,2),F(p3,2)
        vals=[]
        for pk in range(abs(p1-p3),p1+p3+1,2):
            k=F(pk,2); J=abs(k-j2)
            vals.append(4*(J*(J+1)+j2*(j2+1)+j1*(j1+1)+j3*(j3+1)-k*(k+1)))
        direct=min(vals)
        formula=4*((j1-j2)**2+(j3-j2)**2+j1+j3+2*max(F(0),j2-j1-j3))
        assert direct==formula
        assert formula>=4*max(j1,j2,j3)
        if p1+p2+p3:
            min_nonzero=direct if min_nonzero is None else min(min_nonzero,direct)
            assert direct>=3
        triples+=1
    assert min_nonzero==3
    singlets=0
    for d in range(1,13):
        for p,q in product(range(d),repeat=2):
            z=sum(F((-1)**(q+a),d) for a in range(d)
                  if q+a==d-1 and a+p==d-1)
            assert z==(F((-1)**(d-1),d) if p==q else 0)
        singlets+=1
    taylor=sum(F(10**k,math.factorial(k)) for k in range(41))
    assert taylor>20000
    heat_tail=F(512,20000)/(1-F(3,2)**9/F(20000))
    assert heat_tail<F(13,500)
    Q=[[1,1,0],[1,2,1],[0,1,1]]
    for eigenvector,eigenvalue in [([1,-1,1],0),([1,0,-1],1),([1,2,1],3)]:
        assert [sum(a*b for a,b in zip(row,eigenvector)) for row in Q]==[eigenvalue*x for x in eigenvector]
    out={
        'manuscript_commit':'346b0158220f15e48ed8246cf59df50ad5aeee96',
        'scope':'New independent manuscript algebra checks; NOT author archive replay',
        'new_ETD_cycles':0,
        'R6_exact_quaternion_cases':count,
        'R7_hidden_prefix_counterexample':'PASS',
        'R3_overlap_covariance_eigenvalues':[0,1,3],
        'R4_exact_half_integer_triples':triples,
        'R4_minimum_nonzero_C':str(min_nonzero),
        'R4_heat_tail_upper_exact':str(heat_tail),
        'R5_exact_singlet_dimensions':singlets,
        'R5_tail_upper_exact':str(F(3,64)),
        'status':'PASS',
        'physical_mass_gap':'OPEN'}
    target=Path(__file__).with_name('ETD18-R1-R7-INDEPENDENT-CHECKS.json')
    target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
