"""Exact subcoupling tests. All comparisons use fractions and outward square roots."""
from fractions import Fraction as Q
from math import comb, isqrt
from itertools import product
from collections import Counter
from random import Random
from pathlib import Path
import json
import sys

SCALE=10**18


def need(ok,reason):
    if not ok:
        raise ValueError(reason)


def down(x,s=SCALE):
    x=Q(x)
    return Q(x.numerator*s//x.denominator,s)


def up(x,s=SCALE):
    return -down(-x,s)


def sqlo(x,s=SCALE):
    x=Q(x)
    need(x>=0,"negative square root")
    return Q(isqrt((x.numerator*s*s)//x.denominator),s)


def show(x):
    return str(down(x))


def gates(H):
    """H maps a rational success fraction to its probability."""
    rows=sorted((Q(x),Q(p)) for x,p in H.items() if p)
    need(all(0<=x<=1 and p>0 for x,p in rows) and sum(p for x,p in rows)==1,"bad law")
    h=sum(x*p for x,p in rows)
    b=Q(H.get(Q(0),0))
    B=Q(0)
    prev=cum=Q(0)
    left=h
    low=[]
    for x,p in rows:
        B+=(x-prev)*max(Q(0),h-2*cum)
        cum+=p
        prev=x
        take=min(left,p)
        if take>0:
            low.append((x,take))
            left-=take
    need(left==0,"submass")
    B2=A=Q(0)
    # Match the bottom h quantiles to each other in reverse order.
    if low:
        i,j=0,len(low)-1
        l,r=low[i][1],low[j][1]
        done=Q(0)
        while done<h:
            w=min(l,r)
            B2+=min(low[i][0],low[j][0])*w
            A+=sqlo(low[i][0]*low[j][0])*w
            l-=w
            r-=w
            done+=w
            if done<h and not l:
                i+=1
                l=low[i][1]
            if done<h and not r:
                j-=1
                r=low[j][1]
    need(B2==B and B<=A+Q(1,SCALE) and A<=h,"two quantile implementations")
    return h,b,B,max(B,A)


def binom(H,n):
    need(isinstance(n,int) and n>0,"number of attempts")
    D=Counter()
    for p,w in H.items():
        for k in range(n+1):
            D[Q(k,n)]+=Q(w)*comb(n,k)*Q(p)**k*(1-Q(p))**(n-k)
    return D


def trials(H,n):
    h,b,B,A=gates(binom(H,n))
    floor=max(0,h-2*b)/n
    need(B>=floor,"zero root gate")
    return dict(n=n,h=show(h),b_upper=str(up(b)),simple=show(floor),overlap=show(B),affinity=show(A))


def example():
    low={Q(1,9):Q(1)}
    fail={Q(1):Q(2,3),Q(0):Q(1,3)}
    wrong=binom({Q(2,3):Q(1)},4)
    need(gates(wrong)[2]>0 and gates(binom(fail,4))[2]==0,"label counterexample")
    return dict(uniform_ninth=[trials(low,n) for n in (1,8,16,25,32,64)],
                one_block_frozen=trials(fail,4),
                wrong_redraw_label=show(gates(wrong)[2]),
                continuous_scorer=[show(x) for x in gates(low)])


def arbitrary(seed=133045):
    """Non-invariant finite laws, permuted signs, nonoptimal moves and pooled measurements."""
    rng=Random(seed)
    summary=Counter()
    for rep in range(112):
        d=rng.randrange(4,18)
        steps=[rng.randrange(1,d) for _ in range(3)]
        weights=[rng.randrange(1,30) for _ in range(d)]
        if rep%2:
            weights=[max(1,x//4)*5+rng.randrange(3) for x in weights]
        t=sum(weights)
        H=Counter()
        for b,s,x in product(steps,(-1,1),range(d)):
            a=Q(min(weights[x],weights[(x+b*s)%d]),weights[x])
            if rep%4==0:
                a*=Q(rng.randrange(3,7),6)
            H[a]+=Q(weights[x],6*t)
        O=F=Q(0)
        for pm in product((-1,1),repeat=3):
            v=sum(b*c for b,c in zip(steps,pm))
            for x in range(d):
                u,y=weights[x],weights[(x+v)%d]
                O+=Q(min(u,y),8*t)
                F+=sqlo(u*y)/(8*t)
        for law in (H,binom(H,1),binom(H,3),binom(H,5)):
            h,b,B,A=gates(law)
            need(B<=O and A<=F+Q(1,SCALE),"finite comparison")
            summary["sign_permutation_comparisons"]+=1
            summary["strictly_positive_certificate"]+=int(B>0)
    return dict(summary)


def external(path):
    table=json.loads(Path(path).read_text())
    need(isinstance(table,list) and len(table)>1 and all(type(i) is int and i>=0 for i in table),
         "JSON must be an integer frequency list, including zero counts")
    den=sum(table)
    need(den>0,"empty sample")
    n=len(table)-1
    law={Q(k,n):Q(w,den) for k,w in enumerate(table)}
    h,b,B,A=gates(law)
    return dict(mass=den,n=n,h=str(h),b=str(b),simple=str(max(0,h-2*b)/n),
                overlap=str(B),affinity_down=str(A),scope="input table only")


if __name__=='__main__':
    if len(sys.argv)==2:
        result=external(sys.argv[1])
    else:
        result=dict(calibration=example(),finite=arbitrary())
    print(json.dumps(result,indent=2,sort_keys=True))
