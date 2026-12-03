"""Exact discrete audits, plus a separate check of Bessel asymptotics."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
from math import log
from collections import Counter
import json
from budget import budget
from tilt import audit
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def rank_checks():
    checks=0
    for n in range(1,8):
        for seq in combinations_with_replacement((1,2,5,25),n):
            p=[F(v,sum(seq)) for v in reversed(seq)]
            for Q,M in product((1,2,5,10),(2,3,5)):
                bad=sum(x for i,x in enumerate(p,1) if M*i<=n and Q*p[M*i-1]>=x)
                B=sum(min(x,Q*y) for x,y in zip(p,p[M-1::M]))
                f=sorted(set([0,*p,*(x*Q for x in p)]))
                L=sum((b-a)*min(sum(x>=b for x in p),F(sum(Q*x>=b for x in p),M))
                      for a,b in zip(f,f[1:]))
                assert 0<=bad<=B<=L
                for k in range(1,M//2+1):
                    BK=sum(min(x,Q*y) for x,y in zip(p,p[k-1::k]))
                    assert L<=BK+F(k-1,M)
                if p==[F(2,3),F(1,3)] and (Q,M)==(2,3):
                    assert L==F(4,9) and not B and L>B+F(1,M)
                good=[x for i,x in enumerate(p,1) if M*i>n or Q*p[M*i-1]<x]
                r=[max([x for x in good if x<=Q*y]+[0]) for y in p]
                assert sum(r)<=M
                assert all(x<=p[i//M] for i,x in enumerate(r))
                checks+=1
    return checks


def cover_checks():
    cases=0
    for nums in ((1,),(2,1),(9,4,3,2),(11,9,9,3,1),(17,5,1,1,1,1)):
        p=[F(x,sum(nums)) for x in nums]
        n=len(p)
        for Q, M in product((1,3,11),(2,3,7)):
            bad=sum(x for i,x in enumerate(p,1) if i*M<=n and Q*p[i*M-1]>=x)
            for ind in product((0,1),repeat=n):
                cov=sum(max([x for x,j in zip(p,ind) if j and x<=Q*y]+[0]) for y in p)
                assert bad<=sum(x for x,k in zip(p,ind) if not k)+cov/M
                cases+=1
    return cases


def trial_checks():
    counts=0
    for nums in ((1,),(1,1,1),(5,2,1),(17,11,3,3,1)):
        p=[F(x,sum(nums)) for x in nums]
        for h in (1,2,3):
            r=2*h
            rows=[[k,str(sum(x**r for x in p[k:]))] for k in range(len(p)+1)]
            tails=[[k,str(sum(p[k:]))] for k in range(len(p)+1)]
            for Q,M in product((2,3,9),(2,8,128)):
                params=dict(Q=Q,M=M,h=h,trials=rows,tails=tails,low=-12,high=12)
                reply=budget(params,True)
                bad=sum(x for i,x in enumerate(p,1) if M*i<=len(p) and Q*p[M*i-1]>=x)
                assert F(reply["bad_probability_cap"])>=bad
                for j,side,k,u in reply["schedule"]:
                    t=F(2)**j
                    def cost(t):
                        v=min(k+F(R)/t**r for k,R in rows)
                        assert v==sum(min(1,(x/t)**r) for x in p)
                        return v
                    assert t*min(cost(2*t),cost(2*t/Q)/M)<=F(u)<=t*min(cost(t),cost(t/Q)/M)
                counts+=1
    return counts


def strong(N):
    # β=1/1024, 128 e (exp β - 1) < 352/1023 < 1/2.
    assert F(352,1023)<F(1,2)
    s=F(N**4,2*2**(4*N))
    assert 2**N*s < 1-s
    return dict(M=N*N,Q=2**N,h=1,low=-4*N,high=2*N,
                tails=[[1,str(s)]],trials=[[1,str(s*s)]])


def signs():
    # Incidence parity and the effect of an edge flip on a plaquette column.
    cycles=Counter()
    for bits in product((0,1), repeat=12):
        # Cube graph, bipartition is by parity of binary coordinates.
        edges=[(i,i^(1<<j)) for i in range(8) for j in range(3) if not i&(1<<j)]
        if any(sum(w for e,w in zip(edges,bits) if x in e)%2 for x in range(8)):
            continue
        assert sum(l*(l+2) for l in bits)%2==0
        cycles[sum(bits)]+=1
    assert sum(cycles.values())==32
    return [[k,cycles[k]] for k in sorted(cycles)]


def numerical():
    from scipy.special import ive
    worst=0.
    for x in (8,16,32,64,128,256,512):
        for l in range(1, min(60,int(x)+8)):
            value=-x*log(ive(l+1,x)/ive(1,x))
            leading=l*(l+2)/2*(1+.5/x)
            worst=max(worst,abs(value-leading)*x*x/(l+1)**4)
            assert value>=l and worst<1
    return worst


def data():
    demos=[]
    for n in (8,16,32,64):
        obj=strong(n)
        ans=F(budget(obj)["total"])
        assert ans<F(3,n)
        demos.append([n,float(ans)])
    return dict(rank=rank_checks(),cover=cover_checks(),trials=trial_checks(),
                cube=signs(),tilt=audit(),strong=demos,bessel_float_max=numerical())


if __name__=="__main__":
    print(json.dumps(data(),indent=2))
