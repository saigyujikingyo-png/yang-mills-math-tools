#!/usr/bin/env python3
"""Exact conditional orbit controls; not a Wilson Gibbs sampler."""
from fractions import Fraction as F
from itertools import product
import random, json

def prod(v):
    x=F(1)
    for y in v: x*=y
    return x

def orbit(p,m,s0):
    states=list(product((-1,1),repeat=len(p)))
    raw=[prod(p[i] if e==1 else m[i] for i,e in enumerate(s)) for s in states]
    z=sum(raw)
    return [(s,w/z,s0*prod(s)) for s,w in zip(states,raw)],z

def disagreement(x,y): return sum(a!=b for a,b in zip(x,y))

def rational_gate(u,v,t=F(1,2)):
    assert u>0 and v>=u*u and 0<t<1
    return 1-(1-t)**2*u*u/v*(t*u/(2+t*u))

def main():
    rng=random.Random(281208)
    cases=pairs=quads=0
    outer=[]
    for r in range(1,6):
        for j in range(4):
            p=[F(rng.randrange(1,12)) for _ in range(r)]
            m=[F(rng.randrange(1,12)) for _ in range(r)]
            s0=(-1)**j
            states,z=orbit(p,m,s0)
            xi=[(a-b)/(a+b) for a,b in zip(p,m)]
            chi=[1-x*x for x in xi]
            Q=sum(chi); g=s0*prod(xi)
            mn=ov=pgf=F(0)
            for a,b in product(states,repeat=2):
                w=a[1]*b[1]; n=disagreement(a[0],b[0])
                mn+=w*2*n; ov+=w*a[2]*b[2]; pgf+=w*F(2,3)**n
                pairs+=1
            assert mn==Q and ov==g*g==prod(1-x for x in chi)
            assert pgf==prod(1-x/6 for x in chi)
            if r<=3:
                x=F(0)
                for a,b,c,d in product(states,repeat=4):
                    x+=a[1]*b[1]*c[1]*d[1]*4*disagreement(a[0],b[0])*disagreement(c[0],d[0])
                    quads+=1
                assert x==Q*Q
            flip=[rng.choice((-1,1)) for _ in range(r)]
            pp=[a if f==1 else b for a,b,f in zip(p,m,flip)]
            mm=[b if f==1 else a for a,b,f in zip(p,m,flip)]
            changed,zz=orbit(pp,mm,s0*prod(flip))
            assert zz==z
            table={s:(w,sign) for s,w,sign in changed}
            for s,w,sign in states:
                assert table[tuple(a*f for a,f in zip(s,flip))]==(w,sign)
            outer.append((z*F(rng.randrange(1,10)),g,Q))
            cases+=1
    Z=sum(w for w,g,q in outer)
    e1=sum(w*q for w,g,q in outer)/Z
    e2=sum(w*q*q for w,g,q in outer)/Z
    ag=sum(w*abs(g) for w,g,q in outer)/Z
    controls=0
    for t in (F(1,4),F(1,2),F(3,4)):
        for margin in (F(1),F(3,4),F(1,2)):
            u,v=margin*e1,e2/margin
            assert ag<=rational_gate(u,v,t)
            actual=sum(w for w,g,q in outer if q>=t*u)/Z
            assert actual>=(1-t)**2*u*u/v
            controls+=1
    rare=[]; last_e=last_b=F(-1)
    for n in (2,4,8,16,32):
        r=n*n; t=1-F(1,r**3); p=F(1,n)
        ql,qh=r*(1-t*t),F(3*r,4)
        e=(1-p)*ql+p*qh; e2=(1-p)*ql*ql+p*qh*qh
        b=(1-p)*t**r+p*F(1,2)**r
        assert e>last_e and b>last_b and b<=rational_gate(e,e2)
        rare.append(dict(r=r,mean_Q=float(e),bias=float(b),moment_ratio=float(e*e/e2)))
        last_e,last_b=e,b
    # Same-I and unconditionally independent replica couplings are different.
    vals=[F(4,5),F(-4,5)]
    assert (sum(vals)/2)**2==0
    assert sum(x*x for x in vals)/2==F(16,25)
    # An odd source invalidates the unweighted orbit factorization.
    theta=F(3,5)
    assert ((1+theta)-(1-theta))/2==theta!=0
    # Balanced sign does not exclude an arbitrarily slow centered mode.
    for den in (10,100,1000):
        d=F(1,den); P=((1-d,d),(d,1-d))
        assert (P[0][0]-P[0][1],P[1][0]-P[1][1])==(1-2*d,-(1-2*d))
    q=(F(1,2)+F(1,16))/(1+F(1,2)*F(1,16))
    assert q==F(6,11)
    illustrative=F(1,1000000)+(1-F(1,1000000))*q**20
    assert illustrative<F(1,40000)
    return dict(status="PASS",scope="Exact finite rational identities; no actual Wilson moment estimate",
                cases=cases,pair_states=pairs,quadruple_states=quads,moment_controls=controls,
                rare_environments=rare,conditional_good_band_example=float(illustrative))
if __name__=="__main__": print(json.dumps(main(),indent=2,sort_keys=True))

