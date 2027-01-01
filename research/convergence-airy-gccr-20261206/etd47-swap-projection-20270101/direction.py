"""DC1--2. Exact direction prices on a changing path of reversible kernels."""
from fractions import Fraction as F
from math import isqrt


def check(ok,tag):
    if not ok:
        raise ValueError(tag)


def upper_sqrt(x):
    check(type(x) in (int,F) and x>=0,"nonnegative exact square")
    d=1<<96
    i=isqrt(int(x*d*d))
    return F(i+(i*i<x*d*d),d)


def price(m,upper,lower):
    """Inputs are functions on even lags, supplying outward covariance bounds."""
    check(type(m) is int and m>=0,"integer truncation required")
    e=sum(upper(2*i)-lower(2*m+2*i) for i in range(1,m+1))
    check(type(e) in (int,F) and e>=0,"invalid energy upper")
    return e,upper_sqrt(upper(4*m+2))


def lower_factor(D,E,R):
    check(all(type(x) in (int,F) and x>=0 for x in (D,E,R)),"prices")
    b=1-D-R
    if b<=0 or b*b<=E:
        return F(0)
    return max(F(0),F(b-upper_sqrt(E*(1+E-b*b)),1+E))


def trial(n,r,m):
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def u(t):
        return ((1-t*t)/(1+t*t),2*t/(1+t*t))
    path=[u(F(1,4)+F(7*j,20*n)) for j in range(n+1)]
    v=path[0]
    D=E=R=F(0)
    for j in range(n):
        p,q=path[j:j+2]
        c=dot(p,q)
        D+=1-c
        if j==0:
            continue
        def apply(w):
            return tuple(r*a+(1-r)*b*dot(p,w) for a,b in zip(w,p))
        d=tuple(a-c*b for a,b in zip(q,p))
        cov=lambda k:(1-c*c)*r**k
        e,res=price(m,cov,cov)
        vec=apply(d)
        phi=[F(0),F(0)]
        for _ in range(m):
            phi=[a+b for a,b in zip(phi,vec)]
            vec=apply(apply(vec))
        L=[a-b for a,b in zip(phi,apply(apply(phi)))]
        check(dot(L,phi)==e and dot(vec,vec)==cov(4*m+2),"direction prices")
        # Spectator frozen in a two-state space, stationary amplitude (3/5,4/5).
        extra=[F(3,5),F(4,5)]
        lifted=[tuple(s*x for x in d) for s in extra]
        for k in range(6):
            check(sum(dot(row,d)*s for row,s in zip(lifted,extra))==cov(k),"spectator")
            lifted=list(map(apply,lifted))
        v=apply(v)
        E+=e
        R+=res
    f=dot(path[-1],v)
    check(max(0,1-f-D-R)**2<=E*(1-f*f),"DC1")
    lb=lower_factor(D,E,R)
    check(0<=lb<=f<=1,"lower factor")
    return lb


if __name__=="__main__":
    trials=[trial(n,r,m) for n in (2,6,12) for r in (F(0),F(1,2),F(9,10),F(1))
            for m in (0,2,5)]
    check(trial(12,F(1,2),5)>F(9,10),"nontrivial fixture")
    print("DC PASS |",len(trials),"ordered rational paths | frozen spectator")

