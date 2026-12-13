"""Independent geometric counts. Public rational API and exact small checks."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from itertools import product
import json

SCALE=10**12


def asq(x):
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    assert a*a==x.numerator and b*b==x.denominator
    return F(a,b)


def lower(x):
    return int(SCALE*x)


@lru_cache(None)
def score(t,k):
    if not isinstance(t,F) or t<=-1 or type(k)!=int or k<0:
        raise ValueError("need a rational tilt > -1 and a nonnegative failure count")
    a=F(1)
    for j in range(1,k+1):
        a*=1+t/j
    return a


def ratio_root(known_root,positive,negative):
    """For Q/P=known_root^2 prod positive rates / prod negative rates.

    positive and negative are lists of lists of independent failure counts.
    Use exactly one predetermined group per acceptance probability.
    """
    q=F(known_root)
    if q<=0:
        raise ValueError("positive root required")
    for eps,groups in ((1,positive),(-1,negative)):
        for group in groups:
            if not group:
                raise ValueError("empty repeat list")
            t=F(-eps,2*len(group))
            for k in group:
                q*=score(t,k)
    return q


def bounded(y):
    if y<0:
        raise ValueError("negative ratio root")
    return 2*y/(1+y)


def checks():
    n=0
    for t in (F(-1,2),F(1,2),F(-1,4),F(1,4),F(1,6),F(-1,6)):
        for j in range(77):
            v=score(t,j)
            assert v*v<=score(2*t+t*t,j)
            if t>=F(-1,4):
                # Factorwise comparison used before taking the geometric sum.
                if j:
                    r=(1+t/j)**2/(1+2*t/j)
                    assert r==1+t*t/(j*(j+2*t))
                    assert r<=1+t*t/(j*(j-F(1,2)))
            assert v>0
            n+=1
    total=0
    for d in (1,2,3):
        for sgn in (-1,1):
            t=F(sgn,2*d)
            for r in (F(1,2),F(4,5),F(17,18)):
                a=r**(2*d)
                q=1-a
                cut=128
                s=sum(a*q**i*score(t,i) for i in range(cut))
                goal=r**(-sgn)
                assert s<=goal
                # L_t(i) <= i+1 by the product formula.
                assert goal<=s+q**cut*(cut+1+q/a)
                total+=1
    # A paired proposal. Forward and reverse use true positive rates,
    # not plug-in reciprocals of empirical success frequencies.
    m=[F(9,25),F(16,25)]
    p,q=F(9,16),F(1,4)
    L=24
    nr=0
    true=lb=mass=F(0)
    for i in (0,1):
        a,b=(p,q) if i==0 else (q,p)
        root=asq((m[1-i]/m[i])*(b/a))
        z=asq(m[1-i]/m[i])
        true+=m[i]*z
        for j,k in product(range(L),repeat=2):
            wt=m[i]*a*b*(1-a)**j*(1-b)**k
            y=ratio_root(root,[[j]],[[k]])
            lb+=wt*bounded(y)
            mass+=wt
            nr+=1
    assert true==F(24,25)
    # Omitted paths are scored zero. Full biased expectation is between
    # lb and lb+2*(1-mass), and is bounded above by the true affinity.
    assert (lb+2*(1-mass))**4>=p*q*true**4 and lb<true
    assert lb+2*(1-mass)<true
    return dict(scale=SCALE,coefficient_tests=n,truncation_tests=total,paired_paths=nr,
                retained_mass_low=lower(mass),bounded_lower=lower(lb),
                bounded_upper=lower(lb+2*(1-mass))+1,genuine=lower(true))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(checks(),indent=2))
