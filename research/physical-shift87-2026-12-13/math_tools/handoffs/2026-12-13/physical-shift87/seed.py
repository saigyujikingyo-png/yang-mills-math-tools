"""Rational checks for NOSEED and CUBIC. No magnetic data or physical premise."""
from fractions import Fraction as F
from itertools import product


def weaker():
    assert 2*F(87,100)**3-1>F(100,4*87)
    b=F(1264,1000)
    c=F(949,1000)
    assert b**80>2**27 and c**40*8<1
    bounds=[100,189,191,195,200]
    for l,r in zip(bounds,bounds[1:]):
        x=F(l,100)
        y=F(r,100)
        # (1+2 ((D*-1)/2)^(1/3)) * c > W2 follows by squaring
        # after isolating D*-1. Replace D*-1 by max(1/3,(x-1)^(17/2)).
        hi=b*b+(y-b)**2
        threshold=2*((hi/c-1)/2)**3
        assert threshold**2<max(F(1,9),(x-1)**17)


def topology():
    # Reflection signs are the two independent coordinates of lifts in Z/4.
    lift=list(product([1,3],repeat=2))
    for w in lift:
        assert {((a*w[0])%4,(b*w[1])%4) for a,b in product([-1,1],repeat=2)}==set(lift)
    # Triple counts with one or two electric minus labels.
    for k in range(4):
        chars=[a*b for a,b,c in product([-1,1],repeat=3) if [a,b,c].count(-1)==k]
        assert (len(chars),sum(chars))==((3,-1) if k in (1,2) else (1,1))


def sharp():
    # p_*=1-3 sqrt(3)/8. The positive square root lies in this interval.
    lo=F(350480947,10**9)
    hi=lo+F(1,10**9)
    assert (1-lo)**2>F(27,64)>(1-hi)**2
    assert (4*F(273,1000))**8>2
    # Synthetic feasible tables for the relaxed moment step.
    n=0
    for a,b,c,d in product(range(9),repeat=4):
        if a==0 or a<max(b,c,d):
            continue
        z=a+b+3*(c+d)
        l,h=[F(a,z),F(b,z)],[F(c,z),F(d,z)]
        p=sum(x*x for x in l)+3*sum(x*x for x in h)
        for m in (2,3,4,5,9):
            lm=sum(x**m for x in l)
            hm=sum(x**m for x in h)
            assert hm<=F(1,4)**m
            if not 0<=lm-hm<=F(1,4)**(m-1):
                continue
            assert p**(m-1)<=2*F(1,4)**(m-1)
            if m==2:
                assert p<hi
            n+=1
    assert n>100
    return n


def check():
    weaker()
    topology()
    print("magnetic reflection signs, four rational segments, electric tables",sharp())


if __name__=="__main__":
    check()
