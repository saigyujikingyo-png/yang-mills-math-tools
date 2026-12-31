"""Finite checks for Classes K1–K3. Standard library, exact Q[i]."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import log, cos, sin, tan, pi, exp
from random import Random

def const_filter():
    # z_i = A_i w + b_i, with repeated and coincident-at-node lines.
    # d zero deliberately removed before comparing both tests.
    rng=Random(244713)
    n_all=n_weak=n_strong=n_trap=0
    cases=[[(0,i) for i in range(5)]+[(1,7)],[(0,0)]*3,[(1,i) for i in range(3)]]
    for _ in range(230):
        cases.append([(rng.randrange(3),rng.randrange(6)) for j in range(rng.randrange(2,10))])
    for raw in cases:
        r=len(raw)
        lines=set(raw)
        truth={c-b for a,b in lines for d,c in lines if a==d and b!=c}
        def diffset(t):
            roots={a*t+b for a,b in raw}
            return {y-x for y in roots for x in roots if y!=x}
        D=set.intersection(*(diffset(t) for t in range(-(r*r//2),r*r+1-r*r//2)))
        assert D==truth
        n_all+=r*r+1
        counts=Counter(a for a,b in lines)
        c={(a,b):sum((a,b+d) in lines for d in D) for a,b in lines}
        assert all(c[a,b]==counts[a]-1 for a,b in lines)
        weak=sum(c.values())>=2*len(lines)
        strong=min(c.values())>=2
        assert strong==(min(counts.values())>=3)
        assert not strong or weak
        n_weak+=weak
        n_strong+=strong
        n_trap+=weak and not strong
    assert n_trap>0 and n_strong>0
    return n_all,n_weak,n_strong,n_trap

def qmul(u,v):
    return (u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0])

def norm(u):
    return qmul(u,(u[0],-u[1]))[0]

def mulpoly(f,g):
    ret=[(F(0),F(0))]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            u,v=ret[i+j]
            p,q=qmul(x,y)
            ret[i+j]=(u+p,v+q)
    return ret

def evalpoly(f,z):
    u=(0,0)
    for v in reversed(f):
        a,b=qmul(u,z)
        u=(a+v[0],b+v[1])
    return u

def triple():
    # lift R=z^2+w*z-w^2-1, whose branches are generally not rational
    count=0
    for b,c in product(range(1,6),repeat=2):
        h,o=F(b,2),F(c,3)
        for w in range(-4,5):
            def R(x,y):
                a,b=qmul((x,y),(x+w,y))
                return [(a-w*w-1,b),(w+2*x,2*y),(1,0)]
            r=R(0,0)
            p=mulpoly(r,mulpoly(R(h,o),R(h,-o)))
            assert all(y==0 for x,y in p)
            for z in range(-3,6):
                assert evalpoly(p,(z,0))==(evalpoly(r,(z,0))[0]*norm(evalpoly(r,(z+h,o))),0)
                count+=1
    return count

def phase():
    # Floating check only. The analytic sign of the derivative is in Classes.
    a,b=2*pi/3,pi
    for _ in range(55):
        x=(a+b)/2
        if -x*tan(x)-log(-2*cos(x))>0:
            a=x
        else:
            b=x
    h=log(-2*cos(x))/x
    assert 0.2<h<0.3
    assert abs(1+2*exp(-h*x)*cos(x))<1e-13
    assert abs(2*exp(-h*x)*(-h*cos(x)-sin(x)))<1e-13
    assert abs(2*exp(-h*x)*((h*h-1)*cos(x)+2*h*sin(x))-1-h*h)<1e-13
    for j in range(10001):
        z=F(j,500)
        assert 1+2*exp(-h*z)*cos(z)>-1e-14
    return x,h

if __name__=='__main__':
    print("resultant samples, weak, strong, weak alone",*const_filter())
    print("rational three factors",triple())
    print("phase (floating only)",*phase())
