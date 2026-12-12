"""Exact interval checks for DEFECT (8) and WIND (13)-(15)."""
from fractions import Fraction as F
from functools import lru_cache

K=F(".024848")
D=10**14


def floor(x):
    return F(int(x*D),D)


def ceil(x):
    return F(-((-x.numerator*D)//x.denominator),D)


@lru_cache(None)
def t_interval(x):
    assert 0<x<=6
    def reduced(n):
        # I_n = (x/2)^n / n! times a positive series.
        t=s=F(1)
        for j in range(1,26):
            t*=x*x/(4*j*(j+n))
            s+=t
        z=x*x/(4*26*(26+n))
        assert 0<z<1
        return s,s+t*z/(1-z)
    a,b=reduced(1)
    c,d=reduced(2)
    return floor(x*c/4/b),ceil(x*d/4/a)


def vacancy(t):
    r=4*t**6
    return min(4*r/(F(7,4)+4*r),4*r/(1+13*r),F(1,4))


def field(a,b):
    l=t_interval(a)[0]
    r=t_interval(b)[1]
    assert 0<l<=r<1
    h=max(F(0),1/r-3/a-r)
    return floor(l+h*vacancy(l))


def moments(v,b):
    low=v**4
    upper=4 if b is None else min(4,1+18*b*K*v)
    # upper / low bounds G/C. The numerator alone does not bound G.
    return low,((upper/low)**2+15)/48


@lru_cache(None)
def qlimits(P):
    assert F(1,2)<P<1
    bounds=[]
    for s in (F(1),F(1,3)):
        lo=0
        hi=D
        while lo+1<hi:
            mid=(lo+hi)//2
            q=F(mid,D)
            if 1+s*q*q>=P*(1+q)**2:
                lo=mid
            else:
                hi=mid
        q=F(hi,D)
        assert 0<q<1 and 1+s*q*q<P*(1+q)**2
        bounds.append(q)
    return bounds


def margins(v,b,P):
    c,h=moments(v,b)
    q,r=qlimits(P)
    y=1-F("1.22")*q*q/c
    return (y,y*y-(1+q/6)**2*q*h/2,
            1-(1+r/3)**2*r*h-F(116,81)*r**4/c**2)


def cover(a,b,P,d=0):
    assert d<32
    margin=min(margins(field(a,b),b,P))
    if margin>0:
        return 1,margin
    c=(a+b)/2
    n,u=cover(a,c,P,d+1)
    m,v=cover(c,b,P,d+1)
    return n+m,min(u,v)


def run():
    x,y=F('12.71779788'),F('12.71779790')
    assert (x-4)**2<76<(y-4)**2 and y**3<K*(x+4)**3*(x+5)
    assert F('1.22')**2>16*F(15,162)
    for a,b in ((0,F(1,2)),(F(1,2),1)):
        f=lambda t:6+9*t-18*t*t+10*t**3
        g=lambda t:9-36*t+30*t*t
        bern=(f(a),f(a)+(b-a)*g(a)/3,f(b)-(b-a)*g(b)/3,f(b))
        assert max(bern)==(F(15,2) if a==0 else F(29,4))
    for point,minimum in [('2.299188','.5093503'),('2.510363','.5444570')]:
        a=F(point)
        u=field(a,a)
        assert u>F(minimum)
        print('point',point,'u lower',float(u))
    for threshold,p in [('1.878','.94345'),('1.9171','.93672'),
                        ('2.1','.90'),('2.299188','.8521'),
                        ('2.510363','.7995')]:
        a=F(threshold)
        P=F(p)
        n,m=cover(a,F(5),P)
        m=min(m,*margins(t_interval(F(5))[0],None,P))
        assert m>0
        print('beta >=',threshold,'purity <',p,'pieces',n+1,'minimum margin',float(m))


if __name__=='__main__':
    run()
