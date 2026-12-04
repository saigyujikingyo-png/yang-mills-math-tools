"""Rational recomputation on binary frames. The only roots use outward integer brackets."""
from fractions import Fraction as F
from math import isqrt
import numpy as np
from analysis import data,ORDER


def root(x):
    unit=10**32
    n=isqrt(x.numerator*unit**2//x.denominator)
    return [F(n,unit),F(n+1,unit)]


def product(a,b):
    terms=[x*y for x in a for y in b]
    return min(terms),max(terms)


def interval(line,scale=(F(1),F(1))):
    n=len(line);mu=sum(line)/n
    variance=sum((x-mu)**2 for x in line)/(n*(n-1))
    radius=F(3154,1000)*root(variance)[1]
    a,b=product((mu-radius,mu+radius),scale)
    return a-F(1,10**9),b+F(1,10**9)


def report():
    ss,cc=data();out=[]
    for sib,(side,c) in enumerate(((4,F(53988,10**6)),(6,F(47070,10**6)))):
        def chains(a,offsets):
            return [[sum(F.from_float(float(f[j])) for f in chain)/len(chain) for j in offsets]
                    for chain in a[sib]]
        # The same six signed source entries, taken before whole-chain averaging.
        raw=chains(ss,[48,49,51,52,54,57])
        costs=chains(cc,[0,1,2,9+ORDER.index((0,0)),9+ORDER.index((0,1)),9+ORDER.index((1,1))])
        lo,hi=root(F(side));scale=(1/hi,1/lo)
        d=interval([v[5]-2*c*v[4]+c*c*v[2] for v in raw])
        for a,b in ((F(1),F(0)),(-F(17,16),F(1))):
            corr=interval([a*(x[2]-c*x[0])+b*(x[3]-c*x[1]) for x in raw],scale)
            def quad(row):return a*a*row[0]+2*a*b*row[1]+b*b*row[2]
            w=interval([quad(x[:3]) for x in costs]);h=interval([quad(x[3:]) for x in costs])
            cmin=0 if corr[0]<=0<=corr[1] else min(y*y for y in corr)
            cmax=max(y*y for y in corr)
            lower=cmin-max(0,d[1])*max(0,min(w[1],h[1]))
            upper=cmax-max(0,d[0])*max(0,h[0])
            assert lower<0<upper
            out.append(dict(side=side,word="M" if b==0 else "R_minus_17M_over_16",
                            outward_margin=list(map(float,(lower,upper))),D_floor=float(cmin/w[1])))
    return out
