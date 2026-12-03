"""Integer interval audit of the electric score. No special function library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json

S=10**70
def bounds(x):
    t=x.numerator*S//x.denominator
    return Q(t,S),Q(t+1,S)

@lru_cache(None)
def ratios(x):
    # R_n=I_{n+1}/I_n, 0<R_320<1. Each backward step is decreasing.
    a,b=x.numerator,x.denominator
    lo,hi=0,S
    v=[None]*320
    for n in range(319,0,-1):
        t=2*(n+1)*b*S
        lo,hi=a*S*S//(t+a*hi),a*S*S//(t+a*lo)+1
        if n<=48:
            assert 0<lo<=hi<S and hi-lo<100
            v[n]=(Q(lo,S),Q(hi,S))
    return v

def logsmall(x):
    assert 1<=x<=2
    # atanh series, fixed-point outward rounding in all products
    p=(x-1)/(x+1)
    a=p.numerator*S//p.denominator;b=a+1
    a2,b2=a*a//S,b*b//S+1
    lo=hi=0
    for i in range(1,104,2):
        lo+=2*a//i;hi+=2*b//i+1
        a,b=a*a2//S,b*b2//S+1
    # 2*z^105/(105*(1-z^2)) < 3*z^105
    return Q(lo,S),Q(hi+3*b,S)

l2,h2=logsmall(Q(2))
def log(x):
    if x<1:
        a,b=log(1/x)
        return -b,-a
    e=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    x/=2**e
    while x>=2:x/=2;e+=1
    a,b=logsmall(x)
    return a+e*l2,b+e*h2

def score(b,l):
    x,y=ratios(b)[1]
    u,v=ratios(b)[l+1]
    lo,hi=l+b*(u-y),l+b*(v-x)
    A=l*(l+2)
    ds=A-(l+2+b*(v+y))*hi
    dt=A-(l+2+b*(u+x))*lo
    assert lo>0 and dt<0 and ds+2*lo>0 and lo>=l-b
    # D >= A / S, D <= 2 A / S, D <= A/(S-5) in the large S regime
    from math import isqrt
    def root(z):
        v=isqrt(z.numerator*S*S//z.denominator)
        return Q(v,S),Q(v+1,S)
    a1,a2=root(b*b+1);b1,b2=root(b*b+(l+1)**2)
    assert (a1+b1)*lo>=A and (a2+b2)*hi<=2*A
    if a1+b1>=10:assert (a2+b2-5)*hi<=A
    return lo,hi

def rate(b,t):
    x=ratios(b);y=ratios(b*t)
    p=q=Q(1)
    for j in range(1,36):
        a,c=x[j];u,v=y[j]
        p=bounds(p*u/c)[0];q=bounds(q*v/a)[1]
        assert 0<p<=q
        yield p,q

def main():
    shifts=[Q(1,2),Q(3,5),Q(19,20),Q(99,100),Q(21,20),Q(8,5),Q(2),Q(65,64)]
    counts=cases=soft=rest=0
    for b in [Q(1,4),Q(1),Q('2.299188'),Q('2.510363'),Q(4),Q(16),Q(32),Q(125)]:
        d={t:list(rate(b,t)) for t in shifts}
        for l in range(1,36):
            u,U=score(b,l);counts+=1
            h,H=d[Q(1,2)][l-1]
            for t in shifts:
                a,c=d[t][l-1]
                low=log(a)[0];high=log(c)[1]
                w=(1-t**-2)/2
                assert low>w*(U if w<0 else u)
                assert high<log(t)[1]*(u if t<1 else U)
                cases+=1
                if t<1:
                    delta=1-t
                    assert -high>delta*U and -low<(delta+6*delta**2)*u
                    gap=max(abs(a-1+2*delta*(1-H)),abs(c-1+2*delta*(1-h)))
                    assert gap<=3*delta*(u+u*u)
                    soft+=1
                else:
                    assert t!=2 or low>3*U/8
                    rest+=1
    return dict(score_boxes=counts,ratio_boxes=cases,soft_boxes=soft,increase_boxes=rest,
                input_grid=1960,additional=cases-1960,continued_fraction_depth=320,
                rounding_digits=70,log_odd_terms=52)
if __name__=='__main__':print(json.dumps(main(),indent=2))
