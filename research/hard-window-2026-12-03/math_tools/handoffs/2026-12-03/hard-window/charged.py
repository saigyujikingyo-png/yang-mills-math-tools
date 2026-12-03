"""Rational intervals for charged cuts, orbit costs, and the path tangent."""
from fractions import Fraction as Q
from math import isqrt,factorial
from pathlib import Path
import json
here=Path(__file__).resolve().parent
def up(q,n=12):
    return -(-q*10**n//1)
def fmt(q,n=12,upper=False):
    a=up(q,n) if upper else int(q*10**n//1)
    return '%s.%s'%(a//10**n,str(a%10**n).zfill(n))
def bessel(x):
    # Independent continued fraction for I2/I1; x <= 36. Outward rounding.
    assert 0<x<=36
    s=10**24;lo=0;hi=s
    a=x.numerator;b=x.denominator
    for n in range(64,0,-1):
        d=2*(n+1)*b*s
        lo,hi=a*s*s//(d+a*hi),a*s*s//(d+a*lo)+1
    assert hi-lo<1000
    return Q(lo,s),Q(hi,s)
def radial(b):
    return b*max(1-Q(3,2)/b,Q(68,157))/(b+2)
def charge(a,b):
    p=bessel(a)[0];r=bessel(6*b)[1]
    u=radial(a);v=radial(b)
    assert 0<u<=v and 2*u>6*b/(3+a*(2*p+Q(2,3)))**2
    nonradial=8*b*(2-2*u*p+u*u-3/(3+b*(2*p+Q(2,3))))
    assert nonradial>0
    def f(z):return z*nonradial+16*v*v+48*z*z+128*z/a+128/a**2
    return f(r),f(Q(1))
def uniform():
    # The largest value lies next to 2. Interval covers, not point tests.
    records=[]
    for start,end,h in [(20000,20100,10000),(2010,6000,1000)]:
        vals=[charge(Q(i,h),Q(i+1,h)) for i in range(start,end)]
        m=max(x for x,y in vals);n=max(x+y for x,y in vals)
        assert m<Q(1451,10) and n<Q(3117,10)
        records.append([end-start,fmt(m,9,True),fmt(n,9,True)])
    # Tail for beta = 6+t. 144 - [136-98/(beta+2)+92/beta+128/beta^2].
    co=[392,816,166,8]
    for t in range(4):
        b=Q(6+t)
        assert (144-(136-98/(b+2)+92/b+128/b**2))*b*b*(b+2)==sum(v*t**i for i,v in enumerate(co))
    return dict(intervals=records,tail=co)
def operator():
    # Upper bound is 240 * (15/11)^(3/2) / exp(8/15).
    low=sum(Q(8,15)**j/factorial(j) for j in range(8))
    assert 240**2*Q(15,11)**3 < (Q(1121,5)*low)**2
    for b in map(Q,[2,3,6,8,12]):
        l=(b-Q(7,4))/(b+2)
        a=16*b*(1-l)**2+32*l*l+24+64/b+64/b**2
        assert a+56*l==112-Q(225)/(b+2)+64/b+64/b**2<=112
        assert 225*b*b-64*(b+1)*(b+2)==161*(b-2)**2+452*(b-2)+132
    return dict(exp_lower=str(low),global_upper='1121/5')
def sharp6(L,J):
    v=J*J+4*L*L
    s=10**22
    t=isqrt((v.numerator*s*s)//v.denominator)
    a,b=Q(t,s),Q(t+1,s)
    assert a*a<=v<b*b
    lo=2*L*L/(J+b);hi=2*L*L/(J+a)
    assert lo*(J+lo)<=L*L<=hi*(J+hi)
    return lo,hi
def box(row):
    b=Q(row['beta']);u=radial(b);r=1-1/(4*b)+1/(32*b*b)
    p=max(Q(68,157),1-Q(3,2)/b)
    base=r*(8*b*(1-2*u*p+u*u)+16*b*(1-p*p))+16*u*u+48*r*r+128*r/b+128/b**2
    assert base==Q(row['charged_cap'])
    s=1/(4+6*b);orig=2*(2*s+3*s/(3+12*b))/(3+12*b)
    a0,a1=sharp6(orig,base/b**2)
    assert int(row['6'][1])==int(a0*10**17)==int(a1*10**17)
    B,N=charge(b,b)
    R=6*b;z=(1-Q(3,2)/R)/R
    S=10**22;v=4*R*R+25;w=isqrt((v.numerator*S*S)//v.denominator)
    h=1/(Q(w+1,S)-2)
    assert z>h and (2+1/h)**2>v
    L=2*h*(2*z+3*h*z)
    lo,hi=sharp6(L,B/b**2)
    assert B<base and L>orig and lo>a1
    assert fmt(lo,17)==fmt(hi,17)
    return dict(beta=fmt(b,6),old_B=fmt(base,9,True),old_d1=fmt(a0,17),
                B=fmt(B,9,True),N=fmt(N,9,True),trial=fmt(B+N,9,True),full=fmt(2*B,9,True),
                d0=fmt(L),d1=fmt(lo,17),gain=fmt(lo/a1,6))
if __name__=='__main__':
    ref=json.loads((here.parent/'charged-inverse/bounds.json').read_text())
    print(json.dumps(dict(op=operator(),uniform=uniform(),rows=[box(r) for r in ref['rows']]),indent=2))
