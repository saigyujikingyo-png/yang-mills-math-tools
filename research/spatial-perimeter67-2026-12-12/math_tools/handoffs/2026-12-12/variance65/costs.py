"""Scalar magnetic estimates and non-backtracking two-marker budgets."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from walks import caps, hist, floorq, ceilq


def sqrtceil(x,digits=10**13):
    return F(isqrt(x.numerator*digits**2//x.denominator)+1,digits)


def bessel(j,b):
    # Use beta as a positive rational at the *right* end of the interval.
    t=s=(b/2)**j/factorial(j)
    for a in range(1,18):
        t=t*b*b/(4*a*(a+j))
        s+=t
    assert b*b<2*18*(18+j)
    return s,s+t


def constants(b,grid=10**7):
    lo=bessel(2,b)[0]/bessel(1,b)[1]
    hi=bessel(2,b)[1]/bessel(1,b)[0]
    t=ceilq(hi,grid)
    rho=ceilq(b/(6*lo),grid)
    assert 0<t<F(1,5) and F(2,3)<=rho<1
    ts=sqrtceil(rho*t*t,grid)
    assert ts**2>=rho*t*t and ts<t
    return t,rho,ts


def poly(x):
    return 15+x*(20+x*(15+x*(6+x)))


def exception(b):
    # No label-1 graph is included in this part.
    u=[]
    ratio=min(F(1),4*constants(b)[0]/b)
    for p in (1,2,4):
        terms=[(j+1)**2*(ratio*(b/2)**j/factorial(j+1))**p for j in range(2,15)]
        assert F(16,15)**2*b/32 < F(1,2)
        u.append(ceilq(sum(terms)+terms[-1]))
    eta,v,var=u
    assert eta<1
    a=1+var*poly(v)*poly(v*poly(eta))
    lo,hi=0,10**9
    while lo+1<hi:
        j=(lo+hi)//2
        if (1+F(j,10**9))**3>a**16:
            hi=j
        else:
            lo=j
    assert (1+F(hi,10**9))**3>a**16
    return F(hi,10**9)


def f(a):
    return a*(48+a)**2/(192+12*a)**2


def magnetic(b):
    lo,hi=0,4*10**11
    while lo+1<hi:
        j=(lo+hi)//2
        y=F(j,10**11)
        if y>b*b*(4+12*f(y)):
            hi=j
        else:
            lo=j
    a=F(hi,10**11)
    assert a>b*b*(4+12*f(a)) and 12*b*b<16 and (4*b)**2<10
    o=ceilq(f(a))
    q=ceilq(F(1,4)+3*a/(4*(24+F(13,9)*a)))
    pi=ceilq(b*b*(3*q+6*o+a/(48+a))/16)
    # f(y)q(y) <= m y.  Minorize the positive cubic by its tangent.
    m=F('0.0164872')
    p=[192**2*216*m-48**2*54,(2*192*12*216+192**2*13)*m-(2*48*54+48**2*10),
       (12**2*216+2*192*12*13)*m-(54+2*48*10),12**2*13*m-10]
    z=F('3.315')
    assert p[2]>0 and p[3]>0 and (p[1]+3*p[3]*z**2)**2<4*(p[0]-2*p[3]*z**3)*p[2]
    O=m*a
    assert 0<O<pi<o<q<1
    return q,o,pi,O


def estimate(b,verbose=False):
    t,rho,ts=constants(b)
    q,o,pi,O=magnetic(b)
    tail,d=hist(ts)
    total=F(0)
    for j,(M,E,C,D) in enumerate(caps(t)):
        h=(1<<j)-1
        bad=ceilq(tail[h]/rho**2)
        badE=ceilq(max(d[h])/rho**2)
        assert bad>=0 and badE>=0
        P=768*t**4 if j==0 else 0
        mass=O*M+(pi-O)*P+(o-O)*bad
        hits=O*E+(pi-O)*P/48+(o-O)*badE
        joint=M*D+max(F(0),C-D)*P+max(F(0),E-D)*bad
        parts=[mass**2,2*(q-O)*M*hits,(q-O)*M*mass/16,(q-O)**2*joint]
        if verbose:
            print('charge',h,'cap',*[float(r) for r in (M,E,C,D,bad,badE)],
                  'budget',*[float(r) for r in parts])
        total+=comb(3,j)*sum(parts)
    hs0=exception(b)
    hs1=sqrtceil(total)
    purity=(1+(hs0+hs1)**2)**-2
    if verbose:
        print('b',float(b),'t,rho,ts',*[float(r) for r in (t,rho,ts)],
              'q,o,pi,O',*[float(r) for r in (q,o,pi,O)],
              'HS0,HS1,p',*[float(r) for r in (hs0,hs1,purity)])
    return hs0,hs1,purity


if __name__=='__main__':
    for b in map(F,['.70','.704','.705','.706','.707']):
        estimate(b,True)

