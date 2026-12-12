"""Torus logarithmic determinants, bounded on both sides by exact fractions."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache

D=10**30
N=625
X=(2,3,None)


def floor(x):
    return F(int(x*D//1),D)


def ceil(x):
    return -floor(-x)


def _log(x):
    y=(x-1)/(x+1)
    assert abs(y)<=F(9,11)
    # Each term rounded out to avoid forming a sum with many unrelated powers.
    n=144
    a=2*y
    val=F(0)
    for j in range(n):
        val+=floor(a/(2*j+1))
        a*=y*y
    rem=abs(a)/((2*n+1)*(1-y*y))
    return val-ceil(rem),val+F(n,D)+ceil(rem)


@lru_cache(None)
def logs(x):
    x=F(x)
    if x<1:
        lo,hi=logs(1/x)
        return -hi,-lo
    assert 1<=x<=10
    return _log(x)


def walk(n):
    k=0
    t=A=1
    while k<n:
        t,r=divmod(t*2*(2*k+1)*(n-k)**2,(k+1)**3)
        assert not r
        A+=t
        k+=1
    if n<=24:
        assert A==sum(comb(n,l)**2*comb(2*l,l) for l in range(n+1))
    return F(comb(2*n,n)*A,36**n)


def coeff():
    # (6/(8+-sqrt(z)))^(2n) as a conjugate pair. Exact recurrence.
    x={z:(F(2),F(72*(64+z),(64-z)**2)) for z in (2,3)}
    for n in range(1,N+1):
        a=F(3,4)**(2*n)
        b=F(6,7)**(2*n)+F(2,3)**(2*n)
        yield x[2][1]-a,x[3][1]+a-b,F(3,5)**(2*n)/2+F(1,2)
        for z in x:
            y,v=x[z]
            x[z]=v,F(72*(64+z),(64-z)**2)*v-F(36,64-z)**2*y


def brackets():
    # N is a square. Endpoints enclose log of the geometric means.
    V=[F(31,4),F(488,63),None]
    main=[]
    for v in V:
        if v is not None:
            lo,hi=logs(v)
            p,q=logs(6)
            main.append([lo-q/2,hi-p/2])
        else:
            main.append([z/2 for z in logs(10)])
    assert 25**2==N
    for n,c in enumerate(coeff(),1):
        p=walk(n)/(2*n)
        for j,s in enumerate(c):
            assert 0<=s<=1
            v=(F(1,2)-s)*p
            main[j][0]+=floor(v)
            main[j][1]+=ceil(v)
    rem=F(1,6*N*25)
    return [(s-rem,t+rem) for s,t in main]


def check():
    # Lower bound f(A)=1/[-log(1-A/6)]. Check tangent at x=log(A/6).
    for b,(lo,hi),(g0,g1),target in zip(
            X,brackets(),
            [('3.12506','3.12515'),('3.11443','3.11452'),('3.11106','3.11115')],
            ['2.0386','2.0489','2.0522']):
        assert logs(F(g0))[1]<lo<=hi<logs(F(g1))[0],(b,float(lo),float(hi))
        a=F(g1)/6
        y,z=(-v for v in logs(1-a)[::-1])
        assert 0<y<=z<2*a
        v=F(89,100)
        bound=1/y-(a/(1-a))*logs(v/a)[0]/z**2
        assert bound<1/(-logs(1-v)[0])
        assert 3/(2*z)>F(target)
        print('width',b,'logdet per chord',float(lo),float(hi),'threshold >',target)


if __name__=='__main__':
    check()
