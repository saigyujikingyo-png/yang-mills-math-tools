"""Free scalar controls by exact congruence, fraction-free pivots, and K0 bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, lcm
import json
from stencil import finite, infinite, tail


def pd(h,k):
    # Symmetric Bareiss elimination on Hankel entries. Stop at the first bad minor.
    a=[h[j:j+k] for j in range(k)]
    prev=1
    for r in range(k):
        u=a[r][r]
        if u<=0:
            return False
        for i in range(r+1,k):
            for j in range(i,k):
                a[i][j]=(u*a[i][j]-a[r][i]*a[r][j])//prev
        prev=u
    return True


def bracket(l,k,coefs,err=Q(0)):
    # Multiply both matrices by diag(4^(mi)) on both sides and one common integer.
    m=len(coefs)-1
    den=lcm(*(a.denominator for a in coefs))
    coeff=[int(a*den) for a in coefs]
    A=[]
    D=[]
    for j in range(2*k-1):
        e=l+1+j
        v=factorial(e-1)**2
        A.append(v*den*4**(m*e))
        D.append(v*sum(z*4**((m-i)*e) for i,z in enumerate(coeff)))
    unit=10**9
    def ok(x):
        return pd([unit*d-x*a for a,d in zip(A,D)],k)
    lo,hi=0,unit
    assert ok(lo) and not ok(hi)
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(mid):
            lo=mid
        else:
            hi=mid
    eps=-((-err*unit)//1)
    return [lo-eps,hi+eps]


def ln(y):
    assert y>=1
    n=0
    while y>2:
        y/=2
        n+=1
    def atanh(x):
        t=(x-1)/(x+1)
        s=2*sum(t**(2*j+1)/(2*j+1) for j in range(25))
        return s,s+2*t**51/(51*(1-t*t))
    return tuple(a+n*b for a,b in zip(atanh(y),atanh(Q(2))))


@lru_cache(None)
def euler(n):
    s=sum(Q(1,j) for j in range(1,n+1))-Q(1,2*n)+Q(1,12*n*n)
    u,v=ln(Q(n))
    return s-v-Q(1,32*(n-1)**4),s-u


@lru_cache(None)
def bessel(x):
    assert 0<x<=4
    if x<=2:
        lo,hi=ln(2/x)
    else:
        lo,hi=(-v for v in reversed(ln(x/2)))
    u,v=euler(512)
    l,r=lo-v,hi-u
    assert -Q(3,2)<l<r
    jn=Q(1)
    h=Q(0)
    a,b=l,r
    for j in range(1,15):
        jn*=x*x/(4*j*j)
        h+=Q(1,j)
        a+=jn*(l+h)
        b+=jn*(r+h)
    assert 0<a<b
    return a,b+2*jn*x*x/(4*15**2)*(r+h+Q(1,15))


def threshold(x,d):
    c=finite(d)
    l,r=Q(0),Q(0)
    for j,q in enumerate(c):
        a,b=bessel(x*2**j)
        l+=min(q*a,q*b)
        r+=max(q*a,q*b)
    u,v=bessel(x)
    assert 0<l<r<u
    return [(l*10**10//v),-(-r*10**10//u)]


def staircase():
    # Monotone ratio transferred to sech. All MP recurrence coefficients rounded up.
    scores={k:Q(0) for k in (1,12,100,1000,3000)}
    scale=10**24
    old=0
    for j in range(1,129):
        t=Q(j,256)
        low=threshold(t,1)[0]
        assert low>=old
        u=50*t/157
        a,b=u.numerator,u.denominator
        x,y,total=0,scale,0
        for n in range(2*max(scores)-1):
            if n%2==0:
                total+=y*y
                m=n//2+1
                if m in scores:
                    scores[m]+=(low-old)*max(0,1-2*u*total/scale**2)
            x,y=y,(2*a*y+b*n*x+b*(n+1)-1)//(b*(n+1))
        old=low
    return {k:v//1 for k,v in scores.items()}


def test():
    out=[]
    for l in [0,1,3]:
        for k in [1,3,6,12]:
            bounds=[bracket(l,k,finite(j)) for j in range(3)]
            bounds.append(bracket(l,k,infinite(10),tail(10)))
            assert all(a[0]>b[1] for a,b in zip(bounds,bounds[1:]))
            out.append([l,k,*bounds])
    table=[[str(x),threshold(x,0),threshold(x,1)] for x in [Q(1,10),Q(1,100),Q(1,1000)]]
    return dict(moments_units='10^-9 per endpoint. ell,k,d=0,d=1,d=2,infinite.',
                moments=out,threshold_units='10^-10 per endpoint. x,d=0,d=1.',
                thresholds=table,d1_staircase_1e10=staircase(),production=False)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,sort_keys=True))
