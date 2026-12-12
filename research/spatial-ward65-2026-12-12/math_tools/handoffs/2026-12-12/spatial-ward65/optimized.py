"""Exact certificates for the attenuated electric layer and optimized (44)."""
from fractions import Fraction as F
from math import comb, factorial
from faces import bessel_bounds, ratio, density_tail


def multiply(*polys):
    x=[F(1)]
    for p in polys:
        y=[F(0)]*(len(x)+len(p)-1)
        for i,u in enumerate(p):
            for j,v in enumerate(x):
                y[i+j]+=u*v
        x=y
    return x


def bern(p,l,h):
    # Degree-n Bernstein on [l,h] or the monomial basis after l when h is None.
    n=len(p)-1
    translated=[sum(p[j]*comb(j,i)*l**(j-i) for j in range(i,n+1)) for i in range(n+1)]
    if h is None:
        return translated
    return [sum(translated[i]*(h-l)**i*F(comb(k,i),comb(n,i)) for i in range(k+1))
            for k in range(n+1)]


def coefficients():
    # 1-r^2 <= l0/a(t)+l1*a(x*t)/a(t)+l2
    x=F(16577,20000)
    l0,l1,l2=map(F,('.28330','.58610','.13085'))
    d=[F(1,factorial(i)*factorial(i+1)) for i in range(38)]
    c=multiply(d,d)
    deriv=[(i+1)*v for i,v in enumerate(d[1:])]
    deriv2=multiply(deriv,deriv)
    assert l2>F(3,24)
    for i in range(1,38):
        assert (i+3)*deriv2[i-1]==i*c[i]
    p=[sum(d[j]*d[n-j]*(l0*(j==0)+l1*x**(2*j)+l2-F(3,n+3))
           for j in range(n+1)) for n in range(21)]
    for l,h in [(0,16),(16,32),(32,None)]:
        assert min(bern(p,l,h))>0

    # r^2 gamma <= 3 r^2/2 + 3/(4a) - .54 on t<=16.
    # g=a(u), u=t^2/4. For n=36 the upper tail of g is < 10^-18.
    N=36
    rem=d[N+1]*64**(N+1)/(1-F(64,(N+2)*(N+3)))
    assert rem<F(1,10**18)
    g=d[:N+1]
    upper=g[:]
    upper[0]+=F(1,10**18)
    num=multiply([0,F(1,2)],deriv[:N],deriv[:N],[g[j]+3*deriv[j] for j in range(N)]+[g[N]])
    loss=multiply(upper,upper,upper)
    p=[-F(54,100)*a for a in loss]
    for i,v in enumerate(num):
        p[i]+=v
    for i,v in enumerate(multiply(g,g)):
        p[i]+=3*v/4
    for l,h in [(0,16),(16,32),(32,64)]:
        bb=bern(p,l,h)
        assert min(bb)>0,(l,float(min(bb)))
    print('all t: three atoms; 0<=t<=16: direction bound, degree',len(p)-1)
    return l0,l1,l2,x


def a0(t,which):
    return bessel_bounds(1,t)[which]*2/t


def gamma(tilt,cap):
    # inverse upper bound via exact lower rounding of a positive square root.
    from math import isqrt
    w=1-tilt**2*cap
    assert 0<w<1 and 0<tilt<=F(1,2)
    r=F(isqrt(int(w*10**40)),10**20)
    assert r*r<=w
    return tilt**2/(2*(1+r))


def certify():
    l0,l1,l2,x=coefficients()
    for j,(beta,alpha) in enumerate([('2.299188','.65845'),('2.510363','.69418')]):
        b,a=F(beta),F(alpha)
        assert 6*b<16
        t=F('.28')
        k=5+j
        base=a0(b,0)
        alpha0=1-l2-(l0+l1*a0(b*x,1)**6)/base**6
        assert alpha0>a
        c=gamma(t,1)
        assert t*(k+1)*a**k>3*c/2
        rank=3*(t*a**(k+1)-c*(3*a/2-F('.54')+F(3,4)/base**6))
        assert rank>F(['.04037','.03451'][j])
        assert alpha0>F(['.658454519644','.694184383757'][j])
        print('beta, alpha, center, m, total',beta,float(alpha0),alpha,k,float(rank))
        for count,n,d in [(18,48,8+j*2),(24,60,9+j)]:
            e=ratio(2,6*b)[1]**n
            cap=(1+3*ratio(3,6*b)[1]**n)/4
            t=min(F(1,2),2*a**d/cap)
            c=gamma(t,1)
            # b(z) can be one pointwise, only its p average has a cap.
            assert t*(d+1)*a**d>c*cap
            total=count*(t*(a**(d+1)-e**2)-c*cap*a)
            joint=count*density_tail(b,n,2)
            # Tighten only if an actual pointwise bound on the score is available.
            assert total>F((['.05785','.03318'] if n==48 else ['.03390','.04447'])[j])
            assert joint<F((['.001438','.003680'] if n==48 else ['.0001281','.0004148'])[j])
            print('prefix size, k, cycles, lower, joint',count,n,d,float(total),float(joint))


if __name__=='__main__':
    certify()
