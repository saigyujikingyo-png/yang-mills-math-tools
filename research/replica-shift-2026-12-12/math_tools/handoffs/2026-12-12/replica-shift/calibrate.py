"""Outward rational intervals for the limiting Gaussian spatial template."""
from fractions import Fraction as F
from math import factorial, isqrt


def bracket(x):
    return (F(x),F(x)) if type(x)!=tuple else x


def add(x,y):
    a,b=bracket(x)
    c,d=bracket(y)
    return (a+c,b+d)


def mul(x,y):
    a,b=bracket(x)
    c,d=bracket(y)
    u=[a*c,a*d,b*c,b*d]
    return min(u),max(u)


def div(x,y):
    a,b=bracket(y)
    assert a>0
    return mul(x,(1/b,1/a))


def sqrt(x):
    n=10**55
    a,b=bracket(x)
    assert a>0
    p=F(isqrt(int(a*n*n)),n)
    q=F(isqrt(int(b*n*n))+1,n)
    assert p*p<=a<=b<=q*q
    return p,q


def pi():
    def atan(a):
        u=sum(F((-1)**k,a**(2*k+1)*(2*k+1)) for k in range(80))
        return u,u+F(1,a**161*161)
    return add(mul(16,atan(5)),mul(-4,atan(239)))


def moment(j,sqrtpi):
    # 2*int_0^infty r^3 exp(-r^2-j*r/2) dr. Taylor polynomials
    # of even and odd degree are global one-sided bounds.
    def partial(n):
        pos=F(0)
        neg=F(0)
        for k in range(n+1):
            m=2+k//2
            if k%2==0:
                pos+=F(j,2)**k*F(factorial(m-1),factorial(k))
            else:
                neg+=F(j,2)**k*F(factorial(2*m),4**m*factorial(m)*factorial(k))
        return add(pos,mul(-neg,sqrtpi))
    z=partial(121)[0],partial(120)[1]
    assert F(0)<z[0]<=z[1]<=F(1) and z[1]-z[0]<F(1,10**34)
    return z


def d2(x,i):
    return add(add(x[i],x[i+2]),mul(-2,x[i+1]))


def pos2(B):
    a,b=B[0]
    c,d=B[1]
    return a[0]>0 and add(mul(a,d),mul(-1,mul(b,c)))[0]>0


def view(x):
    # Decimal values only for display, not for positivity.
    return round(float(x[0]+x[1])/2,13)


def verify():
    s=sqrt(pi())
    gam=[moment(i,s) for i in range(7)]
    kappa=mul(F(3,4),s)
    h=F(1,8)
    coef=div(3*h,mul((1+h)**2,sqrt(1+h)))
    sq=[mul(x,x) for x in gam]
    r=[[mul(coef,d2(sq,1+i+j)) for j in range(2)] for i in range(2)]
    u=[add((1+h)**2,mul(-h*h,x)) for x in sq]
    y=[div(1,mul(a,sqrt(a))) for a in u]
    D=[[d2(y,2+i+j) for j in range(2)] for i in range(2)]
    assert pos2(D) and pos2(r)
    def diff(z):
        return [[add(add(mul(r[0][i],r[0][j]),mul(r[1][i],r[1][j])),
                  mul(-12*z,mul(kappa,D[i][j]))) for j in range(2)] for i in range(2)]
    lo=F(110,100000)
    hi=F(112,100000)
    assert pos2(diff(lo))
    a,b=diff(hi)[0]
    c,d=diff(hi)[1]
    assert add(mul(a,d),mul(-1,mul(b,c)))[1]<0
    return dict(gamma=list(map(view,gam)),kappa=view(kappa),
            response=[[view(z) for z in row] for row in r],
            denominator=[[view(z) for z in row] for row in D],
            spectral_ratio=[str(lo),str(hi)])
