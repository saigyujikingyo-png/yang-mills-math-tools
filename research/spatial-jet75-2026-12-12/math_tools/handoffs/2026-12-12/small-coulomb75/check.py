"""Offline verification. Python 3 standard library only. Run with python3 -IB check.py."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt, prod
from pathlib import Path
from runpy import run_path


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def shape():
    s=tail=F(0)
    for j in range(1,5):
        w=F(comb(4,j)*j,16*(j+2))
        s+=w*sum(F(comb(2*h,h)**2,(2*j+4)**(2*h)) for h in range(48))
        r=F(4,(j+2)**2)
        tail+=w*r**48/(1-r)
    require(F("0.4967384355980")<s<s+tail<F("0.4967384355981"),"shape")
    print("dual minimum phase variance",float(s),"tail at most",float(tail))
    for symbols in ((0,2,4,2),(0,1,3,4,3,1)):
        L=len(symbols)
        k=10**20
        terms=[sum(p) for p in product(symbols,repeat=3)]
        lo=F(2*sum(isqrt(k*k*t//(t+4)) for t in terms),3*k*L**3)
        hi=lo+F(1,k)
        require(s+tail<lo<hi<F(1,2),"cube")
        print("L,s_L, n=2 response per energy",L,float(lo),float(F(5,4)*(lo-F(2,3))))


def rising(x,k):
    return prod(x+j for j in range(k))


def polynomial(n):
    t=F(3,2)
    p=[comb(n,j)*F(-1,2)**j*rising(t+j,n-j) for j in range(n+1)]
    q=[F(1)]
    for m in range(n):
        q=[(m+t+j)*(q[j] if j<=m else 0)-(q[j-1]/2 if j else 0)
           for j in range(m+2)]
    require(p==q,"Bessel derivative recursion")
    for j in range(n+1):
        for k in range(n+1-j):
            lhs=p[j+k]*comb(j+k,j)*rising(t+j,k)*2**k
            rhs=p[j]*comb(n-j,k)*(-1)**k
            require(lhs==rhs,"Gaussian smoothing polynomial")
    require(-2*p[1]==F(2*n,3)*p[0],"Hessian")
    return p


def representations():
    for n in range(2,31):
        dim=n*2**(2*n)
        mult=[]
        for parity in range(2):
            w=[F(comb(n,k),n*2**(n-1)) if k%2==parity else F(0) for k in range(n+1)]
            w[0]+=F(1,2)-F(1,n)
            w[1]+=F(1,2)
            m=[v*dim/2**k for k,v in enumerate(w)]
            require(m[1]>0 and all(x>=0 and x.denominator==1 for x in m),"representation")
            require(sum(w)==1 and sum(j*v for j,v in enumerate(w))==1,"dimension and metric")
            mult.append(w)
        for j in range(n+1):
            expected=F((-1)**j*comb(n,j),n*2**(n-1))
            require(mult[0][j]-mult[1][j]==expected,"odd minus even price")
        p=polynomial(n)
        rho=F(prod(range(1,2*n+2,2)),3*4**(n-1))
        require(-2*p[1]/(n*2**(n-1))==rho,"rho")
    print("faithful representations, Hessian and Fourier moments verified for n=2,...,30")


@lru_cache(maxsize=None)
def bessel(beta,j):
    require(beta%2==0 and j>=0,"Bessel parameters")
    a=beta//2
    # Each prefix is represented with denominator k! (k+j)!.
    term=total=a**j
    for k in range(1,beta+1):
        term*=a*a
        total=total*k*(k+j)+term
    den=factorial(beta)*factorial(beta+j)
    lower=F(total,den)
    ratio=F(a*a,(beta+1)*(beta+1+j))
    upper=lower+F(term,den)*ratio/(1-ratio)
    return lower,upper


def ratio(beta,j,n):
    lo=hi=F(0)
    for m in range(-n,n+1):
        a,b=bessel(beta,abs(j+m))
        c,d=bessel(beta,abs(j+2+m))
        f=F((-1)**(m+2*n)*comb(2*n,n+m),2**n)
        u,v=f*(a-d),f*(b-c)
        lo+=min(u,v)
        hi+=max(u,v)
    u,v=bessel(beta,j+1)
    z=F(beta**(n+1),2*(j+1))
    a,b=min(z*lo/u,z*lo/v),max(z*hi/u,z*hi/v)
    require(a<b and b-a<F(1,10**20),"finite beta enclosure")
    return a,b


def finite():
    for n in (2,3,4,5):
        ref=sum(polynomial(n))
        y=ratio(256,15,n)
        z=ratio(1024,31,n)
        def gap(I):
            l,u=I
            return min(abs(l-ref),abs(u-ref)),max(abs(l-ref),abs(u-ref))
        require(not y[0]<=ref<=y[1] and gap(z)[1]<gap(y)[0]/3,"finite comparison")
        print("n, R(256,15), R(1024,31), limiting value",n,float(y[0]),float(z[0]),ref)


def check():
    shape()
    representations()
    finite()
    run_path(str(Path(__file__).with_name("direction.py")))["check"]()
    print("small-coulomb75 checks passed")


if __name__=="__main__":
    check()
