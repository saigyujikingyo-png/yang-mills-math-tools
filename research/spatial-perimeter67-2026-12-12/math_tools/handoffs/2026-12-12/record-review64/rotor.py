"""Check the random quadrature with individual SU(2) matrix coefficients."""
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache
from fixed import up


@lru_cache(None)
def radial(m,j):
    # Monic relation obeyed by every Gauss node, then a recurrence in degree.
    if j<2*m:
        return F(1,j+1)
    return -sum((-1)**(m-i)*comb(m,i)*comb(m+i,i)*radial(m,j-m+i)
                for i in range(m))/comb(2*m,m)


@lru_cache(None)
def pol(m,x,y):
    if y==0:
        return radial(m,x)
    return pol(m,x,y-1)-pol(m,x+1,y-1)


@lru_cache(None)
def rho(n,k):
    d=k-1
    assert n%2==0
    total = F(0)
    for b in range(k):
        for a in range(k):
            if (d-a-b)%n or (a-b)%n or (d-2*b)%(2*n):
                continue
            assert (d-b+a)%2==0 and (b-a)%2==0
            val=F(0)
            for j in range(max(0,a-b),min(a,d-b)+1):
                i=(d-b+a)//2-j
                u=(b-a)//2+j
                val+=(-1)**(b-a+j)*comb(d-b,j)*comb(b,a-j)*pol(n//2,i,u)
            total+=val*val*F(comb(d,b),comb(d,a))
    return total/k


def bessel(k,x):
    # Series enclosure with no call to special functions.
    t=z=(x/2)**k/factorial(k)
    for j in range(1,52):
        t=t*x*x/(4*j*(k+j))
        z+=t
    assert x*x<2*52*(k+52)
    return z,z+t


def fees(n,b,c):
    x=6*b
    den=bessel(1,x)[0]
    cutoff=52
    z=F(0)
    for k in range(2,cutoff+1):
        u=rho(n,k)
        assert F(0)<=u<=F(1)
        if k<=2*n or k%2==0:
            assert u==0
        if not u:
            continue
        y=(k*bessel(k,x)[1]/den)**2*u
        z+=F(up(y.numerator*10**40,y.denominator),10**40)
    k=cutoff+1
    z+=(k*bessel(k,x)[1]/den)**2/(1-(x/(2*k))**2)
    assert 6914*z<1
    ell=6914*z/(1-6914*z)
    purity=(1-c)**2/(1+ell)
    assert purity>F(1,2)
    return ell,c+ell*purity/(4*purity-2)


def verify():
    rows=[(8,".03218",".000109529",".000458490"),
          (10,".03242995","1.125e-8","8.303e-8"),
          (12,".032429999997","3.232e-13","4.351e-12")]
    for n,c,left,right in rows:
        assert rho(n,1)==1
        for beta,upper in [("2.299188",left),("2.510363",right)]:
            ell,actual=fees(n,F(beta),F(c))
            assert ell<F(upper)
            assert actual<F(".03243") and (n!=8 or actual<F(".032426"))
            print("rotation",n,beta,"first b^2",rho(n,2*n+1),"ell <=",float(ell),"c+fee <=",float(actual))


if __name__=="__main__":
    verify()
