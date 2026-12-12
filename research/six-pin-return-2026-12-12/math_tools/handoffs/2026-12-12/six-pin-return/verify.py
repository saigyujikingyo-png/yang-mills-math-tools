#!/usr/bin/env python3
"""Exact rational checks for the three-value and integrated six-plaquette bounds."""
from fractions import Fraction as F
from math import comb, factorial, prod
from functools import lru_cache


def mul(p,q):
    out=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            out[i+j]+=x*y
    return out


def shift(p,a):
    return [sum(v*comb(j,i)*a**(j-i) for j,v in enumerate(p) if j>=i) for i in range(len(p))]


def bern(p,a,b):
    n=len(p)-1
    h=shift(p,a)
    return [sum(h[j]*(b-a)**j*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]


def triangular():
    w=[F(28330,100000),F(58610,100000),F(13085,100000)]
    x=F(16577,20000)
    d=[F(1,factorial(j)*factorial(j+1)) for j in range(22)]
    h=[sum(d[j]*d[n-j]*(w[0]*(j==0)+w[1]*x**(2*j)+w[2]-F(3,n+3)) for j in range(n+1)) for n in range(21)]
    assert w[2]>F(3,21+3)
    for a,b in [(0,16),(16,32)]:
        assert all(v>0 for v in bern(h,a,b))
    assert all(v>0 for v in shift(h,32))
    for n in range(21):
        a=sum(d[j]*d[n-j] for j in range(n+1))
        b=sum((j+1)*d[j+1]*(n-j)*d[n-j] for j in range(n))
        assert a-b==a*F(3,n+3)
    print("three-point certificate 42 Bernstein, 21 shifted powers, 21 convolutions")
    return w,x


def interior():
    p=[-192]
    for i in range(4):
        p=mul(p,mul([2+i,1],[3+i,1]))
    for j,c in enumerate((96,24,21,205)):
        h=[3*c*factorial(j),c*factorial(j)]
        for i in range(4):
            h=mul(h,[3+i,2] if i<=j else mul([2+i,1],[3+i,1]))
        for i,a in enumerate(h):
            p[i]+=a
    assert p==[0,1087560,1558116,836472,199404,17808,0,0,0]
    print("integrated envelope coefficients", *p)


@lru_cache(None)
def bessel(t,n):
    scale=10**52
    a=z=(t/2)**n/factorial(n)
    for j in range(1,76):
        a*=t*t/(4*j*(n+j))
        z+=a
    r=t*t/(4*76*(n+76))
    assert r<1
    return F(int(z*scale),scale),F(int((z+a*r/(1-r))*scale)+1,scale)


def rupper(n,t):
    return bessel(t,n)[1]/bessel(t,1)[0]


def A(t):
    if not t:
        return F(1),F(1)
    return tuple(2*v/t for v in bessel(t,1))


def power(beta):
    p=[(beta**2/4)**n/(factorial(n)*factorial(n+1)) for n in range(21)]
    q=mul(p,p)
    q=mul(mul(q,q),q)
    full=A(beta)[1]**6
    # W is nonnegative and has integral one. The unknown integral in the tail
    # is at most the unweighted omitted mass at x=1.
    omitted=full-sum(q)
    s=sum(v*c*factorial(j)*factorial(n+1)/factorial(n+j+2)/64
          for n,v in enumerate(q) for j,c in enumerate([96,24,21,205]))
    return 1-(s+omitted)/A(beta)[0]**6


def spectral(beta,k,n=21):
    t=6*beta
    s=sum(j*j*rupper(j,t)**(2*k) for j in range(2,n+1))
    ratio=F((n+2)**2,(n+1)**2)*(t/(2*(n+2)))**(2*k)
    assert ratio<1
    return s+(n+1)**2*rupper(n+1,t)**(2*k)/(1-ratio)


def lp(beta,z):
    def row(k):
        b0,b1=bessel(beta,k+1)
        v0,v1=bessel(beta,k+2)
        lo=k/beta+v0/b1
        hi=k/beta+v1/b0
        cost=(1+k*(k+2)/beta**2+5*hi**2)/6
        cap=(k+1)**2*rupper(k+1,beta)*rupper(k+1,5*beta)**4
        return cost-z*lo,cap
    a=row(0)[0]
    h=a
    for k in range(1,17):
        b,c=row(k)
        h+=max(0,b-a)*c
    k=17
    # For k>=17 and these two beta, y_k + |a| <= (k+2)^2.
    # Bound the two I ratios successively by t/[2(k+2)].
    assert 2<=beta<=3 and abs(a)<1
    cap=row(k)[1]*(k+2)**2
    rat=F((k+3)**2,(k+1)**2)*(beta/(2*(k+2)))*(5*beta/(2*(k+2)))**4
    assert rat<1
    h+=cap/(1-rat)
    return -4*h/z**2


def fmt(x,d=12,up=False):
    n=(x.numerator*10**d)//x.denominator+int(up)
    return str(n//10**d)+"."+str(n%10**d).zfill(d)


def main():
    w,x=triangular()
    interior()
    for beta,z,j,k,aa,wb,base in [
            (F(2299188,10**6),F(17892,10**4),8,9,F(".65845"),F(".64533"),F(".5979")),
            (F(2510363,10**6),F(18612,10**4),10,10,F(".69418"),F(".68404"),F(".6307"))]:
        raw=A(beta)[0]
        a=1-w[2]-w[0]/raw**6-w[1]*(A(beta*x)[1]/raw)**6
        b=power(beta)
        y=lp(beta,z)
        assert a>aa and b>wb and y>base
        print("beta",beta,"LP >",fmt(y),"integrated >",fmt(b),"three-point >",fmt(a))
        assert 3*a**9/2>F(".033")
        print("rank-increase sum for mean m<=4 >",fmt(3*a**9/2))
        for count,m,private in [(18,j,48),(24,k,60)]:
            e=rupper(2,6*beta)**private
            c=1+3*rupper(3,6*beta)**(private-1)
            assert e<F(".0072") and c<F("1.001")
            t=8*aa**m
            cost=count*(t*(aa**(m+1)-e**2)-c*aa*t*t/16)/(1+t*t*((1+e)**2+c/4)/4)
            assert cost>F(".033")
            p=count*spectral(beta,private)
            assert p<({(18,8):F(".001438"),(18,10):F(".003680"),
                       (24,9):F(".0001281"),(24,10):F(".0004148")}[(count,m)])
            print(count,"loops",private,"private, m <=",m,"fixed-kernel >",fmt(cost),"joint refresh <",fmt(p,12,True))


if __name__=="__main__":
    main()
