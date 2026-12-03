"""Integer bounds for the jump test and half-step. No Gibbs sample is used."""
from fractions import Fraction as Q
from math import factorial, comb
from itertools import product
import json


def gram():
    N=1<<14
    # e<11/4 and e^36<2^54.
    assert sum(Q(1,factorial(k)) for k in range(5))+Q(1,100)<Q(11,4)
    assert Q(11,4)**36<2**54
    # cosh(1/32) <= 1/(1-1/32^2); exponent drift < 3/5, exp(3/5)<2.
    assert 18*Q(1,32)/(1-Q(1,32)**2)<Q(3,5)
    assert Q(11,4)**3<2**5
    assert 2*(N+1)**2<2**31
    assert 2**(31+54)*Q(54,1025)**1025 < Q(1,2**1000)
    s=8*sum(factorial(j)*Q(32,N)**j for j in range(1,32))
    t=16*N*factorial(32)*Q(32,N)**32*2**54
    assert s<Q(1,55) and t<Q(1,2**96)
    assert Q(7,8)**2>Q(3,4)
    assert Q(1,8)-2*(Q(1,55)+Q(1,2**42))>Q(1,16)
    assert Q(255,256)**128>=Q(1,2)
    assert Q(1,2**120)-Q(1,2**225)>Q(1,2**121)
    # Haar density of a coordinate is at least 1/4 on [-1/16,1/16].
    assert 2*Q(1,16)*Q(1,4)==Q(1,32)
    assert 128**2*5**4<2**24
    assert 2*57+24==138
    d=4*(2*N+1+256)
    assert d+1<2**18 and 4097<2**13 and 192<2**8
    logb=16+13*128+8*(2*N+1)
    assert logb<2**19 and logb*2+18*d<2**23
    assert 2*141>2 and Q(1,2**(141+121))-Q(1,2**1000)>Q(1,2**263)
    assert 2*(527+2**23)<2**25
    # At equal second half-trace zero, both phase terms are evaluated exactly.
    # The unnormalized response sum for unit h is 2m^2/(m^2-1) on the even m.
    assert Q(2*N*N,N*N-1)>2
    return dict(harmonic=N,degree=d,log2_coefficient_cap=logb,cross_upper='2^-1000',
                jump_lower='2^-121',unpropagated_first_lower='2^-138',
                gram_min='2^(-2^25)',input='2 <= beta <= 3')


def controls():
    # Independent exact integral at w=0 with h(cos theta) polynomials.
    # sin(theta) cos(theta)^j is expressed by a finite sine series.
    def moment(n,j):
        # Integral, divided by pi, of sin(theta) sin(n theta) cos(theta)^j.
        return sum(Q(comb(j,k),2**(j+1))*(
            int(n-1+j-2*k==0)-int(n+1+j-2*k==0)) for k in range(j+1))
    cases=0
    for n,j in product([12,16,64,2048,16384],range(8)):
        assert moment(n,j)==0
        # Signed integral of sin(theta) sin(n theta) cos(theta)^j.
        val=sum(Q(comb(j,k),2**(j+1))*(
            (Q([0,1,0,-1][(n-1+j-2*k)%4],n-1+j-2*k)*2)
            -(Q([0,1,0,-1][(n+1+j-2*k)%4],n+1+j-2*k)*2))
                  for k in range(j+1))
        if j%2:assert val==0
        if j==0:assert -n*val==Q(2*n*n,n*n-1)
        cases+=1
    # Polynomial noise contraction in arbitrary real dimension: a scalar test
    # E H_i(X+Z) H_j(X+Z) for centered variance tau, X rational.
    count=0
    def wick(n,t):
        return {n-2*k:Q(factorial(n),factorial(k)*factorial(n-2*k))*(-t/2)**k for k in range(n//2+1)}
    def raw(n,x,t):
        return sum(Q(factorial(n),factorial(k)*factorial(n-2*k))*(t/2)**k*x**(n-2*k)
                   for k in range(n//2+1))
    for n,m,x,t in product(range(7),range(7),[Q(-3,5),Q(1,3)],[Q(1,2),Q(1,3)]):
        a=sum(u*v*raw(i+j,x,t) for i,u in wick(n,t).items() for j,v in wick(m,t).items())
        b=sum(comb(n,k)*comb(m,k)*factorial(k)*t**k*x**(n+m-2*k) for k in range(min(n,m)+1))
        assert a==b
        count+=1
    return dict(trig=cases,gaussian=count)


if __name__=='__main__':print(json.dumps(dict(bounds=gram(),tests=controls()),indent=2))
