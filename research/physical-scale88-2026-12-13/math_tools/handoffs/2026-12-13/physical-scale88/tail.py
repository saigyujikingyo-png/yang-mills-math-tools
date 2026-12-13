"""Exact divided differences and budget checks for (47) through (60)."""
from fractions import Fraction as F
from math import comb
from random import Random
from certificate import log_lo, log_hi


def evaluate(v,x):
    y=0
    for c in reversed(v):
        y=x*y+c
    return y


def times_linear(v,z):
    return [a-z*b for a,b in zip([0]+v,v+[0])]


def hermite(nodes,n):
    # Newton interpolation, each input counted twice, equal abscissas merged.
    knots=sorted(nodes*2)
    table=[x**(-n) for x in knots]
    factors=[1]
    poly=[]
    for j,x in enumerate(knots):
        poly.append(F())
        c=table[0]
        poly=[a+b*c for a,b in zip(poly,factors)]
        factors=times_linear(factors,x)
        table=[(table[i+1]-table[i])/(knots[i+j+1]-knots[i])
                   if knots[i+j+1]!=knots[i] else
                   (-1)**(j+1)*comb(n+j,j+1)*knots[i]**(-n-j-1)
                   for i in range(len(table)-1)]
    return poly


def test_hermite():
    gen=Random(502712)
    rows=0
    for h in range(2,11):
        for n in (2*h,3*h,11*h,224*h):
            for test in range(6):
                v=F(3,8)
                a=sorted([F(gen.randrange(16,41),40)
                    for _ in range(gen.randrange(0,h+2))]+
                    [F(gen.randrange(0,16),40) for _ in range(2*h)],reverse=True)
                if test==0:
                    a=[v]*h+[v/2]*h
                nodes=[z for z in a if z>=v][:h]
                if len(nodes)<h:
                    nodes.append(v)
                poly=hermite(nodes,n)
                assert len(poly)<=2*h
                dpoly=[i*c for i,c in enumerate(poly)][1:]
                for z in nodes:
                    assert z**n*evaluate(poly,z)==1
                    assert z**(n+1)*evaluate(dpoly,z)==-n
                assert sum(map(abs,poly))<=min(nodes)**(-n)*6**(2*h)*comb(n+2*h,2*h)
                for x in [F(i,40) for i in range(41)]:
                    assert x**n*evaluate(poly,x)<=1
                    if x<=min(nodes):
                        assert evaluate(poly,x)>=min(nodes)**(-n)
                b=[F(gen.randrange(0,41),40) for _ in range(h-1)]+[F(1,5)]*h
                lhs=sum(x**n*evaluate(poly,x) for x in a)
                rhs=sum(x**n*evaluate(poly,x) for x in b)
                errors=[sum(x**(n+j) for x in a)-sum(x**(n+j) for x in b)
                           for j in range(len(poly))]
                assert lhs-rhs==sum(c*e for c,e in zip(poly,errors))
                assert lhs<=h-1+sum(map(abs,poly))*(max(map(abs,errors))+h*F(1,5)**n)
                count=min(h,sum(x>=v for x in a))
                assert lhs>=count
                if count<h:
                    assert (lhs-count)*v**n>=sum(x**n for x in a[count:])
                rows+=1
    print("Hermite with ties, signed errors and true tails",rows)


def schedule(k):
    assert k>=1
    h=(3*k+1)//2
    n=1
    d=0
    while 512*n**3<(d+1)*k**2:
        n*=2
        d+=1
    return h,n,d,2**19*h*n*n


def test_costs():
    assert log_hi(226)*2+4<15 and 2*log_hi(2)<2
    assert 10*log_hi(2)+F(8,3)+F(1,2)*log_hi(2)<11
    # log h / h <= 1/e < 1/2
    assert 10*log_hi(2)+F(4,3)+F(1,2)*log_hi(2)<10
    assert F(1,4)+F(1,8)<F(1,2)
    assert 1+F(1,2)+F(1,8)<2*(1-F(1,8))
    assert F(2,1)/F(14,5)<F(3,4)
    assert 64*(2+330*F(9,4)*F(21,20)**2)<65536
    assert 330*F(7,20)>113
    assert F(14,384)<log_lo(F(21,20))
    assert F(28,1024)<log_lo(F(21,20))
    assert F(6,1)/(1-F(2,768))<7
    assert 1024*F(3,2)/2>=768
    assert F(314,100)*32767/512/F(21,20)**2>174
    assert F(7,20)*(512-1)-1>113
    for j in range(1000):
        x=16*2**j+6*j+96
        y=16*2**(j+1)+6*(j+1)+96
        assert 2*x-3*(29+2*j)==y+3 and x<=112*2**j
        assert 2**j>=j+1
        assert F(7,20)*(2048*2**j-1)-1>143+30*j
        if j>=1:
            assert (3*(j+2)**2)**2<48**2*2**j
        if j>=6:
            assert (j+3)**4<2*(j+2)**4
    for k in list(range(1,2049))+[2**i-1 for i in range(10,101)]:
        h,n,d,m=schedule(k)
        assert 4*h<=9*k and 2*h>=3*k and n<=2*k
        assert d<=(k-1).bit_length()
        assert 512*n**3>=(d+1)*k*k
        assert m>=1024*h*n*n*512
        if d:
            assert 64*n**3<d*k*k
            assert m**3<=73728**3*k**7*d**2
        assert m**3<=2**63*k**7*(1+(k-1).bit_length())**2
        v=512*n**3
        assert m>=768*v
        for j in range(d+2):
            b=2**j
            p=d+1-j
            assert b<=2*n
            assert b*m>=4*(32*n*b*b)*(2048*h*2**p)
    print("1,000 rounds; 2,139 initial trace bounds; 512 n^3 branch threshold passed")
    for k in (1,2,8,16,32,128,256,1024,10**5,10**9,10**12):
        h,n,d,m=schedule(k)
        print("K",k,"h",h,"n",n,"depth",d,"required m",m,"gap*T >=",F(16*h,n))


if __name__=="__main__":
    test_costs()
    test_hermite()
