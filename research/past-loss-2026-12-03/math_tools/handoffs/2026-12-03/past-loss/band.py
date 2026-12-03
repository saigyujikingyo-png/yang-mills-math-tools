"""Rational tests of the signed-polynomial argument and the two-neighbour bound."""
from fractions import Fraction as F
from math import factorial,comb,ceil
import json

q=F(171573,10**6)
def const():
    assert (3-q)**2<8 and (F(5829,1000)-3)**2>8
    upper=F(5829,1000)
    assert 19*factorial(9)**2>upper**16 and 110**2>upper**4
    for j in range(1,25):
        r=2*j+2
        assert factorial(r-1)>=6**j and 6>upper
        if j>=4:assert (2*r-1)*factorial(r-1)**2>upper**(4*j)
    for j in range(1025):
        y=1+F(j,1024)
        assert (y-1)*(2-y)<=q**2*(y+1)*(2+y)
    eps=2*q**20
    assert eps<F(978,10**18) and 4*eps*255*10**12<1
    return dict(dim=64,exceptional=5*(8+4)+2,bad_at_least=2,epsilon=str(eps),
                independent_arms_at_least=ceil(1/(4*eps)))
def mult(a,u,v):
    return [u*s+v*t for s,t in zip(a+[0],[0]+a)]
def trial(M,k,ring):
    L=(M-1).bit_length()
    a=b=[F(1)]
    for j in range(L+2):
        z=F(2**j-1,2**j+1)
        for _ in range(k):
            a=mult(a,-z,1)
            b=mult(b,1,-z)
            if ring:
                a=mult(a,1,-z)
                b=mult(b,1,-z)
    for _ in range(2*k+2):
        a=mult(a,-1,1)
        b=mult(b,-1,1)
    assert len(a)==k*(L+2)*(1+int(ring))+2*k+3
    assert len(a)<=M+1
    for j in range(M+1-len(a)):
        a=mult(a,(j%5)-2,3)
        b=mult(b,(j%5)-2,3)
    return a,b
def ends(a,x,r):
    M=len(a)-1
    c=[F(0)]*(M+2)
    for i in range(M,-1,-1):c[i]=a[i]+x*c[i+1]
    v=c[0]
    k=v*v+(1-x*x)*sum(t*t for t in c[1:])
    assert v==(x-1)**r*sum(comb(i-1,r-1)*c[i] for i in range(r,M+1))
    assert v*v*(1+x)*(2*r-1)*factorial(r-1)**2<=(M*(1-x))**(2*r-1)*k
    return v,k
def checks():
    count=0
    for M,k in ((12,1),(24,2),(46,4),(60,5)):
        a,b=trial(M,k,False)
        for x in [F(j,16) for j in range(17)]+[1-F(1,j*M) for j in (1,2,4,8,16,64)]:
            v,cost=ends(a,x,2*k+2)
            y=F(0)
            cost2=F(0)
            for t in b:
                cost2+=t*(t+2*y)
                y=x*(t+y)
            assert cost==cost2
            for h in (1,3,M,2*M):
                assert v*v<=(1+F(M,h))*q**(k*(4 if k>=4 else 2))*(1-x**h)*cost
                count+=1
    return count
if __name__=='__main__':print(json.dumps(dict(constants=const(),inequalities=checks()),indent=2))
