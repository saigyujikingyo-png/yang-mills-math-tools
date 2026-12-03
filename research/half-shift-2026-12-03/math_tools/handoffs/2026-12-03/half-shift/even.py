"""Exact time-table and single-pulse half-space caps."""
from fractions import Fraction as Q
from math import comb,factorial
import json

def inverse(P):
    assert P[0]==1
    y=[Q(1)]
    for k in range(1,len(P)):
        y.append(-sum(P[j]*y[k-j] for j in range(1,k+1)))
    return y

def pi_bounds(terms=24):
    def arc(d,n):
        return sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n))
    a=2*terms
    return (16*arc(5,a)-4*arc(239,a+1),16*arc(5,a+1)-4*arc(239,a))

def cap(n):
    p=[Q(1)]
    for j in range(1+n%2,n,2):
        for _ in range(2):
            p=[u*j*j+v for u,v in zip(p+[Q(0)],[Q(0)]+p)]
    sech=inverse([Q(1,4**j*factorial(2*j)) for j in range(len(p)+2)])
    sinc=inverse([Q(1,factorial(2*j+1)) for j in range(len(p)+2)])
    mom=lambda j:sech[j]*(-1)**j*factorial(2*j)
    if n%2==0:
        c=sum(f*mom(j) for j,f in enumerate(p))
        d=sum(f*sinc[j]*(-1)**j*factorial(2*j) for j,f in enumerate(p))
        return Q(0),c/(4*d)
    # Multiplying the Taylor series of t/sinh t by cosh t gives t*coth t.
    coth=[sum(sinc[j]*Q(1,factorial(2*(i-j))) for j in range(i+1)) for i in range(len(p)+2)]
    mom2=lambda j:4*factorial(2*j)*(-1)**(j+1)*coth[j]
    assert mom2(1)==Q(8,3)
    c=sum(f*mom(j+1) for j,f in enumerate(p))
    d=sum(f*mom2(j+1) for j,f in enumerate(p))
    return Q(1),-c/d

def one(n):
    return Q(1,2)+Q(comb(2*n+2,n+1),2*4**(n+1))

def beta_test():
    a=lambda j:Q(comb(2*j,j),4**j)
    num=0
    for k in range(33):
        for c in [Q(1),Q(1,4)]:
            weights=[a(k+2),2*c*a(k+1)/(k+2),c*c*a(k)/comb(k+2,2)]+[Q(0)]*k
            assert (weights==sorted(weights,reverse=True))==(k>=1 or c==Q(1,4))
            for i in range(1,18):
                y=Q(i,18)
                lhs=(1-y)**k*(a(k+2)*(1-y)**2+2*c*a(k+1)*y*(1-y)+c*c*a(k)*y*y)
                rhs=sum(t*comb(k+2,j)*y**j*(1-y)**(k+2-j) for j,t in enumerate(weights))
                assert lhs==rhs
                if k==0 and c==1:
                    assert lhs/y==Q(3,8)*(y+1/y)+Q(1,4)
                num+=1
    return num

def main():
    assert cap(0)==(0,Q(1,4)) and cap(1)==(1,-Q(3,32)) and cap(2)==(0,Q(435,2048))
    assert cap(10)==(0,Q(13439367283090749,72057594037927936))
    assert one(10)==Q(612467,1048576)
    l,h=pi_bounds()
    out=[]
    prev=Q(1)
    for n in range(35):
        a,b=cap(n)
        lo,hi=sorted([a+l*b,a+h*b])
        assert Q(1,2)<one(n)<lo<=hi<prev
        if n==10:assert hi<Q(585935,10**6)
        prev=lo
        if n in [0,1,2,8,10,18,34]:
            out.append(dict(n=n,intercept=str(a),times_pi=str(b),table_upper_scaled_1e12=1+int(hi*10**12),
                            pulse=str(one(n))))
    print(json.dumps(dict(caps=out,angular_weights=beta_test(),orders=35),sort_keys=True))

if __name__=='__main__':main()
