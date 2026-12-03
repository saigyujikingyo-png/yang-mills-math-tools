"""Exact Casimir substitution with the beta^(1-j) factors kept separately."""
from fractions import Fraction as Q
from math import factorial as fac, isqrt
from itertools import product
import json

def sqrt_hi(q):
    t=10**14
    return Q(1+isqrt(q.numerator*t*t//q.denominator),t)
def mul(x,y):
    out={}
    for (i,j),v in x.items():
        for (a,b),w in y.items():
            r=i+a,j+b
            out[r]=out.get(r,0)+v*w
    return out
def all_deriv():
    t={(0,2):Q(1),(1,1):Q(3),(2,0):Q(4),(3,0):Q(1,250),(4,0):Q(1,500000)}
    p={(0,0):Q(1)}
    bounds={}
    for k in range(1,13):
        p=mul(t,p)
        if k<=1:continue
        v=Q(0)
        for (i,j),a in p.items():
            if i==0:continue
            for (r,s),b in p.items():
                if i!=r:continue
                u=(j+s+1)//2
                v+=fac(i)*a*b*(3*fac(u)*2**u if u else 1)
        bounds[k]=sqrt_hi(v)
    return bounds
def shiftT():
    a,b=[1],[1,-1]
    for _ in range(2,13):
        out=[0]*(len(b)+1)
        for i,x in enumerate(b):
            out[i]+=2*x;out[i+1]-=2*x
        for i,x in enumerate(a):out[i]-=x
        a,b=b,out
    assert b[:3]==[1,-144,3432]
    return b
def main():
    D=all_deriv()
    coeff=shiftT()
    B=10**6
    g=Q(1,9)
    N=330
    M=21
    K=N+8*M*M
    J=g*g/(2*(N-g))
    b=J*(J/K)**2/8
    R=b/(4*361)
    assert Q(3,2)*2<=B and 2+Q(3,B)<=Q(201,100)
    assert Q(201,100)*sqrt_hi(Q(319,4))+D[2]/B <18
    assert 2*Q(2087,10000)-D[2]/B>Q(1,3)
    assert sqrt_hi(Q(459,2))+sqrt_hi(Q(34))<M
    assert Q(47,22)*19<41 and 4*Q(201,100)**2<17
    def needed(base):
        h=2+Q(3,base)
        return D[2]+h*sum(abs(coeff[k])*D[k]/(188*base**(k-2)) for k in range(2,13))
    err=needed(B)
    thresh=sqrt_hi(4*err**2/b)
    B0=(thresh.numerator//thresh.denominator+1)
    assert B0>B and 4*err**2<b*B0**2
    checks=0
    for x,y in product(range(1,8),repeat=2):
        for l in (4,6,8,10):
            row=(x**l-y**l)*(Q(1,y*y)-Q(1,x*x))
            assert row>=0
            checks+=1
    return dict(C_derivative_by_k={k:format(float(d),'.9g') for k,d in D.items()},
       T12_at_one_minus_z=coeff,contact_pairs=checks,guard=B,D_error_beta_upper=str(err),
       D_error_beta_display=format(float(err),'.12g'),beta_sufficient=B0,
       J=str(J),K=K,b=str(b),b_display=format(float(b),'.12g'),R=str(R),
       large_prefactor=str(b/68),large_rate_base=str(R/4),large_base_display=format(float(R/4),'.12g'))
if __name__=='__main__':print(json.dumps(main(),indent=2))
