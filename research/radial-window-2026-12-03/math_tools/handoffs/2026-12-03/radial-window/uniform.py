"""Rigorous rational costs for the same three spatial trials. Standard library."""
from fractions import Fraction as Q
from math import factorial as fac, isqrt
from itertools import combinations,product
import json

def root(x,up=False):
    p=10**48
    n=isqrt(x.numerator*p*p//x.denominator)
    return Q(n+int(up),p)
def bh(n):
    v=Q(9**n,fac(n))
    total=v
    for k in range(1,61):
        v*=Q(81,k*(k+n))
        total+=v
    ratio=Q(81,61*(61+n))
    return total,total+v*ratio/(1-ratio)
def poly_bound():
    den=bh(1)[0]
    e=Q(1,2)+(25*bh(25)[1]+23*bh(23)[1])/(4*den)
    assert e<Q('0.50001')<Q('0.708')**2
    return e
def coeffs(lo,hi,restricted=False):
    # upper cost N for all beta in [lo,hi]
    r=12*hi/(root(9+144*hi**2)+3)
    N=4*hi*r+24*r*r+192/(root(9*lo**2+4)+2)+64/lo**2
    b=Q(2087,10000)
    e=Q(708,1000)*hi/44
    a=Q(1915,1000)+e
    L=1+Q(1,10**70)
    g=(b-e)**2; B=b*b-(L*L if restricted else Q(1637,1000))*e*e
    assert g>B/2>0 and N>b*b
    z=(g+B)**2/(4*g*(N-b*b))
    # retain s^3, then a uniform lower multiplier for 1+s
    r0=B/(N-b*b)
    X=g*z**3*(1+r0)
    h=X*X/((2*L*L if restricted else 6)*a*a)
    x2=h/(root(Q(2),True)*3*a*a)
    return N,h,x2,3*x2/(L*L)
def check_tensor():
    # multiplication table for oriented unit quaternions
    table=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    def trace(t):
        state=1
        for a in t:state=table[abs(state)-1][a]*(1 if state>0 else -1)
        return state if abs(state)==1 else 0
    count=0
    for j in range(1,5):
        for I in combinations(range(4),j):
            rem=[t for t in range(4) if t not in I]
            def tensor(b):
                v=[0]*4
                for l,i in enumerate(rem):v[i]=b[l]
                for keys in product(range(4),repeat=j):
                    for l,i in enumerate(I):v[i]=keys[l]
                    yield trace(v)
            features={v:list(tensor(v)) for v in product(range(4),repeat=4-j)}
            for s,x in features.items():
                for t,y in features.items():
                    cross=sum(u*v for u,v in zip(x,y))
                    assert abs(cross)<=4**(j-1)
                    if s==t:assert cross==4**(j-1)
                    if j==3:assert cross==16*int(s==t)
                    if j==2 and (I[1]-I[0])==2:assert cross==4*int(s==t)
                    count+=1
    return count
def main():
    b2=Q(1,26)+Q(5,36)*(Q(7,48)-Q(1,52))*Q(14,48)
    assert b2==Q(23501,539136)>Q(2087,10000)**2
    assert Q(1915,1000)**2>Q(11,3)
    assert 1+Q(2)*Q(1000,3141)<Q(1637,1000)
    u=poly_bound()
    steps=256
    values=[coeffs(2+Q(i,steps),2+Q(i+1,steps)) for i in range(steps)]
    N=max(t[0] for t in values)
    assert N<65
    h=min(t[1] for t in values)
    x=root(min(t[2] for t in values))
    def share(m):return max(x-Q(1,2**(m+1)),Q(0))**2/2
    assert share(421)>Q('1e-25')
    L=1+Q(1,10**70)
    assert 288*3*Q(1,2**422)/h**2<L-1
    more=[coeffs(2+Q(i,steps),2+Q(i+1,steps),True) for i in range(steps)]
    y,z=[root(min(row[i] for row in more)) for i in (2,3)]
    def cheb(m):
        a,b=1,3
        for j in range(m):a,b=b,6*b-a
        return Q(1,b)
    def fee(amp,eps=Q(1,2**422),scale=Q(1)):
        return format(float(max(Q(0),amp-eps)**2/(2*scale**2)),'.13g')
    return dict(exact_old_kernel={'single':fee(y),'combined':fee(z),'eps':str(L-1),
       'chebyshev_new_only':{t:[fee(w,cheb(t),1+cheb(t)) for w in (y,z)]
         for t in (14,15,16,17,18,20,24)}}, intervals=steps,b2=str(b2),T12_second_upper=format(float(u),'.12g'),
       tensor_cross_cases=check_tensor(),N_uniform_max=format(float(N),'.13g'),H_floor=format(float(h),'.13g'),
       x_floor=str(x),single_winner_by_order={m:format(float(share(m)),'.13g') for m in (39,40,41,42,43,44,421)},
       denominator='unmodified three-column W, same old Z421')
if __name__=='__main__':print(json.dumps(main(),indent=2))
