"""Paired anchors on the full 176-orbit Wilson table. All margins outward."""
from pathlib import Path
import sys
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
import json
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'physical-balance92'))
from rotor import wilson,exact_K,SCALE
from return_circle import orbits,range_lambda


S=10**40


def ceil(a,b):
    return -((-a)//b)


def raise_norm(a,n):
    """Lower integer approximation to S*(a/S)^n, n>=1."""
    r=S
    while n>0:
        if n%2:
            r=r*a//S
        a=a*a//S
        n//=2
    return r


def binary(u,d):
    m=isqrt((4*u*(d-u)*S*S)//(d*d))
    return m,min(S,m+1)


def outer(f,l,h,d):
    lo=min(f(l,d)[0],f(h,d)[0])
    hi=S if 2*l<=d<=2*h else max(f(l,d)[1],f(h,d)[1])
    assert 0<=lo<=hi<=S
    return lo,hi


def real_row(p,q,D,reference):
    assert sum(p)==sum(q)==D
    groups=defaultdict(lambda:[0,0])
    for a,b in zip(p,q,strict=True):
        v=groups[F(a,b)]
        v[0]+=a
        v[1]+=b
    bins=list(groups.values())
    size=len(bins)
    scores=defaultdict(lambda:[0,0])
    fee=0
    for a,b in bins:
        u=a+b
        # Common free-anchor refresh / label exchange rate (30)
        dl=sum((A*B*u*S)//(D*(a*B+b*A)) for A,B in bins)
        du=min(S,dl+size)
        assert 0<dl<=du<=S
        C=isqrt(a*b*S*S)
        fee+=ceil((C+1)*S,dl)
        for n in [1,2,4,16]:
            x=raise_norm(S-du,n)
            y=min(S,raise_norm(S-dl,n)+n)
            # full probabilities indexed by their original label
            for L,H,W in [(a*(S-y),a*(S-x),b),(a*S+b*x,a*S+b*y,a)]:
                z0,z1=outer(binary,L,H,u*S)
                scores['rounds'+str(n)][0]+=W*z0
                scores['rounds'+str(n)][1]+=W*z1
                if n==1:
                    b0,b1=4*L*(u*S-L),4*H*(u*S-H)
                    S2=(u*S)**2
                    lower=min(b0,b1)*S//S2
                    upper=S if 2*L<=u*S<=2*H else ceil(max(b0,b1)*S,S2)
                    scores['parity1'][0]+=W*lower
                    scores['parity1'][1]+=W*upper
        scores['ideal'][0]+=2*C
        scores['ideal'][1]+=2*(C+1)
    result={k:(l//(2*D),ceil(h,2*D)) for k,(l,h) in scores.items()}
    A=result['ideal']
    assert A[0]**2*reference.denominator<=S*S*reference.numerator<=A[1]**2*reference.denominator
    assert fee*100<119*S*D
    result['both_pinned']=(int(reference*S),ceil(reference.numerator*S,reference.denominator))
    prev=(0,0)
    for n in (1,2,4,16):
        nxt=result['rounds'+str(n)]
        assert nxt[1]>=prev[0]
        assert (A[1]-nxt[0])*(n+1)**(n+1)*100<119*S*n**n
        assert nxt[1]>=result['both_pinned'][0]
        prev=nxt
    assert result['parity1'][0]<=result['rounds1'][1]
    return result,ceil(fee*SCALE,D*S),min(sum(p),sum(q)),size


def orbit(b):
    T,_=wilson(b)
    pairs,idx,classes=orbits(T)
    V=np.linalg.matrix_power(T,b)
    J=V*V.T
    h=J.sum(1)
    Z=sum(h)
    K=exact_K(V,Z)
    H=V@V
    assert list(h)==list(H.diagonal())
    data=[real_row(list(J[x]*h[y]),list(J[y]*h[x]),h[x]*h[y],
                  F(H[x,y]*H[y,x],h[x]*h[y])) for x,y in pairs]
    def cond(k,w):
        return [[sum(data[idx[(row[0],y)]][0][k][w]*h[y] for y in cols)
                 for cols in classes] for row in classes]
    out={}
    for k in data[0][0]:
        A,B=cond(k,0),cond(k,1)
        out[k]=range_lambda(A,B,S*Z)
        assert out[k][1]-out[k][0]<=2
    assert out['ideal'][1]*K[1]>=SCALE**2>=out['ideal'][0]*K[0]
    assert out['both_pinned'][1]<out['rounds1'][0]<out['rounds2'][0]<=out['rounds4'][1]
    return {'lambda':out,'pairs':len(data),'largest_partition':max(v[3] for v in data),
            'inverse_cost_high':max(v[1] for v in data)}


def bounds():
    q=F(1)
    s=F(0)
    # q_j denotes ((1/4)_j/j!)^2.
    # Here q_{j+1} / q_j <= 1 - 1.4/(j+1) for all j>=5.
    # The supersequence (j+1)q_j drops by >= .4 q_j after index 5.
    for n in range(2001):
        a=q/F(4*(n+1)**2)*F((4*n+1)**2,4)
        if n>=5:
            assert (n+1)*q-(n+2)*a>=F(2,5)*q
        s+=q
        q=a
    hi=s+F(5,2)*2002*q
    assert F(117,100)<s<hi<F(119,100)
    return int(s*SCALE),ceil(hi.numerator*SCALE,hi.denominator)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    print(json.dumps({'Q8':{b:orbit(b) for b in (2,4,8,12)},
                      'us':SCALE,'constant':bounds()},sort_keys=True))
