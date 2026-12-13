"""Integer enclosures for the conditional identification experiment (1)-(22)."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, comb
from collections import defaultdict
from pathlib import Path
import sys
import json

S = 10**70
OUT = 10**14
E = S//10**16
B = 512


def up(n,d):
    return -((-n)//d)


def mul(x,y):
    return (x[0]*y[0]//S, up(x[1]*y[1],S))


def power(x,k):
    assert k >= 0
    r = S,S
    while k:
        if k & 1:
            r = mul(r,x)
        k >>= 1
        if k:
            x = mul(x,x)
    return r


def exp_small(a):
    # Taylor 121 and the first omitted term, for 0 <= a <= 1
    assert 0 <= a <= 1
    y = sum(a**k/factorial(k) for k in range(122))
    z = y + 2*a**122/factorial(122)
    return int(S*y), up(z.numerator*S,z.denominator)


def reciprocal(x):
    assert x[0]>0
    return S**2//x[1], up(S**2,x[0])


@lru_cache(None)
def tables():
    # exp(-i), exp(-j/512), exp(-k/512^2), exp(-l/512^3)
    tabs = []
    for b in (1,B,B**2,B**3):
        base = reciprocal(exp_small(F(1,b)))
        t = [(S,S)]
        for _ in range(1,B):
            t.append(mul(t[-1],base))
        tabs.append(t)
    assert (sum(F(3**k, factorial(k)) for k in range(8)))**60>S
    assert S//B**3*B**3==S
    return tabs


def neg(lo,hi,tabs):
    assert 0 <= lo <= hi
    if lo >= 180*S:
        return 0,1
    # evaluate at the lower argument, then use Lip(exp(-x)) <= 1.
    i,u = divmod(lo,S)
    j,u = divmod(u,S//B)
    k,u = divmod(u,S//B**2)
    l,u = divmod(u,S//B**3)
    x = mul(mul(tabs[0][i],tabs[1][j]),mul(tabs[2][k],tabs[3][l]))
    # Even Taylor of order 6 is upper. Remainder < S / (7! * 512^21).
    a = b = S
    for d in range(6,0,-1):
        a,b = S-up(u*b,d*S), S-(u*a//(d*S))
    a -= up(S,factorial(7)*B**21)
    a,b = mul(x,(a,b))
    return max(0,a-(hi-lo)),min(S,b)


@lru_cache(None)
def nodes():
    a = exp_small(F(1,8))
    assert (F(283,100)/(F(power(a,315)[0],S)-1)
            +F(2*S,power(a,336)[0]))<F(1,10**16)
    assert F(314,100)**2*4>F(315,8)
    return [power(a if k>=0 else reciprocal(a),abs(k)) for k in range(-336,337)]


def row_summary(weights,joint):
    # Integer masses, using a common denominator for each of the two rows.
    sw,sj = sum(weights),sum(joint)
    assert min(weights)>0 and min(joint)>=0 and sj>0
    bins = defaultdict(lambda:[0,0])
    for v,p in zip(weights,joint,strict=True):
        q = F(p*sw, v*sj)
        bins[q][0] += v
        bins[q][1] += p
    return tuple((v,p,int(q*S)) for q,(v,p) in sorted(bins.items())),sw,sj


def match(row,n):
    weights,sw,sj = row
    t = tables()
    low,high = 0,0
    for a,b in nodes():
        h0=h1=m0=m1=0
        for v,p,q in weights:
            lo,hi = neg(a*q//(S*n),up(b*(q+1),S*n),t)
            h0 += v*lo
            h1 += v*hi
            m0 += p*lo
            m1 += p*hi
        h = h0//sw, up(h1,sw)
        m = m0//sj, up(m1,sj)
        l,r = mul(mul(m,m), power(h,n-2))
        low += a*l
        high += b*r
    lo = max(0,low*(n-1)//(8*n*S)-E)
    hi = min(S,up(high*(n-1),8*n*S)+E)
    assert 0<=lo<=hi<=S and hi-lo<=3*E
    return S-hi,S-lo


def q(n,a):
    if a==0:
        return F(1)
    return (1-(1-a)**n)/(n*a)


def lower_lambda(n,px):
    # Large n uses a geometric series by outward integer powering.
    assert px[1]*n>=S
    lo,hi=0,OUT
    while hi-lo>1:
        m=(lo+hi)//2
        v=S//OUT*m
        if (S-power((S-v,S-v),n)[1])*S >= n*v*px[1]:
            lo=m
        else:
            hi=m
    return lo


def exact(weights,joint,n):
    w=[F(v,sum(weights)) for v in weights]
    P=[F(v,sum(joint)) for v in joint]
    L=[p/v for v,p in zip(w,P,strict=True)]
    def val(a,b):
        ls=[L[i] for i in a]
        return b*sum(x*x for x in ls)/(n*sum(ls)) if sum(ls) else F(0)
    def rec(a,b):
        if len(a)==n:
            return val(a,b)
        return sum(rec(a+[i],b*v) for i,v in enumerate(w))
    return rec([],F(1))


def small():
    total=0
    for W,J in [([1,1],[0,1]),([3,3],[1,1]),([1,3,4],[5,0,2]),
                ([22,3,17],[21,9,12]),([10**15,1],[1,3]),
                ([1,10**30],[10**27,1]),([13,10**70],[93,1])]:
        row=row_summary(W,J)
        seq=[F(1)]
        a=2*(1-exact(W,J,2))
        for n in range(2,8):
            p=exact(W,J,n)
            seq.append(p)
            l,u=match(row,n)
            assert l<=p*S<=u and p>=q(n,a)
            total+=1
        vals=[(i+1)*s-i*seq[i-1] for i,s in enumerate(seq)]
        while vals:
            assert min(vals)>=0
            vals=[v-w for v,w in zip(vals,vals[1:])]
    unif=0
    for k in (1,2,10,10**3,10**6,10**9):
        W,J=([1],[1]) if k==1 else ([1,k-1],[1,0])
        for n in (2,5,100,10**6,10**12):
            l,u=match(row_summary(W,J),n)
            r=S-S//k
            a,b=power((r,r+1),n)
            assert l*n<=k*(S-b)<=k*(S-a)<=u*n
            unif+=1
    return total,unif


def block(b):
    # The non-symmetric coordinate matrix is diagonally similar to a positive one.
    import numpy as np
    from rotor import wilson,exact_K,information,interval
    from return_circle import orbits
    A,W=wilson(b)
    V=np.linalg.matrix_power(A,b)
    J=V*V.T
    Z=J.sum()
    K=exact_K(V,Z)
    Vclasses=orbits(A)[2]
    weights=list(J.sum(1))
    stack=[]
    for ids in Vclasses:
        r=row_summary(weights,list(J[ids[0]]))
        for k in ids:
            assert row_summary(weights,list(J[k]))==r
        stack.append((sum(weights[k] for k in ids),r))
    assert len(stack)==7 and sum(h for h,_ in stack)==Z
    C=W.T@J@W
    c0,c1=information(J)
    d0,d1=information(C)
    out={'cases':{},'K':K,'missing':interval(c0-d1,c1-d0)}
    for n in [2,4,16,256,10**6]:
        intervals=[(h,*match(r,n)) for h,r in stack]
        l=sum(h*t for h,t,_ in intervals)//Z
        u=up(sum(h*t for h,_,t in intervals),Z)
        lam=lower_lambda(n,(l,u))
        assert lam*K[1]<=OUT*10**12
        lc,uc=match(row_summary(list(C.sum(1)),list(C[0])),n)
        for t in range(1,len(C)):
            assert row_summary(list(C.sum(1)),list(C[t]))==row_summary(list(C.sum(1)),list(C[0]))
        assert uc<=l and F(u-lc,S)<=c1-d0
        e=S-uc
        # Test the independent direct (14) bounds with both K and e_fine.
        c=F(S,e)*(c1-d0)
        assert 0<c<=1
        a=exp_small(F(S,S-lc)*(c0-d1))[0]
        assert 2*(S-lc)*K[1]<=(n-1)*a*10**12
        assert (S-u)*a*a>=(S-lc)*S*S
        out['cases'][n]={'true':[l*OUT//S,up(u*OUT,S)],
                         'two_bits':[lc*OUT//S,up(uc*OUT,S)],'lambda_floor':lam}
    return out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'physical-balance92'))
    data={'small':small(),'Q8':{b:block(b) for b in (2,4,8,12)},
          'units':{'K_and_missing':10**12,'rates_and_lambda':OUT}}
    print(json.dumps(data,sort_keys=True))
