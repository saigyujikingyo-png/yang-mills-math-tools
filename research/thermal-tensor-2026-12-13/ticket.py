"""Certify one finite labeled heat table. JSON accepts integer or string rationals.

All logarithms use natural units. No access to an ensemble is assumed.
Input examples and formula numbers are in SINE.md.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from itertools import product
from pathlib import Path
import json
import sys

from capacity import logbox

GRID=10**15
ROOT=10**24


def rat(x):
    if type(x) not in (int,str):
        raise ValueError("write exact rationals as strings or integers")
    return F(x)


def sqrtbox(x):
    if x<0:
        raise ValueError("negative radicand")
    r=isqrt((x.numerator*ROOT**2)//x.denominator)
    return F(r,ROOT),F(r+1,ROOT)


def d(x):
    x=abs(x)
    if x>=1:
        raise ValueError("this check is for interior binary parameters")
    a,b=logbox(1+x),logbox(1-x)
    return [(a[i]*(1+x)+b[i]*(1-x))/2 for i in (0,1)]


def rank_psd(B):
    n=len(B)
    A=[row[:] for row in B]
    if any(len(row)!=n for row in A) or any(A[i][j]!=A[j][i]
                                           for i,j in product(range(n),repeat=2)):
        raise ValueError("expected symmetric square Gram")
    rank=0
    for i in range(n):
        v=A[i][i]
        if v<0 or (not v and any(A[i][i+1:])):
            raise ValueError("Gram is not positive semidefinite")
        if v:
            rank+=1
            for j,k in product(range(i+1,n),repeat=2):
                A[j][k]-=A[j][i]*A[i][k]/v
    return rank


def floor(x):
    return x*GRID//1


def ceil(x):
    return -floor(-x)


def sign_problem(M,extra):
    n=len(M)
    candidates=0
    def signs():
        for row in extra:
            if len(row)!=n or any(type(x)!=int or x not in (-1,0,1) for x in row):
                raise ValueError("each sign must be an integer in {-1,0,1}")
            yield tuple(row)
        for i in range(n):
            yield tuple(int(i==j) for j in range(n))
        if n<=16:
            for tail in product((-1,1),repeat=n-1):
                yield (1,)+tail
        else:
            yield (1,)*n
    best=(F(-1),())
    for row in signs():
        candidates+=1
        q=sum(M[i][j]*row[i]*row[j] for i in range(n) for j in range(n))
        best=max(best,(q,row))
    return best,candidates


def certificate(raw):
    pi=[rat(t) for t in raw["pi"]]
    B=[[rat(t) for t in r] for r in raw["B"]]
    n=len(pi)
    if not n or len(B)!=n or min(pi)<=0 or sum(pi)!=1:
        raise ValueError("positive normalized label probabilities required")
    rank=rank_psd(B)
    if any(B[i][i]>F(1,4) for i in range(n)):
        raise ValueError("max diagonal exceeds 1/4")
    N=raw["N"]
    eps=rat(raw["epsilon"])
    k=raw["terms"]
    if type(N)!=int or N<1 or type(k)!=int or k<1 or not 0<eps<1:
        raise ValueError("bad N, terms or epsilon")
    T=sum(pi[i]*B[i][i] for i in range(n))
    U=sum(pi[i]*B[i][i]**2 for i in range(n))
    M=[[pi[i]*pi[j]*B[i][j] for j in range(n)] for i in range(n)]
    diag=sum(M[i][i] for i in range(n))
    (q,sign),visited=sign_problem(M,raw.get("signs",[]))
    S=sum(M[i][j]*B[i][j] for i,j in product(range(n),repeat=2))
    assert 0<=q<=T and S<=T*T
    if n<=16:
        assert q>=diag
    mi=[0,0]
    for i,j in product(range(n),repeat=2):
        vals=d(B[i][j])
        for z in (0,1):
            mi[z]+=pi[i]*pi[j]*vals[z]
    lo,hi=sqrtbox(q)
    W=max(F(0),2*d(lo)[0]-d(q)[1])
    wlower=max(W,T-mi[1])
    wupper=T-mi[0]+4*U
    assert wlower<=wupper
    l=logbox(1/(1-eps))[1]
    L=max(F(0),N*W-l-F(8,3)*sqrtbox(2*N*l)[1])
    c=F(comb(2*k,k),4**k*(2*k+1))
    err=min(F(1),sqrtbox(F(2*N,3)*S)[1]*2*c/4**k)
    # Uniform numerical constants in S4 and the odd-tensor tail.
    assert logbox(F(2))[1]<F(694,1000)
    assert sum(F(1,factorial(i)) for i in range(8))+F(9,8*factorial(8))<F(272,100)
    assert F(1,2)+6*F(194,1000)*F(272,100)*F(24,23)**2<4
    assert F(1,3)/(1-F(1,13440))*F(24,23)<F(1,2)
    return dict(unit=GRID,labels=n,rank_gram=rank,T=str(T),U=str(U),
                selected_signs=sign,candidates=visited,exhaustive=n<=16,
                q=str(q),independent_KL=[floor(mi[0]),ceil(mi[1])],
                exact_Wyner=[floor(wlower),ceil(wupper)],
                relaxed_cost=[floor(W),ceil(2*sqrtbox(S)[1])],
                N=N,epsilon=str(eps),log_mixture_rank_lower=floor(L),
                retained_odd_terms=k,truncation_total_TV_upper=ceil(err))


def smoke():
    for B in ([[0,1],[1,1]],[[1,2],[2,1]],[[1,2],[3,1]]):
        try:
            rank_psd(B)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid Gram passed")
    assert rank_psd([[F(1),F(0)],[F(0),F(0)]])==1


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    smoke()
    src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("ticket-input.json")
    print(json.dumps(certificate(json.loads(src.read_text())),indent=2))
