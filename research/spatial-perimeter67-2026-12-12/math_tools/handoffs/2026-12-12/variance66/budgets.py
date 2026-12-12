"""Nonnegative cost columns for every length pair, from exact integer moments."""
from collections import Counter
from functools import lru_cache
from math import comb
from itertools import combinations
from mag import F,ceilq,end
from triple import N,third
from visits import exact,penalty
from pairs import V,E,exact_pair,orbits
from matching import grid_checks

DEN=10**25
RATES=(F(2,3),F(22,27),F(25,27),F(1))
MASKS=(0,1,3,7)


def ceiling(x):
    return (x.numerator*DEN+x.denominator-1)//x.denominator


def index():
    for i in range(5,N):
        for j in range(2,i+1):
            yield 2*i,2*j


def geometry():
    adj=grid_checks()
    face=frozenset((0,1,3*E[0][1]+1,3*E[1][1]))
    rim=set().union(*(adj[e] for e in face))-face
    assert len(rim)==28 and all(len(adj[e]&face)<=2 for e in rim)
    colors=((0,1,2),(0,2,3),(3,1,0),(3,2,1),(1,3,2),(1,0,3),(2,3,0),(2,0,1))
    cols=[colors[sum((x%2)<<k for k,x in enumerate(V[i]))][d] for i,j,d in E]
    assert all(cols[e]!=cols[f] for e in adj for f in adj[e])
    def orbit(a,b):
        return orbits(0)[0][tuple(sorted((a,b)))]
    return [Counter(orbit(a,b) for a,b in combinations(face,2)),
            Counter(orbit(a,b) for a in face for b in rim),
            Counter(orbit(a,b) for a,b in combinations(rim,2))]


@lru_cache(None)
def repeat(h):
    X=exact(h)[0]
    counts=orbits(h)[1]
    rows=exact_pair(h)
    out=[]
    for i,row in enumerate(X):
        n=2*i
        vals=tuple(n*(n-1)*x-2*sum(y*rows[k][i][j] for k,y in counts.items()) for j,x in enumerate(row))
        assert min(vals)>=0 and vals[1]>=2*vals[0] and vals[0]*vals[2]>=vals[1]**2
        out.append(vals)
    return out


def costs(b):
    t,gamma,e=end(b)
    assert gamma==RATES[0]
    L=len(RATES)
    mixed={n:[0]*(9*L+1) for n in range(10,2*N,2)}
    both={k:[0]*(6*L+1) for k in index()}
    outside=geometry()
    for h in MASKS:
        mult=comb(3,h.bit_count())
        X=exact(h)
        U=repeat(h)
        W=exact_pair(h)
        weights=orbits(h)[1]
        for l,lam in enumerate(RATES):
            rows={}
            for i in range(2+(h==0),N):
                n=2*i
                rate=t**n
                def paid(row,scale=1):
                    return ceiling(rate*penalty(row[i],n,lam)/scale)
                M=paid(X[0])
                R=paid(U)
                D=tuple(paid(col,64) for col in X[1:])
                A={k:paid(w) for k,w in W.items()}
                rows[n]=(M,R,D,A)
                if h==0 and n>=10:
                    assert len(set(D))==1
                    nr=(R*n+191)//192
                    terms=[M,4*D[0],28*D[0]]
                    terms.extend(sum(c*A[k] for k,c in counts.items()) for counts in outside)
                    terms.extend([R,4*nr,28*nr])
                    for u,y in enumerate(terms):
                        mixed[n][u*L+l]=y
            for n,m in index():
                if m not in rows:continue
                M,R,D,A=rows[n]
                B,S,H,C=rows[m]
                arr=(M*B,64*sum(x*y for x,y in zip(D,H)),sum(c*A[k]*C[k] for k,c in weights.items()),
                     M*S+R*B,n*R*max(H)+m*S*max(D),R*S)
                for u,y in enumerate(arr):
                    both[n,m][u*L+l]+=mult*y
    W,A=third()
    assert W[2][2]==3072 and A[2]==0
    for n,m in index():
        both[n,m][-1]=ceiling(W[n//2][m//2]*t**(n+m))*DEN
    for n in mixed:
        mixed[n][-1]=ceiling(A[n//2]*t**n)
    return both,mixed

