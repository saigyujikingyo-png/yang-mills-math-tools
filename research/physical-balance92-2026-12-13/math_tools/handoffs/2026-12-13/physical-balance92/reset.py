"""Two real short rings, midpoint orientations and exact conditional resets."""
from fractions import Fraction as F
from itertools import product
from math import comb
from functools import lru_cache
import json


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


@lru_cache(None)
def count(p,n):
    # Counts before n positive visits, with the negative count stopped at n.
    probs=[comb(j+n-1,j)*p**n*(1-p)**j for j in range(n)]
    probs.append(1-sum(probs))
    assert all(q>=0 for q in probs)
    return sum(F(j,n)*q for j,q in enumerate(probs))


def expectation(v,w):
    return sum(x*y for x,y in zip(v,w,strict=True))


def tick(T,x,y,z,w,d):
    states=list(product(range(2),repeat=3))
    def weight(entry):
        s,u,v=entry
        a,b=(w,z) if s else (z,w)
        return T[x][u]*T[u][a]*T[y][v]*T[v][b]
    raw=[weight(e) for e in states]
    laws=[]
    for col in range(3):
        rows=[]
        for e in states:
            row=[val if f[:col]+f[col+1:]==e[:col]+e[col+1:] else 0
                 for val,f in zip(raw,states,strict=True)]
            rows.append([F(v,sum(row)) for v in row])
        laws.append(rows)
    # Symmetric scan, also keeping the duplicate signs at coincident ends.
    P=mm(mm(laws[1],laws[2]),mm(laws[0],mm(laws[2],laws[1])))
    for i in range(8):
        for j in range(8):
            assert raw[i]*P[i][j]==raw[j]*P[j][i]
    A=[sum(raw[n] for n,v in enumerate(states) if v[0]==a) for a in (0,1)]
    assert A[0]==d[x][z]*d[y][w] and A[1]==d[x][w]*d[y][z]
    aq=A[0]**2+A[1]**2
    R=F(2*A[0]*A[1],aq)
    a=F(aq,sum(A)**2)
    assert 1/a-1==R
    same=[(i,j) for i,j in product(range(8),repeat=2) if states[i][0]==states[j][0]]
    nu=[F(raw[i]*raw[j],aq) for i,j in same]
    assert sum(nu)==1
    before=F(1)
    for power in (1,2):
        p=[sum(P[i][k]*P[j][l] for k,l in same) for i,j in same]
        assert min(p)>0
        # The weighted test is evaluated from the separate transition matrices.
        weights=[1+(i+3*j)%5 for i,j in same]
        K=[sum(P[i][k]*P[j][l]*g for (k,l),g in zip(same,weights,strict=True))
           for i,j in same]
        assert expectation(nu,[g/b for g,b in zip(weights,K,strict=True)])<=1/a
        delta=expectation(nu,p)-a
        assert 0<=delta<=before
        before=delta
        inv=expectation(nu,[1/t for t in p])
        dev=expectation(nu,[(t-a)**2/t for t in p])
        assert inv<=1/a and dev==delta+a*a*inv-a<=delta
        for n in (1,2,5):
            assert expectation(nu,[count(t,n) for t in p])<=R
        P=mm(P,P)
    return aq,R


def main():
    if not __debug__:
        raise RuntimeError('assertions required')
    totals=arms=0
    for u,v in ((3,2),(2,2),(4,1),(2,6),(8,2),(1,1)):
        T=[[u,1],[1,v]]
        d=mm(T,T)
        full=mm(d,d)
        for x,y in product(range(2),repeat=2):
            mass=F(0)
            num=F(0)
            for z,w in ((0,0),(0,1),(1,1)):
                aq,R=tick(T,x,y,z,w,d)
                weight=F(aq,1+(z==w))
                mass+=weight
                num+=weight*R
                arms+=1
            assert (mass,num)==(full[x][x]*full[y][y],full[x][y]**2)
            totals+=1
    # Expected truncated odds on an uncorrected, sign-alternating kernel.
    bad=count(F(1,2),2)
    assert bad==F(5,8)>F(1,2)
    # The two-binomial implementation gives the same stopped second moment.
    for p,n in product((F(1,6),F(1,3),F(1,2),F(2,3),F(4,5)),range(1,7)):
        probs=F(0)
        for k in range(n,2*n):
            probs+=comb(k-1,n-1)*p**(k-n)*(1-p)**n
            probs+=F(k-n,n)*comb(k-1,n-1)*(1-p)**(k-n)*p**n
        assert probs==count(p,n)
    print(json.dumps(dict(conditional=arms,anchor=totals,powers=2,stops=30,
                          nonpositive=str(bad)),sort_keys=True))


if __name__=='__main__':
    main()
