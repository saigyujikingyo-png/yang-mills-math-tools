"""Exact finite checks for the selector, packing, and electric sectors."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def plateau():
    count=0
    for n in range(1,8):
        for u in combinations_with_replacement(range(1,5),n):
            p=[Q(x,sum(u)) for x in reversed(u)]
            s2=sum(x*x for x in p)
            for m,q,t in product((2,3,5),(2,4),(Q(1,6),Q(1,3))):
                good=sum(x for i,x in enumerate(p,1) if m*i>n or x>q*p[m*i-1])
                ell=sum(x*q>=t for x in p)//m
                for r in set((ell+1,n)):
                    if r>n: continue
                    # The smaller trial need not span the top eigenspace.
                    for w in set((sum(p[:r]),sum(p[-r:]))):
                        h=1-Q(ell,r)
                        err=ell*h*(s2-w**2/r)
                        gap=h*w-(r-ell)*t-good
                        assert err>=max(0,gap)**2
                        count+=1
    return count

def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for x in range(n+1):
            for a in compositions(n-x,k-1):yield (x,)+a

def flux():
    chi=[[(-1)**((i&j).bit_count()) for j in range(8)] for i in range(8)]
    tested=ok=0
    for v in compositions(8,8):
        z=[sum(a*b for a,b in zip(v,row)) for row in chi]
        tested+=1
        for b in (1,2,4,7):
            assert sum(z[w] for w in range(8) if chi[w][b]==1)==4*(v[0]+v[b])
        if min(z[:7])<0:continue
        ok+=1
        assert min(v[0]+v[b] for b in (1,2,4,7))>=2
    odd=[i.bit_count()%2 for i in range(8)]
    z=[sum(a*b for a,b in zip(odd,row)) for row in chi]
    assert z==[4,0,0,0,0,0,0,-4]
    return [tested,ok,z]

def packing(k,d):
    def rec(x,h):
        if not h: return x
        size=k**(h-1)
        sub=[rec((x>>(i*size))&((1<<size)-1),h-1) for i in range(k)]
        if min(sub)!=0:return -1
        return sum(sub)
    m=max(rec(x,d) for x in range(1<<(k**d)))
    assert m==(k-1)**d
    return [k,d,m]

def selector():
    # Deterministic diagonal thermal inputs and weighted nonnegative column table.
    cases=0
    for n in (2,3,5):
        for m,q in product((2,3),(1,2,5)):
            p=[Q(2*(n-i),n*(n+1)) for i in range(n)]
            a=[[Q(((i+1)*7+(l+1)*5)%9,11) for l in range(n)] for i in range(n)]
            col=[sum(t) for t in zip(*a)]
            cost=sum(t*t for t in col)
            lhs=Q(0)
            for l in range(n):
                js=[i for i in range(n) if (m*(i+1)>n or p[i]>q*p[m*(i+1)-1]) and p[i]<=q*p[l]]
                assert all(l+1<m*(i+1) and p[i]<=p[l//m] for i in js)
                lhs+=p[l//m]*sum(a[i][l] for i in js)**2
            assert sum(p[l//m] for l in range(n))<=m
            assert lhs<=cost
            cases+=1
    return cases

def data():
    return dict(plateau=plateau(),flux=flux(),selector=selector(),
                trees=[packing(k,d) for k,d in ((2,4),(3,2),(4,2))])
if __name__=="__main__":
    import json
    print(json.dumps(data(),indent=2))

