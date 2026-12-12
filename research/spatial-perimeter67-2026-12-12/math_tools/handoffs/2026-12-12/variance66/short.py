"""Exhaustively compress all projected products through eight steps."""
from mag import *
from matching import grid_checks
from pairs import E,V,group
from visits import exact
from collections import defaultdict, Counter
from itertools import combinations
from math import comb

def projections(b):
    B,R,spare,X=profiles(b)
    return B,spare,X


def geom():
    adj,loops=grid_checks(True)
    signatures=[1<<d if V[x][d]==3 else 0 for x,y,d in E]
    data=defaultdict(dict)
    def insert(A,B,n,wt,d):
        h=0
        for e in A:h^=signatures[e]
        if h not in (0,1,3,7):return
        assert (A,B) not in data[h]
        P=(n==4 and h==0)
        data[h][A,B]=(n,d,wt,P)
    for n in [4,6,8]:
        for A in loops[n]:insert(A,frozenset(),n,4,0)
    for l,r in combinations(loops[4],2):
        a={v for e in l for v in E[e][:2]}
        g={v for e in r for v in E[e][:2]}
        shared=len(a&g)
        assert shared<=2
        if l&r:assert shared==2 and len(l&r)==1
        else:assert shared<=1
        insert(l^r,l&r,8,(16,24,20)[shared],shared)
    return data


def systems(h):
    for v,p in group(h):
        for x in V:
            t=[V.index(tuple((a+b)%4 for a,b in zip(u,x))) for u in V]
            yield [3*t[e//3]+e%3 for e in p]


def classes(h,data):
    maps=list(systems(h))
    seen=set()
    for A,B in sorted(data,key=lambda item: (tuple(sorted(item[0])),tuple(sorted(item[1])))):
        if (A,B) in seen:continue
        values=data[A,B]
        T={}
        for p in maps:
            key=frozenset(p[e] for e in A),frozenset(p[e] for e in B)
            assert data[key]==values
            T.setdefault(key,p)
        assert not seen & T.keys()
        seen.update(T)
        yield (A,B),values,list(T.values())
    assert seen==set(data)


def sets(A,P,params,adj):
    plain,spare,X=params
    out=[]
    def build(selected,remain,potential):
        n=len(selected)
        w=X[n] if P else spare[n] if potential else plain[n]
        if not P and n==1:assert potential
        out.append((w,selected))
        for j,k in enumerate(remain):
            new=potential-{k}-adj[k]
            build(selected+(k,),[x for x in remain[j+1:] if x in new],new)
    if P:
        for j,w in enumerate(X):
            out.extend((w,tuple(s)) for s in combinations(A,j))
    else:build((),list(A),set(A))
    return sorted(out)


def mask(S):
    return sum(1<<e for e in S)


def lists(A,B,P,params,adj,p):
    offers=sets(A,P,params,adj)
    S=mask(A|B)
    ac=[]
    for w,U in offers:
        ac.append((w,mask(U),S|mask(set().union(*(adj[e] for e in U)))))
    out=[]
    for es in p:
        R=mask(es[e] for e in A|B)
        cov=[(w,mask(es[e] for e in U)) for w,U in offers]
        out.append((R,cov))
    return ac,out


def expense(A,B):
    total=0
    for R,cov in B:
        best=UNIT*UNIT
        floor=cov[0][0]
        for w,U,ban in A:
            if w*floor>=best:break
            if R&U:continue
            for v,V0 in cov:
                if v*w>=best:break
                if not (ban&V0):
                    best=v*w
                    break
        total+=best
    return total


def check_short(b,verbose=False):
    t,gamma,extra=end(b)
    params=projections(b)
    adj=grid_checks()
    data=geom()
    amounts=defaultdict(F)
    for h,graphs in data.items():
        piles=[]
        for (A,B),(n,d,w,P),maps in classes(h,graphs):
            a,goods=lists(A,B,P,params,adj,maps)
            piles.append((a,goods,n,d,w,2*len(B)))
        if verbose:print('short',h,'supports',len(graphs),'orbits',len(piles),flush=True)
        W=Counter()
        for n in (4,6,8):
            # Include the double four-cycle only in this check, never in the short costs.
            total=sum(w*len(v) for a,v,j,d,w,l in piles if n==j)
            repeated=10*240 if n==8 and h==0 else 0
            assert total+repeated==exact(h)[0][n//2][0]
        for j,(a,v,n,d,w,s) in enumerate(piles):
            for k,(c,g,m,e,r,z) in enumerate(piles[:j+1]):
                if len(v)<=len(g):
                    cost=expense(c,v)*len(g)
                else:cost=expense(a,g)*len(v)
                W[min(n,m),max(n,m),d+e,s+z]+=cost*w*r*(1 if k==j else 2)
        for (n,m,d,l),v in W.items():
            amounts[n,m]+=F(v*comb(3,h.bit_count()),UNIT**2)*t**(n+m)*gamma**d*extra**l
    if verbose:print('cost',float(sum(amounts.values())),{k:float(v) for k,v in sorted(amounts.items())})
    return sum(amounts.values())


if __name__=='__main__':
    check_short(F('.826'),True)

