"""Finite Wilson checks of (39)-(64), integers and outward rational bounds."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'physical-balance92'))
from return_circle import orbits
from rotor import interval, wilson, SCALE, logq

UNIT = 10**24


def rounded(x):
    return interval(x,x)


def power(T,k):
    M=np.linalg.matrix_power(T,k)
    return M//gcd(*M.flat)


def zratio(a,b):
    # Entrywise arrays have ordinary int entries, never int64.
    return sum((a*b.T).flat)


def one_orbit(D,W,Z,x,y,mid):
    # Use detailed balance to cancel diagonal similarity everywhere.
    # CC is the mass of the (u,z) partner for a given raw ratio numerator & denominator.
    cc=defaultdict(int)
    l=D[x]
    r=[d[y] for d in D]
    diag=l[y]
    for u,row in enumerate(D):
        ry=r[u]
        for a,b,c in zip(row,l,W[u],strict=True):
            cc[(b*ry,a*diag)]+=c
    assert sum(cc.values())==Z
    upper=[0]*5
    lower=[0]*5
    for (n,d),w in cc.items():
        assert min(n,d)>0
        # half bridge heat, Metropolis, both bridges label, Metropolis, geometric readout
        probs=[(n,n+d), (min(d,n),d)]
        if mid:
            probs.extend(((n*n,n*n+d*d),(min(n,d)**2,d*d),(2*n*d,n*n+d*d)))
        for i,(a,b) in enumerate(probs):
            lo=w*UNIT*a//b
            lower[i]+=lo
            upper[i]+=lo+1
    return list(zip(lower,upper)),len(cc)


def cases(b,d):
    T,_=wilson(b)
    pairs,idx,_=orbits(T)
    D=power(T,d)
    H=power(T,2*b-d)
    M=D@H
    Z=M.trace()
    W=D*H.T
    assert min(W.flat)>0 and sum(W.flat)==Z
    assert np.array_equal(W,W.T)
    assert type(Z) is int
    p=F(zratio(M,M),Z**2)
    p3=F(zratio(M@M,M),Z**3)
    assert p3*p3<=p**3
    def kbound(V):
        # Collatz bounds for Tr(V) divided by its leading eigenvalue.
        state=np.full(len(V),10**50,dtype=object)
        for _ in range(120):
            y=V@state
            state=(y*10**50)//max(y)
        lo,hi=None,None
        for i,j in zip(state,V@state,strict=True):
            u=F(V.trace()*i,j)
            if lo is None or lo>u: lo=u
            if hi is None or hi<u: hi=u
        assert 0<lo<=hi
        return max(F(1),lo),hi
    a0,a1=kbound(D)
    b0,b1=kbound(H)
    c0,c1=kbound(M)
    assert p*c0<=1 and p*c1*c1>=1
    assert p3*c0<=p
    lower=c0**4/(2*a1**4*b1)
    w_upper=a1/c0**3
    ds,ws=D.tolist(),W.tolist()
    all_values=[one_orbit(ds,ws,Z,x,y,b==d) for x,y in pairs]
    counts=Counter(idx.values())
    stats={}
    fields=('one_heat','one_met','both_heat','both_met','both_aff')
    for j,key in enumerate(fields if b==d else fields[:2]):
        totals=[]
        for side in (0,1):
            raw=[(counts[k]*ws[x][y],all_values[k][0][j][side]) for k,(x,y) in enumerate(pairs)]
            assert sum(a for a,_ in raw)==Z
            t=F(sum(a*u for a,u in raw),UNIT*Z**2)
            w=F(sum(a*u*u for a,u in raw),UNIT**2*Z**3)
            assert w>=t*t
            totals.append((t,w))
        (tl,wl),(th,wh)=totals
        assert tl<=th<=tl+F(1,10**17) and wl<=wh<=wl+F(1,10**17)
        if key=='one_heat':
            assert tl>=lower and th<=p/2+F(1,10**18)
            if b==d: assert 2*tl<=p<=2*th
            heat=(tl,th)
        if key=='one_met':
            assert th<=p and tl>=heat[0]
            met=(tl,th)
        if key=='both_aff':
            assert tl<=p<=th and wh<=4*p3
        if key=='both_met':
            assert 2*met[0]<=p+th and 2*met[1]>=p+tl
        if key=='both_heat':
            # (46), using a weaker outward upper for Delta
            delta=logq(a1/(p*c0**2))[1]
            assert tl>=p/(64*(1+delta)) and th<=p/2
        if key!='both_aff': assert wh<=w_upper
        if b==d and key!='both_aff': assert wh<=p3
        stats[key]={'single':interval(tl,th),'shared':interval(wl,wh)}
    return dict(time=2*b,d=d,p=rounded(p),p3=rounded(p3),K=interval(c0,c1),
                lower=rounded(lower),w_upper=rounded(w_upper),
                ratio_types=sum(y for _,y in all_values),rates=stats)


def perms():
    cnt=0
    for co in ((1,), (2,1), (3,2,1), (13,2,1,1)):
        co=[F(i,sum(co)) for i in co]
        p=sum(x*x for x in co)
        tr=[sum(x**k for x in co) for k in range(10)]
        for n in range(2,9):
            by_type=Counter()
            for row in permutations(range(n)):
                cycles=[]
                unseen=set(row)
                while unseen:
                    k=0
                    i=min(unseen)
                    while i in unseen:
                        unseen.remove(i)
                        i=row[i]
                        k+=1
                    cycles.append(k)
                by_type[tuple(sorted(cycles))]+=1
                cnt+=1
            exact=F(0)
            for lengths,mult in by_type.items():
                val=F(1)
                for k in lengths:
                    val*=tr[k]
                    if k>1: assert tr[k]**2<=p**k
                exact+=val*mult
            bound=F(1)
            for k in range(n):
                bound*=1+k*co[0]
            assert exact<=bound
            if min(co)==max(co): assert exact==bound
    return cnt


def triple():
    records=0
    # Raw finite noncommuting permutations with a shared latent edge.
    for a,b,c in product(range(1,6),repeat=3):
        if b*b>=a*c: continue
        S=np.array([[a,b],[b,c]],dtype=object)
        Z=zratio(S,S)
        G=list(product(range(2),repeat=2))
        p=F(zratio(S@S,S@S),Z**2)
        p3=F(zratio(np.linalg.matrix_power(S,3),np.linalg.matrix_power(S,3)),Z**3)
        acc=F(0)
        joint=F(0)
        for (x,y),(u,z),(v,w) in product(G,repeat=3):
            weight=F((S[x,y]*S[u,z]*S[v,w])**2,Z**3)
            r=F(S[x,z]*S[u,y],S[x,y]*S[u,z])
            r2=F(S[x,w]*S[v,y],S[x,y]*S[v,w])
            acc+=weight*r/(1+r)
            joint+=weight*r*r2
            records+=1
        assert acc==p/2 and joint==p3
    return records


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions must be enabled')
    if len(sys.argv)>1:
        b,d=[int(x) for x in sys.argv[1:]]
        print(json.dumps(cases(b,d),sort_keys=True))
    else:
        out={'SCALE':SCALE,'permutations':perms(),'exact_triples':triple()}
        from multiprocessing import Pool
        with Pool(5) as pool:
            out['q8']=pool.starmap(cases,[(b,d) for b in (2,4,8,12) for d in sorted({1,b//2,b})])
        print(json.dumps(out,sort_keys=True))
