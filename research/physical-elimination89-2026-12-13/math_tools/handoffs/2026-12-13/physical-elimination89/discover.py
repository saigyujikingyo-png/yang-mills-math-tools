"""Search for exact supporting planes of the positive Fourier cone.

The floating-point solver proposes only which columns enter a representation.
Independently solve the equations over Q. Expand the certificates to the
original index set checked by coefficients.py, so no symmetry search must
be trusted to check an answer.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import lcm


def stabilizer(T,A):
    # Transvections generate a sufficient (possibly smaller) symmetry group.
    gens=set()
    for a in T.E:
        g=tuple(T.add(x,T.mul(T.pair(a,x),a)) for x in T.E)
        assert all(T.pair(g[x],g[y])==T.pair(x,y) for x,y in product(T.E,repeat=2))
        gens.add(g)
    full={T.E}
    todo=[T.E]
    while todo:
        x=todo.pop()
        for g in gens:
            y=tuple(g[j] for j in x)
            if y not in full:
                todo.append(y)
                full.add(y)
    act={T.lags[i] for i in A}
    out=set()
    for g in full:
        def image(x):return frozenset(g[i] for i in x)
        if {image(x) for x in act}==act:
            out.add(tuple(T.cidx[image(h)] for h in T.cyclic))
    return sorted(out)


def orbits(C,gs,row=False):
    idx={tuple(x):i for i,x in enumerate(C)}
    assert len(idx)==len(C)
    def action(g,a,b,c):
        if row:return (g[a],min(g[b],g[c]),max(g[b],g[c]))
        return tuple(sorted((g[a],g[b],g[c])))
    lookup={}
    result=[]
    for i,x in enumerate(C):
        if i in lookup:continue
        orb=sorted({idx[action(g,*x)] for g in gs})
        for j in orb:
            assert j not in lookup
            lookup[j]=len(result)
        result.append(orb)
    return result,lookup


def exact_fit(columns,target):
    """Solve columns*x=target, with independent columns over Q."""
    basis={}
    for k,col in enumerate(columns):
        v={i:Q(x) for i,x in enumerate(col) if x}
        w={k:Q(1)}
        while v:
            a=min(v)
            if a not in basis:
                val=v[a]
                basis[a]=({j:x/val for j,x in v.items()},{j:x/val for j,x in w.items()})
                break
            z,t=basis[a]
            d=v[a]
            for j,x in z.items():
                v[j]=v.get(j,0)-x*d
                if not v[j]:del v[j]
            for j,x in t.items():
                w[j]=w.get(j,0)-x*d
                if not w[j]:del w[j]
        else:raise ValueError("dependent trial basis")
    v={i:Q(x) for i,x in enumerate(target) if x}
    dec=[Q(0)]*len(columns)
    while v:
        a=min(v)
        z,t=basis[a]
        d=v[a]
        for j,x in z.items():
            v[j]=v.get(j,0)-x*d
            if not v[j]:del v[j]
        for j,x in t.items():dec[j]+=x*d
    assert min(dec,default=0)>=0
    return dec


def fit(P,A):
    from scipy.optimize import linprog
    T=P.T
    # Test the sharp price suggested by the all-ones table.
    d=sum(P.D)
    if d<=0: raise ValueError("constant already obstructs")
    lam=Q(sum(P.S),d)
    gs=stabilizer(T,A)
    C,idx=orbits(P.cols,gs)
    R,_=orbits([x[:3] for x in P.rows],gs,True)
    target=[sum(lam*P.D[i]-P.S[i] for i in I) for I in C]
    M=[]; O=[]
    for J in R:
        row=P.rows[J[0]][3]
        if sum(row.values()):continue
        x=[0]*len(C)
        for j,v in row.items():x[idx[j]]+=v
        M.append(x)
        O.append(J)
    best=None
    for opt in [1,2,3]:
        sol=linprog([1 if opt==1 else ((41*opt*i+11*i*i)%113+2)
                     for i in range(len(M))],A_eq=list(zip(*M)),
                    b_eq=[float(x) for x in target],method='highs-ds',
                    options={'primal_feasibility_tolerance':1e-9,
                             'dual_feasibility_tolerance':1e-9})
        if not sol.success:continue
        try:
            keep=[j for j,x in enumerate(sol.x) if x>1e-8]
            h=exact_fit([M[i] for i in keep],target)
            weights=sorted([j,str(a/len(O[i]))] for i,a in zip(keep,h) if a for j in O[i])
            cert=dict(opt=str(lam),forward=[[i,str(Q(1,d))] for i in range(len(P.cols))],
                      backward=weights)
            P.verify(cert)
            if not best or len(str(cert))<len(str(best)):best=cert
        except (KeyError,AssertionError,ValueError):pass
    if best is None:raise ValueError("No exact certificate for constant, run unrestricted search")
    return best
