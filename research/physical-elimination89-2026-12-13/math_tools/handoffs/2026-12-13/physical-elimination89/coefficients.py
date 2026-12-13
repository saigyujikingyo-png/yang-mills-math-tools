"""Rational four-table bounds. Discovery uses SciPy; checking uses only integers.

This module accepts any permutation-invariant good set expressed by a
predicate on the three elementwise cyclic subgroups. Forward and dual
certificates do not assume an optimizer used the same solver.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import gcd, lcm, prod
from pathlib import Path
import json
import sys

from support import Table


def moebius(n):
    p=2
    out=1
    while p*p<=n:
        if n%p==0:
            n//=p
            out=-out
            if n%p==0:return 0
        p+=1
    return out if n==1 else -out


def phi(n):
    return sum(gcd(i,n)==1 for i in range(n))


def chars(T):
    R=[]
    for h in T.cyclic:
        a=min(T.cgens[h])
        row=[]
        for k in T.cyclic:
            b=min(T.cgens[k])
            m=T.e//gcd(T.e,T.pair(a,b))
            assert len(k)%m==0
            row.append(moebius(m)*phi(len(k))//phi(m))
        R.append(row)
    return R


class Problem:
    def __init__(self,T,A=None,good=None):
        self.T=T
        if A is not None:
            assert good is None
            def active(i,j,k):
                union=T.cyclic[i] | T.cyclic[j] | T.cyclic[k]
                return any(union<=T.lags[u] for u in A)
            good=active
        assert callable(good)
        R=chars(T)
        r=range(len(R))
        weights=[len(T.cgens[x]) for x in T.cyclic]
        self.cols=cols=list(combinations_with_replacement(r,3))
        D=defaultdict(int)
        self.rows=rows=[]
        self.idx=idx={x:i for i,x in enumerate(cols)}
        S=[0]*len(cols)
        for i in r:
            for j,k in combinations_with_replacement(r,2):
                data=defaultdict(int)
                for a,v in enumerate(R[k]):
                    if not v: continue
                    for b,u in enumerate(R[j]):
                        if u*v:
                            data[idx[tuple(sorted((i,a,b)))]]+=u*v
                row={a:v for a,v in data.items() if v}
                rows.append((i,j,k,row))
                if not good(i,j,k):
                    mult=weights[i]*weights[j]*weights[k]*(1+(j!=k))
                    S[idx[tuple(sorted((i,j,k)))]]+=mult
                    for a,v in row.items():
                        D[a]+=mult*v
        # S=sum bad n, D=c^2 sum bad F_1 n, integer rows c^2 F_1 n.
        self.D=[D[i] for i in range(len(cols))]
        self.S=S

    def solve(self,max_den=10000000):
        from scipy.optimize import linprog
        from scipy.sparse import csr_matrix
        val=[];irow=[];icol=[]
        for i,(_,_,_,row) in enumerate(self.rows):
            for j,v in row.items():
                irow.append(i);icol.append(j);val.append(-v)
        a=csr_matrix((val,(irow,icol)),shape=(len(self.rows),len(self.cols)))
        opt=linprog([-x for x in self.S],A_ub=a,b_ub=[0]*a.shape[0],
                    A_eq=[self.D],b_eq=[1],method='highs-ds',
                    options={'primal_feasibility_tolerance':1e-9,
                             'dual_feasibility_tolerance':1e-9})
        if not opt.success:raise RuntimeError(opt.message)
        def sparse(v):
            return [[i,str(Q(float(x)).limit_denominator(max_den))]
                           for i,x in enumerate(v) if Q(float(x)).limit_denominator(max_den)>0]
        obj=-opt.fun
        cert=dict(opt=str(Q(float(obj)).limit_denominator(max_den)),
                  forward=sparse(opt.x),backward=sparse(-opt.ineqlin.marginals))
        self.verify(cert)
        return cert

    def verify(self,w):
        # All arithmetic after parsing is over integers, not solver tolerances.
        def vector(n,items):
            v=[Q(0)]*n
            for i,s in items:
                assert 0<=i<n and not v[i] and Q(s)>0
                v[i]=Q(s)
            scale=lcm(*(x.denominator for x in v))
            return [int(x*scale) for x in v],scale
        def dot(v,x):return sum(i*j for i,j in zip(v,x))
        lam=Q(w['opt'])
        assert lam>=0
        x,m=vector(len(self.cols),w['forward'])
        assert dot(self.D,x)==m and dot(self.S,x)==lam*m
        h,l=vector(len(self.rows),w['backward'])
        hR=[0]*len(x)
        for (_,_,_,row),scale in zip(self.rows,h):
            val=sum(x[a]*v for a,v in row.items())
            assert val>=0 and scale*val==0
            if scale:
                for a,v in row.items():hR[a]+=scale*v
        for a,(d,s,t) in enumerate(zip(self.D,self.S,hR)):
            v=(lam.numerator*d-lam.denominator*s)*l-lam.denominator*t
            assert v>=0 and v*x[a]==0,(a,v)
        return lam*self.T.c**2


def default_jobs():
    for mods in [(2,),(3,),(4,),(5,),(2,2)]:
        T=Table(mods)
        jobs=[[0],[0,1]]
        if mods==(3,):jobs.append([0,1,2])
        if mods==(4,):jobs.extend([[0,2],[0,1,2]])
        if mods==(2,2):
            jobs.extend([[0,14],[0,2,9]])
        for A in jobs:
            if not T.larger(A):
                yield T,A


def go(search=False):
    f=Path(__file__).with_name("duals.json")
    data={} if search else json.loads(f.read_text())
    tests=0
    for T,A in default_jobs():
        key=str((T.mods,A))
        P=Problem(T,A)
        if search:
            from discover import fit
            try:data[key]=fit(P,A)
            except ValueError:data[key]=P.solve()
        w=data[key]
        K=P.verify(w)
        print("center",T.mods,"active",A,"dimensions",len(P.cols),len(P.rows),
              "dual",len(w["backward"]),"primal",len(w["forward"]),"price",K,flush=True)
        tests+=1
        if search:f.write_text(json.dumps(data,sort_keys=True,separators=(',',':'))+'\n')
    assert tests==len(data)


if __name__=='__main__':
    assert __debug__
    go("--search" in sys.argv[1:])
