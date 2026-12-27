"""Independent deterministic finite checks for PX. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Prefix229\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Prefix229\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 38
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

from collections import defaultdict
from functools import lru_cache
from itertools import permutations, combinations
from math import exp, log, prod, factorial, comb
import random

@lru_cache(None)
def split(ids):
    if not ids:
        return ((),)
    v = ids[0]
    ans = []
    for rest in split(ids[1:]):
        ans.append(((v,),)+rest)
        for j, block in enumerate(rest):
            ans.append(((v,)+block,)+rest[:j]+rest[j+1:])
    return tuple(ans)


def parts(m):
    return split(tuple(range(m)))


def refines(A,B):
    return all(any(set(s)<=set(t) for t in B) for s in A)


def same(A,x,y):
    return any(x in s and y in s for s in A)


def graphjoin(A,B):
    m = sum(map(len,A))
    pairs = [(s[0],v) for s in A+B for v in s[1:]]
    ids=list(range(m))
    for x,y in pairs:
        before,after=ids[y],ids[x]
        ids=[after if z==before else z for z in ids]
    return tuple(tuple(x for x in range(m) if ids[x]==k) for k in dict.fromkeys(ids))


def arank(rows):
    # exact rational rank of a small graph incidence matrix
    basis = {}
    for row in rows:
        t=list(map(F,row))
        for idx in sorted(basis):
            if t[idx]:
                t=[u-t[idx]*v for u,v in zip(t,basis[idx])]
        j=next((i for i,v in enumerate(t) if v),None)
        if j is not None:
            basis[j]=[v/t[j] for v in t]
    return len(basis)


def cycle_test():
    out=0
    for m in range(2,6):
        for R,T in product(parts(m),repeat=2):
            k=m-len(R)-len(T)+len(graphjoin(R,T))
            rows=[[int(i in q) for q in R]+[-int(i in q) for q in T] for i in range(m)]
            assert 0<=k==m-arank(rows)<=m-max(len(R),len(T))
            out+=1
    R,T=((0,1),(2,3)), ((0,2),(1,3))
    assert 4-len(R)-len(T)+len(graphjoin(R,T))==1
    assert all(not same(R,*s) for s in T)
    return out


def maxflow(cap0, edges, quota, active):
    # augmenting paths, independent of the min-cut enumeration
    start,end=-2,-1
    c=defaultdict(int)
    neighbors=defaultdict(set)
    def arc(u,v,value):
        neighbors[u].add(v)
        neighbors[v].add(u)
        c[u,v]+=value
    total=sum(cap0.values())
    for I in edges:
        arc(start,I,cap0[I])
        for j in active:
            if I[0]<=j<I[1]:
                arc(I,j,total+1)
    for j in active:
        arc(j,end,quota)
    flow=0
    while True:
        pred={start:None}
        todo=[start]
        for x in todo:
            for y in neighbors[x]:
                if y not in pred and c[x,y]>0:
                    pred[y]=x
                    todo.append(y)
        if end not in pred:
            return flow
        x=end
        step=total+1
        while x!=start:
            step=min(step,c[pred[x],x])
            x=pred[x]
        flow+=step
        x=end
        while x!=start:
            c[pred[x],x]-=step
            c[x,pred[x]]+=step
            x=pred[x]


def subsets(ids):
    for i in range(len(ids)+1):
        yield from combinations(ids,i)


def flow_test():
    count=0
    rnd=random.Random(387)
    for m in range(2,8):
        ids=tuple(range(m-1))
        e=list(combinations(range(m),2))
        for _ in range(23):
            c={k:rnd.randrange(11) for k in e}
            quota=rnd.randint(0,60)
            for A in subsets(ids):
                v=min(quota*len(B)+sum(cost for (x,y),cost in c.items()
                                if any(x<=j<y and j not in B for j in A)) for B in subsets(A))
                assert v==maxflow(c,e,quota,A)
                if A==ids:
                    assert min(c[0,m-1],(m-1)*quota)<=v<=(m-1)*quota
                if m<=5:
                    fixed=set(ids)-set(A)
                    free=min((m-len(R))*quota+sum(cost for (x,y),cost in c.items()
                             if not any(all(k in block for k in range(x,y+1)) for block in R))
                             for R in parts(m) if all(same(R,k,k+1) for k in fixed))
                    assert v==free-len(fixed)*quota
                count+=1
    return count


def restrict(x,U):
    return tuple(x[i] for i in U)


def margins(m, weights):
    v={U:defaultdict(int) for U in subsets(tuple(range(m)))}
    for x,t in weights.items():
        for U in v:
            v[U][restrict(x,U)]+=t
    return v


def value(x,U,vals):
    return vals[U][restrict(x,U)]


def jratio(x,R,v,z):
    D=tuple(sorted(k for S in R for k in S))
    return F(value(x,D,v)*z**(len(R)-1),prod(value(x,B,v) for B in R))


def poscore(x,R,v,z,n,m):
    return jratio(x,R,v,z)*n**(m-len(R))


def unroll(m,weights,n):
    z=sum(weights.values())
    v=margins(m,weights)
    ids=tuple(range(m))
    perrow={}
    for x in weights:
        G={R:jratio(x,R,v,z) for R in parts(m)}
        phi={R:G[R]*n**(m-len(R)) for R in G}
        perrow[x]=min(phi.values())
        direct={}
        for a,b in combinations(range(m),2):
            elem=lambda i,j:value(x,tuple(range(i,j+1)),v)
            direct[a,b]=F(elem(a,b)*elem(a+1,b-1),elem(a,b-1)*elem(a+1,b))
        for a in range(m):
            for b in range(a,m):
                assert prod(t for (i,j),t in direct.items() if a<=i<j<=b)==jratio(
                    x,tuple((i,) for i in range(a,b+1)),v,z)
        for j in range(m-1):
            def cut(i,k):
                return jratio(x,(tuple(range(i,j+1)),tuple(range(j+1,k+1))),v,z)
            assert cut(0,m-1)*cut(1,m-2)==direct[0,m-1]*cut(0,m-2)*cut(1,m-1)
        for T in parts(m):
            # PX11 minimisation on the actual quotient
            assert min(phi[R] for R in G if refines(T,R))==min(
                jratio(x,tuple(tuple(sorted(j for b in U for j in T[b])) for U in Q),v,z)
                  *n**(m-len(Q)) for Q in parts(len(T)))
    # Exact expected normalization of PX13, including the empty competitors.
    for T in parts(m):
        opts=[R for R in parts(m) if refines(T,R)]
        tot=F()
        for x,p in weights.items():
            den=sum(n**(len(R)-1)/jratio(x,R,v,z) for R in opts)
            true=sum((math.perm(n-1,len(R)-1) if n>=len(R) else 0)/jratio(x,R,v,z)
                     for R in opts)
            tot+=F(p,z)*true/den
        assert 0<tot<=1
    return perrow


def matching(m,n,salt):
    """Enumerate ordered iid roots and all their relative permutations."""
    ids=tuple(range(m))
    w={x:1+((salt+1)*sum((i+3)*y for i,y in enumerate(x))+
        (11+salt)*(sum(x)%2)+5*x[0]*x[-1])%23
        for x in product((0,1),repeat=m)}
    vals=margins(m,w)
    z=sum(w.values())
    phi=unroll(m,w,n)
    J={x:{P:jratio(x,P,vals,z) for P in parts(m)} for x in w}
    perms=list(permutations(range(n)))
    allSigma=[(perms[0],)+p for p in product(perms,repeat=m-1)]
    questions={T:[j for j,S in enumerate(allSigma)
                    if all(S[x]==S[B[0]] for B in T for x in B)] for T in parts(m)}
    assert all(len(s)==factorial(n)**(len(T)-1) for T,s in questions.items())
    patterns=defaultdict(int)
    moments={T:F() for T in questions}
    obs_info={T:0.0 for T in questions}
    average_phi=0.
    mean_psi=0.
    lower={T:[F() for _ in range(n)] for T in questions if len(T)>1}
    target_scale=F(3,4)
    batches=0
    maps=[]
    for sigma in allSigma:
        roots=[]
        for i in range(n):
            assigned=tuple(s.index(i) for s in sigma)
            pat=tuple(tuple(t for t in ids if assigned[t]==v) for v in dict.fromkeys(assigned))
            roots.append(pat)
        maps.append(roots)
    for X in product(w,repeat=n):
        batches+=1
        key=prod(w[x] for x in X)
        rows=[tuple(tuple(X[s[i]][j] for j,s in enumerate(sig)) for i in range(n)) for sig in allSigma]
        weights=[prod(w[x] for x in Y) for Y in rows]
        total=sum(weights)
        assert rows[0]==X and weights[0]==key
        # entropy density of the true relative permutation, quotient posterior
        for T,ind in questions.items():
            restricted=sum(weights[k] for k in ind)
            gain=log(restricted*factorial(n)**(m-len(T))/total)
            obs_info[T]+=key*gain
            full=log(key*len(weights)/total)
            coarse=log(key*factorial(n)**(len(T)-1)/restricted)
            assert abs(full-coarse-gain)<3.e-12
            # the induced correspondence orbits give the same quotient
            if T!=parts(m)[-1]:
                classes=defaultdict(int)
                for j,s in enumerate(allSigma):
                    signature=tuple(tuple(s[k][s[B[0]].index(r)] for r in range(n))
                        for B in T for k in B)
                    classes[signature]+=weights[j]
                assert len(classes)==factorial(n)**(m-len(T))
                stab=next(iter(classes.values()))
                assert stab==restricted
            if len(T)>1:
                for l,s in enumerate(allSigma):
                    hits=sum(all(s[t][i]==i for t in ids)
                          and J[x][T]<=(target_scale*n)**(len(T)-1) for i,x in enumerate(X))
                    for a in range(1,hits+1):
                        lower[T][a-1]+=F(key*weights[l]*comb(hits,a),total)
            moments[T]+=F(key*restricted,total)
        average_phi+=key*sum(log(phi[x]) for x in X)/n
        # Re-root and check raw conditional posterior consistency in each sample.
        for l,pat in enumerate(maps):
            for i,R in enumerate(pat):
                prob=F(key*weights[l],total*n)
                patterns[R]+=prob
                mean_psi+=float(prob)*log(J[X[i]][R]*n**(m-len(R)))
    for T in lower:
        for a,r in enumerate(lower[T],1):
            assert r/z**n<=comb(n,a)*(target_scale*n)**(a*(len(T)-1))/factorial(a)**(len(T)-1)
    assert sum(patterns.values())==z**n
    for T in questions:
        assert 0<=moments[T]<=z**n
        assert -1.e-10<=obs_info[T]/z**n<=(m-len(T))*log(factorial(n))+1.e-10
        if len(T)==1:
            total_cost=obs_info[T]/n
            assert average_phi-z**n*(m-1+log(len(questions)))<=total_cost
            assert total_cost<=average_phi+z**n*(log(len(questions))+(m-1)*(1+(m-1)*log(2)))
    assert -1.e-7<=(mean_psi-average_phi)/z**n<3.0
    return batches,batches*len(allSigma),len(lower)*n,(mean_psi-average_phi)/z**n


def independent_z():
    # Alternative integer tensor contraction: consume an entire block per step.
    gen=random.Random(229387)
    count=0
    for m,n in [(3,3),(4,3),(3,4),(4,4)]:
        for trial in range(3):
            weights={x:gen.randint(1,1000) for x in product(range(n),repeat=m)}
            # column-specific nuisance weights are pulled into a common scalar
            c=[[gen.randint(1,5) for _ in range(n)] for _ in range(m)]
            common=prod(prod(row) for row in c)
            totals=defaultdict(int)
            per=tuple(permutations(range(n)))
            for sigma in product(per,repeat=m-1):
                perm=(per[0],)+sigma
                key=tuple(tuple(i for i,x in enumerate(perm) if x==p)
                          for p in dict.fromkeys(perm))
                u=prod(weights[tuple(s[i] for s in perm)] for i in range(n))
                anti=prod(prod(v[r] for v,r in zip(c,z))*weights[z] for z in zip(*perm))
                assert anti==common*u
                totals[key]+=u
            for T in parts(m):
                blocks=len(T)
                @lru_cache(None)
                def fold(step,pool):
                    if step==n:
                        return 1
                    answer=0
                    for bunch in product(*pool):
                        statuses=(step,)+bunch
                        z=[0]*m
                        for block,k in zip(T,statuses):
                            for a in block:
                                z[a]=k
                        left=tuple(tuple(a for a in s if a!=k) for k,s in zip(bunch,pool))
                        answer+=weights[tuple(z)]*fold(step+1,left)
                    return answer
                field=fold(0,(tuple(range(n)),)*(blocks-1))
                target=sum(v for R,v in totals.items() if refines(T,R))
                assert target==field
                count+=1
    return count


def finite_relay():
    # Distinct positive laws, literally equal on every proper marginal.
    count=0
    for m in range(3,6):
        bits=list(product((0,1),repeat=m))
        for eps in (F(1,8),F(1,30),F(1,91)):
            p0={x:F(1,2**m) for x in bits}
            p1={x:F(1,2**m)*(eps if sum(x)%2 else 2-eps) for x in bits}
            a,b=margins(m,p0),margins(m,p1)
            full=tuple(range(m))
            assert sum(p1.values())==sum(p0.values())==1
            for sub in a:
                if sub!=full:
                    assert a[sub]==b[sub]
                    count+=1
            for x in bits:
                for v,w in [(a,F(1)),(b,p1[x]/p0[x])]:
                    d1m=value(x,full,v)*value(x,full[1:-1],v)/(
                        value(x,full[1:],v)*value(x,full[:-1],v))
                    assert d1m==w
    return count


def chaincheck():
    cases=0
    for m in (3,4,5):
        for d in (3,5,11,19,27):
            for den in (9,30):
                a=F(1,den)
                # density of the additional letters against their product marginal
                good=(1-a)*d+a
                bad=a
                assert good*F(1,d)+bad*F(d-1,d)==1
                assert (good+(d-1)*bad)/d==1
                assert good>1 and (1-a)+a/d==good/d
                # finite cutoff check for every nontrivial partition
                assert max(len(R)-1 for R in parts(m))==m-1
                assert min(log(good)/(len(R)-1) for R in parts(m) if len(R)>1)==log(good)/(m-1)
                cases+=1
    return cases


def check_sources():
    import hashlib
    table=Path(__file__).with_name('WATCH.md').read_text()
    vals=re.findall(r'^\|\[(Lean|\d+)\]\(https://github.com/openai/math/blob/([a-f0-9]{40})/(.*?)\)\|([a-f0-9]{40})\|([a-f0-9]{64})\|$',table,re.M)
    assert len(vals)==9
    for k,(name,rev,path,git,digest) in enumerate(vals):
        assert name==('Lean' if k==0 else str(k))
        assert rev=='0364b3e06d1c3b91010358658966a9ae79491f15'
        if '--sources' in sys.argv:
            data=(Path(sys.argv[sys.argv.index('--sources')+1])/f'source{k}.txt').read_bytes()
            assert hashlib.sha256(data).hexdigest()==digest
            assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==git
    return len(vals)


if __name__=='__main__':
    print('PX29 interval networks',flow_test(),'PX20 query pairs',cycle_test(),flush=True)
    print('PX37 independent contraction',independent_z(),'PX35–36 marginals',finite_relay(),flush=True)
    print('PX35–36 controls',chaincheck(),'source entries',check_sources(),flush=True)
    vals=[matching(m,n,k) for k in (1,4) for m,n in [(3,2),(3,3),(4,2)]]
    print('PX4–18 batches, matchings, low-tail moments',tuple(sum(c[j] for c in vals) for j in range(3)))
    print('PX12 expected regret per root',[round(v[3],7) for v in vals])
    if '--lean' in sys.argv:
        lean()
