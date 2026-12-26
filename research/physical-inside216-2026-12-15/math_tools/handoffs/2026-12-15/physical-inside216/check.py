"""Independent deterministic finite checks for IN. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import runpy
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
    results = re.findall(r"'Inside216\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Inside216\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 29
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

from itertools import permutations, combinations
from math import factorial
from functools import lru_cache


def open_box():
    # Distinct x and time expansions.  Three link types in the reduced
    # plane (y,z use the same track but distinct names).
    faces = cuts = 0
    for a, b, t in product(range(1, 6), range(1, 7), range(1, 7)):
        w = a + b + 2
        g = set()
        h = set()
        q = set()
        def edge(x,y,i):
            return (x,y,i)
        for x in range(w+1):
            for i in (2,3):
                (g if a<x<a+2 else q).add(edge(x,0,i))
            if x < w:
                q.add(edge(x,0,0))
        def wall(lo, hi, d):
            f = set()
            for y in range(d):
                for x in (lo,hi):
                    f.add(edge(x,y,1))
                    for i in (2,3):
                        f.add(edge(x,y+1,i))
            for x in range(lo,hi):
                f.add(edge(x,d,0))
                for i in (2,3):
                    f.add(edge(x,d,i))
            return f
        h = wall(0,w,t)
        for step in range(1,min(a,b,t)):
            z = wall(a-step,w-b+step,step)
            assert not g & z and not h & z and not q & z
            li = set(g)
            ri = set(h)
            for x,y,i in product(range(w+1), range(t+1), range(4)):
                e = edge(x,y,i)
                if e in z or e in q:
                    continue
                if a-step <= x and x+(i==0) <= w-b+step and y+(i==1) <= step:
                    li.add(e)
                else:
                    ri.add(e)
            assert not li & ri
            for i,j in combinations(range(4),2):
                for x, y in product(range(w+1-(i==0)),range(t+1-(i==1 or j==1))):
                    f={edge(x,y,i),edge(x,y,j),edge(x+(i==0),y+(i==1),j),
                       edge(x+(j==0),y+(j==1),i)}
                    assert not (f&li and f&ri)
                    faces += 1
            cuts += 1
    print('IN3 projected Wilson face tests', cuts, faces)


def midface(rng):
    count = 0
    for a in range(50):
        sizes = rng.integers(2,5,6)
        mat = [np.exp(1.4*rng.normal(size=(i,j))) for i,j in zip(sizes,sizes[1:])]
        A = np.linalg.multi_dot(mat[:-1])
        B = mat[-1]
        B = B/np.linalg.norm(A@B)
        joint = A * (A@B@B.T)
        close(joint.sum(),1)
        marg=joint.sum(1)
        q=joint.sum(0)
        J=joint/np.outer(marg,q)
        C=A/np.sqrt(marg)[:,None]
        def pair(k):
            return k[:,None,:,None]*k[None,:,None,:]
        px=pair(joint)
        L=pair(A)
        sw=L.swapaxes(2,3)
        hand=px*np.sqrt(J)[:,None,:,None]
        assert (hand*sw/L).sum()<=1+1.e-11
        assert (hand*(C[None,:,:,None]/C[:,None,:,None])).sum()<=1+1.e-11
        R=np.eye(L.shape[0]**2)
        Rmin=R.copy()
        for m in mat[:-1]:
            t=pair(m)
            R=R@(t*t/(t+t.swapaxes(2,3))).reshape(t.shape[0]**2,-1)
            Rmin=Rmin@np.maximum(0,t-t.swapaxes(2,3)).reshape(t.shape[0]**2,-1)
        R=R.reshape(L.shape)
        Rmin=Rmin.reshape(L.shape)
        close((R-R.swapaxes(2,3))/L.max(),(L-sw)/L.max(),1e-13)
        close((Rmin-Rmin.swapaxes(2,3))/L.max(),(L-sw)/L.max(),1e-13)
        assert np.all(Rmin>=np.maximum(L-sw,0)-2.e-13*L.max())
        assert np.all(Rmin<=R+2.e-13*L.max())
        for j in range(A.shape[1]):
            nu=A[:,j]**2/np.linalg.norm(A[:,j])**2
            d=(sw/L)[:,:,:,j]
            y=np.einsum('ghi,h->gi',d,nu)
            assert (J*joint*y*y).sum()<=1+1.e-10
            count+=1
        for b in np.linspace(-2,3,11):
            ev=J>math.exp(b)
            T=((joint/A)*ev)@A.T
            assert (T*T).sum()<=(joint[ev]/J[ev]).sum()+1.e-12
            for n in range(2,8):
                assert np.trace(np.linalg.matrix_power(T,n))<=np.linalg.norm(T)**n+1.e-10
    print('IN1,2,5,6,13,17,19 mirror-arm tables, reference columns',50,count)


def normalized(v):
    return [max(0, 2*x-sum(v)) for x in v]


def perms():
    count=0
    for n in (2,3,4,5):
        group=list(permutations(range(n)))
        ix={p:i for i,p in enumerate(group)}
        invrow = np.array([[ix[tuple(g[h.index(k)] for k in range(n))]
                            for h in group] for g in group])
        assert all(sorted(v)==list(range(factorial(n))) for v in invrow.tolist())
        def cases():
            if n==2:
                yield from product(range(5),repeat=2)
            elif n==3:
                yield from product(range(2),repeat=6)
                for j in range(6):
                    yield tuple(10 if i==j else 1 for i in range(6))
            else:
                for j in range(15):
                    yield tuple((1234 if i==j else (i+j)%5) for i in range(len(group)))
        tables=list(cases())
        for p in tables:
            pa=np.array(p)
            pm=np.array(normalized(p))
            assert 2*max(pa-pm)<=sum(pa-pm)
            for q in tables:
                t=np.array(q)[invrow]@pa
                y=np.array(normalized(q))[invrow]@pm
                assert np.all(np.maximum(2*t-t.sum(),0)<=y)
                count+=1
    print('IN15 integer convolutions S2 to S5',count)

def stopping():
    # Exhaustive integer actual ordered bridges. The first cut is fixed.
    # Reveal the next cut using the actual order and stop after any reveal.
    rng=np.random.default_rng(418)
    g=list(permutations(range(3)))
    laws=0
    pieces=0
    stops=0
    for count in (2,3):
        states=tuple(product(range(2),repeat=count))
        group=g if count==3 else tuple(permutations(range(2)))
        for rep in range(4):
            a=[rng.integers(1,21,(2,2),dtype=np.int64).astype(object)+np.eye(2,dtype=int)*160
               for _ in range(5)]
            T={(i,j):np.linalg.multi_dot(a[i:j]) if i+1<j else a[i]
               for i in range(5) for j in range(i+1,6)}
            @lru_cache(None)
            def rates(i,j,x,y):
                nonlocal pieces
                K=T[i,j]
                p=[math.prod(K[x[k],y[s[k]]] for k in range(count)) for s in group]
                r=F(sum(p)-p[0],p[0])
                pieces+=1
                return p[0],r,max(F(0),1-r)
            @lru_cache(None)
            def run(line):
                nonlocal stops
                z=[rates(i,j,x,y) for (i,x),(j,y) in zip(line,line[1:])]
                old=math.prod(v[2] for v in z)
                if len(line)==6 or sum(v[1] for v in z)>=F(2,3):
                    stops+=1
                    return old, F(sum(v[1] for v in z)>=F(2,3))
                unshown=[i for i in range(1,5) if i not in dict(line)]
                mid=unshown[sum((i+1)*x[0]+3*x[-1] for i,x in line)%len(unshown)]
                i,x=max(k for k in line if k[0]<mid)
                j,y=min(k for k in line if k[0]>mid)
                total=rates(i,j,x,y)[0]
                check=0
                av=hit=then=0
                for t in states:
                    left=rates(i,mid,x,t)
                    right=rates(mid,j,t,y)
                    wt=left[0]*right[0]
                    check+=wt
                    tmp=run(tuple(sorted(line+((mid,t),))))
                    then+=wt*left[2]*right[2]
                    av+=wt*tmp[0]
                    hit+=wt*tmp[1]
                assert check==total and then>=total*rates(i,j,x,y)[2]
                assert av>=total*old and hit*2<=5*total*(1-old)
                return av/total,hit/total
            # Repeated labels give trivial exit gates. Also test other
            # ordered histories in ordered_many below.
            for x,y in product(states,repeat=2):
                run(((0,x),(5,y)))
                laws+=1
    print('IN8,9,16 exhaustive ordered binary endpoints/cuts/leaves',laws,pieces,stops)


def ordered_many():
    rng=np.random.default_rng(753)
    pieces=pass1=nodes=leaves=0
    for n in (2,3,4):
        g=list(permutations(range(n)))
        for rep in range(5):
            a=[rng.integers(1,10,(n,n)).astype(object)
               +np.eye(n,dtype=int)*int(rng.integers(95,150)) for _ in range(4)]
            T={(i,j):np.linalg.multi_dot(a[i:j]) if i+1<j else a[i]
               for i in range(4) for j in range(i+1,5)}
            @lru_cache(None)
            def rates(i,j,x,y):
                nonlocal pieces
                K=T[i,j]
                tab=[math.prod(K[x[k],y[s[k]]] for k in range(n)) for s in g]
                pieces+=1
                r=F(sum(tab)-tab[0],tab[0])
                return tab[0],r,max(0,1-r)
            def visit(line):
                nonlocal nodes,pass1,leaves
                z=[rates(i,j,x,y) for (i,x),(j,y) in zip(line,line[1:])]
                old=math.prod(v[2] for v in z)
                if len(line)==5 or sum(v[1] for v in z)>=F(9,10):
                    leaves+=1
                    return old
                nodes+=1
                unshown=[i for i in range(1,4) if i not in dict(line)]
                mid=unshown[sum(i*x[-1]+x[0] for i,x in line)%len(unshown)]
                i,x=max(k for k in line if k[0]<mid)
                j,y=min(k for k in line if k[0]>mid)
                total=rates(i,j,x,y)[0]
                check=0
                av=0
                for t in product(range(n),repeat=n):
                    wt=rates(i,mid,x,t)[0]*rates(mid,j,t,y)[0]
                    check+=wt
                    av+=wt*visit(tuple(sorted(line+((mid,t),))))
                assert check==total and av>=total*old
                pass1+=int(av>total*old)
                return av/total
            visit(((0,g[0]),(4,g[0])))
    assert pass1 and nodes>15
    print('IN16 ordered histories, strict gains, leaves',nodes,pass1,leaves)


def overlap():
    # Matrices with sparse deterministic paths. All entries and all
    # multiplications through a single time layer are integers.
    for m in range(2,8):
        n=m*m
        base=2*m
        # An interior at each active time has a distinct auxiliary state
        # for each private label and each possible departure time.
        s=base+n*m
        edges=[]
        for t in range(2*n+1):
            p=list(zip(range(base),range(base)))
            if t==n:
                p=[(a,b) for a in range(base) for b in range(base)
                   if (a<m)!=(b<m) or (a>=m and a==b)]
            for i in range(1,n+1):
                for a in range(m):
                    j=base+(i-1)*m+a
                    if i<=t<=n+i:
                        p.append((a if t==i else j,a if t==n+i else j))
            edges.append(p)
        def integrate(h,k):
            v=np.eye(base,s,dtype=np.int64)
            for step in edges[h:k]:
                w=np.zeros_like(v)
                for j,t in step:
                    w[:,t]+=v[:,j]
                v=w
            return v[:,:base]
        A=integrate(0,2*n+1)
        A[m:]*=m
        A[:,m:]*=m
        assert np.all(np.diag(A)==n)
        assert np.all(A[:m,m:]==m) and np.all(A[m:,:m]==m)
        assert np.all((A**2).sum(1)==n*(n+m))
        for i in range(1,n+1):
            M=integrate(i,n+1+i)
            assert np.all(M[:m,m:]==1) and np.all(M[m:,:m]==1)
            assert np.all(np.diag(M)==1)
    print('IN §3 crossing windows with a tie',sum(i*i for i in range(2,8)))

def weights():
    # Verify the weighted residual independently of the tree logic,
    # including non-conjugacy multiplicities of S_n.
    rng=np.random.default_rng(332)
    num=0
    for n in range(2,6):
        group=list(permutations(range(n)))
        ix={p:i for i,p in enumerate(group)}
        k=len(group)
        cost=np.array([sum(i!=x for i,x in enumerate(g)) for g in group])
        row=np.array([[ix[tuple(g[h.index(i)] for i in range(n))]
                          for h in group] for g in group])
        for z in range(1,5):
            W=z**cost[row]-np.eye(k,dtype=np.int64)
            def residual(p):
                m=np.maximum(p-W@p,0)
                assert np.all((p-m)<=W@(p-m))
                return m
            for r in range(90):
                p,q=rng.integers(1,17,size=(2,k))
                p[r%k]+=int(W[r%k]@p)+r
                q[rng.integers(k)]+=int(W[0]@q)+r
                conv=q[row]@p
                assert np.all(residual(conv)<=residual(q)[row]@residual(p))
                num+=1
    assert F(1,4)>2*F(1,4)**2
    print('IN27 weighted group tables',num)


def det_tests():
    def perm(A):
        return sum(math.prod(A[i,g[i]] for i in range(len(A)))
                   for g in permutations(range(len(A))))
    rng=np.random.default_rng(559)
    ntests=0
    for n in range(2,8):
        for j in range(10):
            D=rng.uniform(size=(n,n))/(5*n)
            np.fill_diagonal(D,0)
            # Stress nonnormal input with a random diagonal similarity.
            s=np.exp(rng.normal(size=n)*3)
            D=D*s[:,None]/s[None,:]
            I=np.eye(n)
            for z in (1,2,3):
                r=perm(I+z*D)-1
                t=np.linalg.det(I-z*D)
                assert t>0 and 1-r<=t+1.e-12 and 1+r<=1/t+1.e-12
                x=np.linalg.solve(I-z*D,np.ones(n))
                y=np.linalg.solve((I-z*D).T,np.ones(n))
                assert np.min(x)>0 and np.min(y)>0
                h=np.sqrt(y/x)
                assert np.linalg.norm(z*D*h[:,None]/h[None,:],ord=2)<1.
                ntests+=1
    print('IN23-26 permanent, determinant and scaled operator norm',ntests)


def cycle_moments():
    # No row scaling.  Compare the exact four-point experiment to
    # the power traces with a threshold on precisely the moved rows.
    rng=np.random.default_rng(384)
    tours=0
    for _ in range(7):
        A=rng.integers(1,20,(2,2))
        B=rng.integers(1,11,(2,2))
        L=A@B@B.T
        L=L/(A*L).sum()
        joint=L*A
        ev=joint>np.outer(joint.sum(1),joint.sum(0))
        T=(L*ev)@A.T
        for n in (2,3,4,5):
            g=np.array(list(permutations(range(n))))
            changed=g!=np.arange(n)
            orbit_expect=np.ones(len(g))
            for ix,h in enumerate(g):
                seen=set()
                for k in range(n):
                    if k in seen or h[k]==k:
                        continue
                    length=0
                    while k not in seen:
                        seen.add(k)
                        k=h[k]
                        length+=1
                    orbit_expect[ix]*=np.trace(np.linalg.matrix_power(T,length))
            sums=np.zeros(len(g))
            for u,v in product(product(range(2),repeat=n),repeat=2):
                u,v=np.array(u),np.array(v)
                m=(A[u,v[g]]*L[u,v])*(~changed|ev[u,v])
                sums+=m.prod(axis=1)
            close(orbit_expect,sums,1.e-12)
            tours+=len(g)
    print('IN19-20 restricted cycles vs direct experiments',tours)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--lean'])
    open_box()
    midface(np.random.default_rng(216))
    perms()
    stopping()
    ordered_many()
    overlap()
    weights()
    det_tests()
    cycle_moments()
    if '--lean' in sys.argv:
        lean()
