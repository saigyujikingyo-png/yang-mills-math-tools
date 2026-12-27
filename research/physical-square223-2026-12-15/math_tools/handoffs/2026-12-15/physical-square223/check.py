"""Independent deterministic finite checks for SQ. No Wilson sampling."""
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
    results = re.findall(r"'Square223\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Square223\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 36
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)



from functools import reduce
from itertools import permutations

from collections import Counter, defaultdict


def open_square():
    """Finite integral with four corners, two interior edges, a real return.
    Leave the return untouched in the numerator of the crossed law."""
    ix = range(2)
    ncase = nsub = strict = 0
    states = list(product(ix, repeat=4))
    twostates = list(product(states, repeat=2))
    for seed in range(29):
        w = np.zeros((3, 2, 2, 2, 2), dtype=float)
        for c in range(3):
            for a, i, j, b in states:
                # symmetric, positive semidefinite open amplitude at each c
                w[c, a, i, j, b] = sum(
                    (1+((seed+1)*(6*a+2*i+1)+3*q+a*q+c*(i+2))%17) *
                    (1+((seed+1)*(6*b+2*j+1)+3*q+b*q+c*(j+2))%17)
                    for q in range(3))
        m = w.sum(axis=(2, 3))
        S = sum(np.kron(t, t) for t in m)
        e, a0 = np.linalg.eigh(S)
        assert e[0] >= -1e-7
        phi = abs(a0[:, -1])
        close(S @ phi, e[-1]*phi)
        for perron in [True, False]:
            T = np.outer(phi, phi) if perron else S
            d = np.sqrt(T.diagonal())
            R = np.outer(d, d)
            ret = [np.einsum('ij,aibj->ab', t, T.reshape((2,)*4)) for t in m]
            up = [np.einsum('ij,aibj->ab', t, R.reshape((2,)*4)) for t in m]
            z = np.array([(t*r).sum() for t,r in zip(m,ret)])
            zz = np.array([(t*r).sum() for t,r in zip(m,up)])
            H = zz/z
            pc = z/z.sum()
            ps = zz/z.sum()
            close(z.sum(), np.sum(S*T))
            cap = 1 if perron else S.trace()**2 / np.sum(S*S)
            assert ps.sum()**2 <= cap+1e-8
            # SQ4, optimize the diagonal change of density before marginalization
            assert np.sum((R*R/T)*S)/z.sum() <= cap+1e-8
            for c, t in enumerate(m):
                K = w[c]
                def val(s):
                    return K[s]
                def boundary(s):
                    return ret[c][s[0],s[-1]] / z[c]
                def upper(s):
                    return up[c][s[0],s[-1]] / zz[c]
                def switch(s, t0):
                    return s[:-1]+t0[-1:], t0[:-1]+s[-1:]
                p = {s:val(s)*boundary(s) for s in states}
                h = {s:val(s)*upper(s) for s in states}
                close(sum(p.values()), 1)
                close(sum(h.values()), 1)
                assert all(p[s] <= H[c]*h[s]+1e-10 for s in states)
                direct, cross, reference = [], [], []
                for s, y in twostates:
                    x, z0 = switch(s, y)
                    direct.append(p[s]*p[y])
                    cross.append(val(x)*val(z0)*boundary(s)*boundary(y))
                    reference.append(h[x]*h[z0])
                direct, cross, reference = map(np.array,(direct,cross,reference))
                # all indicators by one density test, with the physical right end
                assert np.sum(cross**2/reference) <= H[c]**2+1e-10
                buckets = {}
                for mask in range(4):
                    def code(s, y):
                        return (s[0],s[-1],y[0],y[-1])+tuple(
                            tuple(sorted((s[j],y[j]))) for j in (1,2) if mask>>(j-1)&1)
                    tab = defaultdict(lambda: np.zeros(2))
                    for st, p0, q0 in zip(twostates,direct,cross):
                        tab[code(*st)] += (p0,q0)
                    tab = np.asarray(list(tab.values()))
                    buckets[mask] = np.minimum(tab[:,0],tab[:,1]).sum()
                    # optimal signed weight with sum one in SQ16
                    assert np.sum(1/(1/tab[:,0]+1/tab[:,1])) <= buckets[mask]+1e-12
                assert buckets[3] <= min(buckets[1],buckets[2])+1e-10
                assert max(buckets[1],buckets[2]) <= buckets[0]+1e-10
                strict += buckets[3] < buckets[0]-1e-7
                assert np.minimum(direct,cross).sum() <= buckets[3]+1e-10
                # Construct a partial correspondence by swapping the last internal link
                pos = {pair:k for k,pair in enumerate(twostates)}
                partial = 0
                for k,(s,y) in enumerate(twostates):
                    if s[1] == y[1]:
                        x, z0 = s[:2]+y[2:3]+s[3:], y[:2]+s[2:3]+y[3:]
                        partial += min(direct[k],cross[pos[x,z0]])
                assert partial <= buckets[3]+1e-9
                mass = t*ret[c]/z[c]
                density = mass / np.outer(mass.sum(1),mass.sum(0))
                for threshold in density.flat:
                    low = mass[density<=threshold].sum()
                    assert low**4/threshold**2 <= 2*buckets[0]+1e-8
                    nsub += 1
                ncase += 1
    assert strict > 50
    return ncase, int(strict), nsub

def face_gauge():
    """Q8 as a finite subgroup of unit quaternions. Gauge changes in
    exactly one replica. Compute crossed ordered words with both orientations."""
    U = np.vstack((np.eye(4,dtype=int),-np.eye(4,dtype=int)))
    G = tuple(range(8))
    ind = {tuple(x):i for i,x in enumerate(U)}
    def times(x,y):
        s,a,b,c = x
        t,d,e,f = y
        return s*t-a*d-b*e-c*f,s*d+a*t+b*f-c*e,s*e-a*f+b*t+c*d,s*f+a*e-b*d+c*t
    table = [[ind[times(x,y)] for y in U] for x in U]
    inv = [row.index(0) for row in table]
    def rot(x,y):
        return table[x][y]
    def action(q):
        return 1-int(U[q,0])
    def word(z):
        return rot(rot(z[0],z[1]),rot(inv[z[2]],inv[z[3]]))
    n=0
    for u in product(G,repeat=2):
        for i in range(8):
            edges = [[u[0],i,u[1],i^6],[u[1]^5,i^4,i,u[0]^2]]
            for mask in range(1,8):
                bits = [(mask>>r)&1 for r in range(4)]
                v = next(r for r in range(4) if bits[r-1]!=bits[r])
                hits=[]
                for g in G:
                    # edge 2: 3 -> 2, 3: 0 -> 3
                    at = [g if r==v else 0 for r in range(4)]
                    first = [rot(at[a],rot(x,inv[at[b]])) for x,(a,b)
                             in zip(edges[0],[(0,1),(1,2),(3,2),(0,3)])]
                    assert action(word(first)) == action(word(edges[0]))
                    mixed = [first[r] if bits[r] else edges[1][r] for r in range(4)]
                    hits.append(word(mixed))
                assert sorted(hits)==list(G)
                n += len(hits)
    # Each one of the eight unordered patterns occurs as a strict winner.
    patterns = np.array([[(j>>r)&1 for r in range(4)] for j in range(8)])
    draw = np.random.default_rng(771223).integers(8, size=(4096,2,4))
    winners=set()
    for pair in draw.tolist():
        costs = [sum(action(word([pair[s^int(bits[r])][r] for r in range(4)]))
                     for s in (0,1)) for bits in patterns]
        if costs.count(min(costs))==1:
            winners.add(costs.index(min(costs)))
    assert winners == set(range(8))
    return n,len(winners)


def cylinder(l,w):
    """Exhaustive nearest-cut test on a cylinder. Build the line decoder
    and its winding obstruction twice, once in each cell complex."""
    faces = [(i,j) for i in range(l) for j in range(w)]
    # every horizontal edge, then internal vertical edges only
    primal = [((i,j),(i+1,j)) for i,j in faces]
    primal += [((i,j),(i,(j+1)%w)) for i,j in faces if i>0]
    dual = [((i,j),(i,(j-1)%w)) for i,j in faces]
    dual += [((i-1,j),(i,j)) for i,j in faces if i>0]
    used = [{p} for p in faces]+[{(i,j),(i,(j+1)%w)} for i,j in faces if i>0]
    for f in faces:
        assert sum(f in s for s in used)<=3
    assert len(dual)==len(primal)
    states=1<<len(primal)
    cuts=[[],[]]
    for word in range(1<<((l-1)*w+1)):
        def bit(p):
            i,j=p
            return 0 if i==0 else (word&1 if i==l else word>>((i-1)*w+1+j)&1)
        boundary=[bit(p)^bit(q) for p,q in primal]
        cuts[word&1].append(sum(1<<j for j,v in enumerate(boundary) if v))
        degree=Counter(vertex for e,(p,q) in enumerate(dual) if boundary[e] for vertex in (p,q))
        assert all(d%2==0 for d in degree.values())
        assert sum(boundary[i*w] for i in range(l)) % 2 == (word&1)
    assert len(set(cuts[0]+cuts[1])) == (1<<((l-1)*w+1))
    rings=[]
    for c in cuts[1]:
        # simple cycles checked by degree and graph search
        adj=defaultdict(list)
        for b,(x,y) in enumerate(dual):
            if (c>>b)&1:
                adj[x].append(y)
                adj[y].append(x)
        if max(map(len,adj.values()))>2:
            continue
        got=set()
        stack=[min(adj)]
        while stack:
            x=stack.pop()
            if x not in got:
                got.add(x)
                stack.extend(adj[x])
        if len(got)==len(adj):
            assert len(got)==c.bit_count()>=w
            rings.append(c)
    assert len(rings)>=l
    assert all(any((c&r)==r for r in rings) for c in cuts[1])
    # vectorized enumeration of all check-error words, including ties
    x = np.arange(states,dtype=np.int64)
    wt = np.fromiter((j.bit_count() for j in range(states)),dtype=np.int16,count=states)
    dist = [np.full_like(wt,999) for _ in range(2)]
    witness = np.zeros(states,dtype=bool)
    for v in (0,1):
        for c in cuts[v]:
            np.minimum(dist[v],wt[x^c],out=dist[v])
    for r in rings:
        witness |= (2*wt[x&r]>=r.bit_count())
    wrong=(dist[1]<=dist[0])
    assert not np.any(wrong & ~witness)
    assert np.min(wt[wrong])==(w+1)//2
    # If only some plaquettes are affected, test the 1/6 obstruction.
    selected=0
    for m in range(1<<len(faces)):
        bad={v for i,v in enumerate(faces) if (m>>i)&1}
        touched=sum((1<<i) for i,s in enumerate(used) if s&bad)
        for r in rings:
            if 2*(touched&r).bit_count()>=r.bit_count():
                assert 6*len(bad)>=r.bit_count()
                selected+=1
    return states,len(rings),int(wrong.sum()),selected

def affine_gram():
    # Exact Gram by positive integral over S_3 with a point mass + even mixture
    n=3
    S=list(permutations(range(n)))
    def mult(x,y):
        return tuple(x[i] for i in y)
    def invert(x):
        return tuple(x.index(i) for i in range(n))
    inv={x:invert(x) for x in S}
    trials=0
    for a,b,c in product(range(1,6),repeat=3):
        def amp(x):
            return (a if x==S[0] else b if mult(x,x)==S[0] else c)
        T=np.array([[amp(mult(x,inv[y])) for y in S] for x in S])
        U=T @ T.T
        # Soft local labels on the two bent paths, antipodes reverse.
        for z in [0,1,3]:
            P=(np.eye(6,dtype=int)*z+1)
            V=P@T
            M=P@U@P.T
            assert np.array_equal(V@V.T,M)
            for i,j,h,k in [(0,2,1,5),(1,2,4,3),(0,1,2,4),(3,0,0,4)]:
                A,B,C,D = [V[x].astype(float) for x in (i,j,h,k)]
                def posterior(x,y):
                    return x*y/(x@y)
                def aff(x,y):
                    return np.sqrt(x*y).sum()
                aff0=aff(posterior(A,C),posterior(B,D))
                aff1=aff(posterior(A,D),posterior(B,C))
                ratio=F(int(M[i,k]*M[j,h]),int(M[i,h]*M[j,k]))
                close(aff0**2,float(ratio)*aff1**2)
                assert aff0**2<=float(min(1,ratio))+1.e-10
                trials+=1
    return trials


def elasticity():
    # incidence for perturbations, exact exponential cutoff coefficients
    n=0
    for l,w in product(range(2,12),range(3,14)):
        faces = [(i,j) for i in range(l) for j in range(w)]
        around = defaultdict(set)
        for p in faces:
            i,j=p
            for r in [(i,j),(i+1,j),(i,(j+1)%w),(i+1,(j+1)%w)]:
                around[r].add(p)
        neighbors={p:set() for p in faces}
        for group in around.values():
            for p in group:
                neighbors[p] |= group
        assert all(len(t)<=9 for t in neighbors.values())
        incident = Counter()
        for i,j in faces:
            for e in [('x',i,j),('x',i,(j+1)%w),('y',i,j),('y',i+1,j)]:
                incident[e]+=1
        assert max(incident.values())==2
        n+=len(faces)
    for dk in range(1,4000):
        s = 4*dk
        assert F(s,2)-6*(dk//6) >= F(s,4)
    return n


def coded_wall():
    # Inverse of the exact recurrence on Q8, all arithmetic integral.
    U = np.vstack((np.eye(4,dtype=int),-np.eye(4,dtype=int)))
    G = range(8)
    ix = {tuple(x):i for i,x in enumerate(U)}
    def prod2(x,y):
        a,b,c,d = x
        f,g,h,j = y
        return a*f-b*g-c*h-d*j,a*g+b*f+c*j-d*h,a*h-b*j+c*f+d*g,a*j+b*h-c*g+d*f
    op = [[ix[prod2(U[a],U[b])] for b in G] for a in G]
    def mult(*z):
        return reduce(lambda a,b: op[a][b],z,0)
    iv=[row.index(0) for row in op]
    rng=np.random.default_rng(257223)
    total=0
    for l,w,h in [(2,3,3),(3,3,4),(4,4,5),(7,8,4)]:
        A=w*h
        edges=[(v,v//w*w+(v+1)%w) for v in range(A)]+[(v,(v+w)%A) for v in range(A)]
        tree=[(i-1 if i%w else A+i-w) for i in range(1,A)]
        for run in range(61):
            T=rng.integers(8,size=(l,A)).tolist()
            S=rng.integers(8,size=(l+1,2*A)).tolist()
            # P = T_v S' T_w^{-1} S^{-1}
            p=lambda j,e,v,u:mult(T[j][v],S[j+1][e],iv[T[j][u]],iv[S[j][e]])
            s=list(S[0])
            cells=0
            for j in range(l-1):
                s=[mult(iv[T[j][v]],p(j,e,v,u),s[e],T[j][u]) for e,(v,u) in enumerate(edges)]
                cells+=len(s)
                assert s==S[j+1]
            tr=[T[-1][0]]
            for e in tree:
                v,u=edges[e]
                assert v<u==len(tr)
                tr.append(mult(iv[s[e]],iv[p(l-1,e,v,u)],tr[v],S[-1][e]))
                cells+=1
            assert tr==T[-1]
            assert (l-1)*A+1+cells == 2*A*(l-1)+l*A
            total+=cells
    return total


def main():
    print('SQ1-5 SQ14-16  coupled cases, strict interior loss, low cuts',*open_square())
    print('SQ7  exact finite group changes, attainable preferred patterns',*face_gauge())
    for l,w in [(2,3),(2,4),(3,3),(2,6)]:
        print('SQ8',l,w,'words, odd rings, wrong incl ties, affected tests',*cylinder(l,w))
    print('SQ11-12  Gram and two affinity numerators',affine_gram())
    print('SQ10a  exact wall reconstructions (links)',coded_wall())
    print('SQ13  incidence tests and 3999 global rewrite budgets',elasticity())
    if '--lean' in sys.argv:
        lean()
    print('SQ passed. Finite checks and scalar lemmas only.')


if __name__ == '__main__':
    main()
