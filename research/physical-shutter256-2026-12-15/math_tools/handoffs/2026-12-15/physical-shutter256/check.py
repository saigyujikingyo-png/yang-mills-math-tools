"""Offline checks of the SHU finite estimates. No production sampling."""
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
    results = re.findall(r"'Shutter256\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shutter256\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 24
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)










from itertools import permutations
from functools import lru_cache


def simple():
    # Positive weighted bridges, conditional overlaps, subprobability proposals.
    rng = np.random.default_rng(25601)
    hist = 0
    for n, m, l in product(range(2, 7), range(2, 6), range(2, 7)):
        for _ in range(7):
            A = rng.integers(1, 20, size=(n,m))
            B = rng.integers(1, 12, size=(m,l))
            K = A @ B
            P = A[:,None,:]*B.T[None,:,:]/K[:,:,None]
            U = rng.integers(1, 50, size=(n,l)).astype(float)
            U /= U.sum()
            p = P.reshape(-1,m)
            u = U.ravel()
            old = np.sqrt(p)
            aff = old @ old.T
            m1 = np.sqrt(u @ p)
            m2 = u @ old
            x, y = m1 @ m2, m2 @ m2
            assert abs(y - u @ aff @ u) < 1e-12
            assert x*x <= y+1e-12 and y <= x+1e-12
            ref = np.arange(1,m+1)
            for a in range(n):
                for b in range(l):
                    den = int(K[a,b])
                    w = [F(int(A[a,k]*B[k,b]),den) for k in range(m)]
                    g = [F(int(v),int(ref.sum())) for v in ref]
                    r = [i/j for i,j in zip(w,g)]
                    assert sum(i*j for i,j in zip(r,g)) == 1
                    eta, H = F(2,5), F(4,3)
                    low = sum(i for i,j in zip(w,r) if j <= H)
                    hi = sum(i for i,j in zip(g,r) if j >= eta)
                    assert low <= eta+H*hi
                    assert sum(math.sqrt(float(i*j)) for i,j in zip(w,g)) <= (
                        math.sqrt(float(eta))+math.sqrt(float(hi))+1e-12)
                    hist += 1
    return hist


def group(n):
    P = list(permutations(range(n)))
    ix = {v:k for k,v in enumerate(P)}
    tbl = [[ix[tuple(b[i] for i in a)] for b in P] for a in P]
    return P, tbl


def conv(a,b,tbl):
    c = [0]*len(a)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[tbl[i][j]] += x*y
    return c


def audit_step(x,y,z):
    a,b = max(x),max(y)
    assert sum(z) == sum(x)*sum(y)
    assert max(z) <= min(a*sum(y), b*sum(x))
    assert max(z) <= a*b+(sum(x)-a)*(sum(y)-b)


def convex():
    count = 0
    for n, bound in [(2,11),(3,2)]:
        P,tbl = group(n)
        rows = [v for v in product(range(bound),repeat=len(P)) if sum(v)]
        for x,y in product(rows,repeat=2):
            z = conv(x,y,tbl)
            audit_step(x,y,z)
            count += 1
    return count


def fractions():
    g = np.random.default_rng(25606)
    cases = 0
    forced = 0
    for n in [2,3,4]:
        P,tbl = group(n)
        for d in [1,3,7,20,80]:
            for rep in range(125):
                c = [1]+[0]*(len(P)-1)
                bias = mod = 1
                mode = 0
                es = F(0)
                for j in range(d):
                    v = [int(x) for x in g.integers(1, 10, size=len(P))]
                    ix = int(g.integers(len(P))) if j+1<d else tbl[mode].index(0)
                    v[ix] += [0,100,1000000][rep%3]
                    z = conv(c,v,tbl)
                    audit_step(c,v,z)
                    c=z
                    mode = tbl[mode][v.index(max(v))]
                    bias *= 2*max(v)-sum(v)
                    mod *= max(v)
                    es += 1-F(max(v),sum(v))
                a,b = c[0],sum(c)
                cases+=1
                if 2*a>b:
                    assert 2*a-b <= bias and bias*b <= mod*mod
                    assert bias*(1+2*es) <= b
                if 4*a>3*b:
                    forced+=1
                    assert mode == 0 and 2*mod>b
                    assert (a-mod)*b*b <= 2*a*(b-a)**2
    return cases,forced


def weights(matrix, x, y, P):
    return [math.prod(int(matrix[a,y[p[j]]]) for j,a in enumerate(x)) for p in P]


def exact_bridges():
    # Enumerate every ordered intermediate layer. Compare integer products
    # with the direct composition. Reversals precompose AND postcompose.
    rng = np.random.default_rng(25602)
    cases = hit = exact = 0
    for n,k,d in [(2,3,3),(3,2,3),(3,3,2),(2,2,5)]:
        P,tbl = group(n)
        V = list(product(range(k),repeat=n))
        for rep in range(6):
            A = [rng.integers(1,11,size=(k,k)).astype(object) for _ in range(d)]
            if rep % 2:
                for M in A:
                    for i in range(k):
                        M[i,i] += 37
            B = {(i,i+1):M for i,M in enumerate(A)}
            for l in range(2,d+1):
                for i in range(d+1-l):
                    B[i,i+l] = B[i,i+l-1]@A[i+l-1]
            W = {(i,j,x,y):weights(B[i,j],x,y,P)
                 for i,j in B for x in V for y in V}
            for x in V:
                for y in V:
                    w = W[0,d,x,y]
                    integrated=[0]*len(P)
                    mass = fail = 0
                    for seq in product(V,repeat=d-1):
                        chain = (x,)+seq+(y,)
                        c = [1]+[0]*(len(P)-1)
                        for j in range(d):
                            v = W[j,j+1,chain[j],chain[j+1]]
                            c = conv(c,v,tbl)
                        integrated = [a+b for a,b in zip(integrated,c)]
                        mass+=c[0]
                        if 4*c[0] <= 3*sum(c):
                            fail += c[0]
                        if n==2:
                            u=math.prod(W[j,j+1,chain[j],chain[j+1]][0]
                                -W[j,j+1,chain[j],chain[j+1]][1] for j in range(d))
                            assert c[0]-c[1]==u
                        exact += 1
                    assert integrated==[a*len(P)**(d-1) for a in w]
                    assert fail*w[0] <= 3*mass*(sum(w)-w[0])
                    cases+=1

            @lru_cache(None)
            def visit(i,j,x,y):
                w = W[i,j,x,y]
                if 4*(sum(w)-w[0]) >= w[0]:
                    return w[0]
                if j-i==1:
                    return 0
                left = sum(W[i,i+1,x,z][0]*visit(i+1,j,z,y) for z in V)
                right = sum(W[j-1,j,z,y][0]*visit(i,j-1,x,z) for z in V)
                return max(left,right)
            for i,j in B:
                if j-i>1:
                    for x,y in product(V,repeat=2):
                        w = W[i,j,x,y]
                        assert visit(i,j,x,y) <= 4*(sum(w)-w[0])
                        for t in range(i+1,j):
                            for h in range(len(P)):
                                assert sum(W[i,t,x,z][0]*W[t,j,z,y][h] for z in V) == w[h]
                                assert sum(W[i,t,x,z][h]*W[t,j,z,y][0] for z in V) == w[h]
                                hit+=2
            visit.cache_clear()
    return cases,exact,hit


def crossing():
    import scipy.linalg as la
    exact = numerical = 0
    for n in range(2,19):
        d = 2*n+1
        A = [[(i,0),(i,1)] + [(i,j+2) for j in range(n) if j<i<j+n+2]
             for i in range(d+1)]
        pos = {p:m for m,p in enumerate(u for a in A for u in a)}
        B = [np.zeros((len(A[i]),len(A[i+1])),dtype=object) for i in range(d)]
        for C in B:
            C[0,0]=C[1,1]=1
        B[n][1,0]=1
        for j in range(n):
            path = [(j,0)]+[(k,j+2) for k in range(j+1,j+n+2)]+[(j+n+2,1)]
            for (k,p),(l,q) in zip(path,path[1:]):
                B[k][A[k].index((k,p)),A[l].index((l,q))]=1
        def seg(T,i,k):
            out = T[i][:2]
            for t in range(i+1,k):
                out = out @ T[t]
            return out[:,:2]
        assert seg(B,0,d).tolist()==[[1,n],[1,1]]
        for j in range(n):
            U = seg(B,j,j+n+2)
            assert U.tolist()==[[1,1],[1,1]]
            exact+=1
        if n>6:
            continue
        # Finite positive heat kernels. Unwanted transitions can be
        # suppressed before forming powers, keeping the inserted entries.
        D = len(pos)
        eps = 1.e-5
        mats = []
        for j,C in enumerate(B):
            ix = [pos[u] for u in A[j]]
            iy = [pos[v] for v in A[j+1]]
            G = -1000*np.eye(D)
            G[ix+iy,ix+iy]=0
            G[np.ix_(ix,iy)] = eps*C.astype(float)
            G[np.ix_(iy,ix)] = eps*C.T.astype(float)
            # common positive mixing o(eps^2), to avoid jumps between
            # sectors separated by many layers in the finite test
            G += eps**(2*d)
            U = la.expm(G)
            assert U.min()>0
            mats.append(U/eps)
        def score(T,i,j):
            out = T[i][[pos[i,0],pos[i,1]]]
            for t in range(i+1,j):
                out=out@T[t]
            return out[:,[pos[j,0],pos[j,1]]]
        V = score(mats,0,d)
        assert V[0,0]*V[1,1]/(V[0,1]*V[1,0])<=2/n
        pr = 0.
        for j in range(n):
            U = score(mats,j,j+n+2)
            assert U[0,0]*U[1,1]/(U[0,1]*U[1,0])>.5
            paths = [[(i,0 if i<=j else (1 if i>=j+n+2 else j+2))
                      for i in range(d+1)],[(i,int(i<=n)) for i in range(d+1)]]
            pr += math.prod(mats[i][pos[path[i]],pos[path[i+1]]]
                            for path in paths for i in range(d))/(V[0,1]*V[1,0])
            numerical += 1
        assert 1-1/n < pr <= 1+1e-7
    return exact,numerical


if __name__ == "__main__":
    for test in (simple,convex,fractions,exact_bridges,crossing):
        print('SHU',test.__name__,test(),flush=True)
    if '--lean' in sys.argv:
        lean()
