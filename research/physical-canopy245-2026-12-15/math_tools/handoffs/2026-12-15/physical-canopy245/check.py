"""Offline checks of the CAN finite estimates. No production sampling."""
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
    results = re.findall(r"'Canopy245\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Canopy245\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 26
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def marginal(w, coords):
    bag = {}
    for x, weight in w.items():
        y = tuple(x[i] for i in coords)
        bag[y] = bag.get(y, 0) + weight
    return bag


def project(w, coords):
    bag = marginal(w, coords)
    return {x: bag[tuple(x[i] for i in coords)] for x in w}


def cmi(w, i, j, base):
    a, b, c, d = [project(w, k) for k in
                  (base+i+j, base, base+i, base+j)]
    return {x: F(a[x]*b[x], c[x]*d[x]) for x in w}


def mxprob(w, ratios, cap):
    # Check the sharp bound for every jump of the tail, using integer weights.
    mass = {}
    for x, r in ratios.items():
        mass[r] = mass.get(r, 0) + w[x]
    total = sum(w.values())
    upper = 0
    for r, weight in sorted(mass.items(), reverse=True):
        upper += weight
        assert r*upper <= total*cap
    return len(mass)


def chains():
    # Y on the first edge and in the middle. C is the public part of node 0.
    reports = cuts = jumps = paths = 0
    for seed, n in product(range(5), (3, 4, 5)):
        base = (n+1, n+2, n+3)
        atoms = list(product(range(2), repeat=n+4))
        rng = np.random.default_rng(55221 + seed*80+n)
        h = rng.integers(1, 15, (n, 2, 2, 2, 2)).tolist()
        def val(x):
            return math.prod(
                h[i][x[i]][x[i+1]][x[n+1] if i == 0 else 0][
                    x[n+2] if i == 0 else (x[n+3] if i == n//2 else 0)]
                for i in range(n))
        q = {x: val(x) for x in atoms}
        p = {x: q[x]*(1+x[n+1]+(1+seed)*(x[0]+2*x[n]+7*x[0]*x[n]))
             for x in atoms}
        P, Q = sum(p.values()), sum(q.values())
        jstar = max(F(p[x]*Q,q[x]*P) for x in atoms)
        w = {}
        g = {}
        for i in range(n):
            for j in range(i+1, n+1):
                g[i,j] = cmi(q, (i,), (j,), base)
                w[i,j] = cmi(p, (i,), (j,), base)
                outside = ((tuple(range(i+1))),tuple(range(j,n+1)))
                assert g[i,j] == cmi(q, *outside, base)
                p1,p2 = [project(p, base+c) for c in ((i,j),tuple(range(i,j+1)))]
                q1,q2 = [project(q, base+c) for c in ((i,j),tuple(range(i,j+1)))]
                for x in atoms:
                    assert p1[x]*q2[x] == p2[x]*q1[x]
                cuts += 1
        groups = {}
        for x in atoms:
            groups.setdefault(x[n:]+(x[0],), {})[x] = p[x]
        for steps in product(range(2), repeat=n-1):
            i,j = 0,n
            order = [(i,j)]
            for step in steps:
                i,j = i+step,j+step-1
                order.append((i,j))
            ratio = {x:g[0,n][x]/min(g[z][x] for z in order) for x in atoms}
            for part in groups.values():
                jumps += mxprob(part, {x:ratio[x] for x in part}, 1)
                reports += 1
            ratio = {x:w[0,n][x]/min(w[z][x] for z in order) for x in atoms}
            # P(r>=t) <= 5*(J^4/t)^(1/5)
            mass = {}
            for x,r in ratio.items():
                mass[r] = mass.get(r,0)+p[x]
            m = 0
            for r,a in sorted(mass.items(), reverse=True):
                m += a
                assert r*m**5 <= (5*P)**5*jstar**4
            paths += len(atoms)
    return reports,cuts,jumps,paths


def arms():
    # two disjoint real segments, two unreported arcs
    rng = np.random.default_rng(245245)
    tested = 0
    for _ in range(24):
        def factors():
            return rng.integers(1,20,(2,2,2,2)).tolist()
        a,b,c,d = [factors() for _ in range(4)]
        p,q = {},{}
        for i,j,k,l,s,t,u,v,aa,bb in product((0,1), repeat=10):
            atom=i,j,k,l,s,t,u,v,aa,bb
            q[atom]=a[i][j][s][t]*b[k][l][u][v]
            p[atom]=q[atom]*c[i][k][aa][0]*d[j][l][bb][1]
        prior = (4,5,6,7)
        w = cmi(p,(0,2),(1,3),prior)
        ext = cmi(p,(0,2,8),(1,3,9),prior)
        assert w == ext
        wq = cmi(q,(0,2),(1,3),prior)
        q1,q2 = cmi(q,(0,),(1,),(4,5)),cmi(q,(2,),(3,),(6,7))
        left = cmi(p,(8,),(9,),prior)
        extra1 = cmi(p,(0,2),(9,),prior+(8,))
        extra2 = cmi(p,(0,2,8),(1,3),prior+(9,))
        for x in p:
            assert w[x]==left[x]*extra1[x]*extra2[x]
            assert wq[x]==q1[x]*q2[x]
            tested += 1
        P,Q = sum(p.values()),sum(q.values())
        dom = max(F(p[x]*Q,q[x]*P) for x in p)
        freq = {}
        for x in p:
            r = w[x]/wq[x]
            freq[r] = freq.get(r,0)+p[x]
        m=0
        for r,mass in sorted(freq.items(),reverse=True):
            m += mass
            assert m*m*r <= (2*P*dom)**2
    return tested


def first_error():
    # Exact compressed likelihoods for all sites, then direct full enumeration.
    count = direct = 0
    for n in range(2, 201):
        fail = 0
        for j in range(2,n+1):
            ratio = F(2*(n-1),n-j+1)
            fail += ratio <= 4
            assert (ratio <= 4) == (2*j <= n+3)
            count += 1
        assert fail*2 >= n-1
    for n in range(2,8):
        bits=list(product((0,1),repeat=n))
        allw = {}
        for u in bits:
            for k in range(2,n+1):
                for z in product((0,1),repeat=n-k):
                    y=u[:k-1]+(1-u[k-1],)+z
                    allw[(u,k,y)] = 2**k
        assert sum(allw.values()) == (n-1)*4**n
        last = cmi(allw,(0,),(1,),(2,))
        assert set(last.values())=={n-1}
        for j in range(1,n):
            tmp={}
            for (u,k,y),weight in allw.items():
                state = (0,k,u[j:]) if j<k-1 else (
                    (1,u[k-1]) if j==k-1 else (2,k))
                key = (u,state,y[:j])
                tmp[key] = tmp.get(key,0)+weight
            scores = cmi(tmp,(0,),(1,),(2,))
            for key,score in scores.items():
                if key[1][0]==1:
                    assert score==F(2*(n-1),n-j)
                    direct += 1
    return count,direct


if __name__ == '__main__':
    print("CAN3-9 reports cuts jumps paths", *chains())
    print("CAN15-17 two arms", arms())
    print("CAN21 sites and direct scores", *first_error())
    if '--lean' in sys.argv:
        lean()
