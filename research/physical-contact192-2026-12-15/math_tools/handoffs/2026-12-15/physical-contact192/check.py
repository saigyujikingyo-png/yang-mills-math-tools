"""Independent deterministic finite checks for CP. No Wilson sampling."""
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
    results = re.findall(r"'Window192\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window192\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 25
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def partitions(bits):
    if not bits:
        yield ()
        return
    i = bits & -bits
    for blocks in partitions(bits ^ i):
        yield (i,) + blocks
        for k in range(len(blocks)):
            yield blocks[:k] + (blocks[k] | i,) + blocks[k+1:]


def cumulant(x):
    moms = {a: float(np.prod(x[:, [j for j in range(5) if a >> j & 1]], axis=1).mean())
            for a in range(1, 32)}
    return sum((-1)**(len(P)-1) * math.factorial(len(P)-1)
               * math.prod(moms[a] for a in P) for P in partitions(31))


def moments(r, x):
    mean = r @ x
    diff = x[None, :, :] - mean[:, None, :]
    result = (r * np.prod(diff, axis=-1)).sum(axis=1)
    for a in range(5):
        for b in range(a):
            c, d, e = [j for j in range(5) if j not in (a, b)]
            p = diff[:, :, a] * diff[:, :, b]
            q = diff[:, :, c] * diff[:, :, d] * diff[:, :, e]
            result -= (p*r).sum(axis=1)*(q*r).sum(axis=1)
    return result


def five():
    rng = np.random.default_rng(192)
    sizes = [sum(len(P) == n for P in partitions(31)) for n in range(1, 6)]
    assert sizes == [1, 15, 25, 10, 1]
    assert sum(k * math.factorial(j) for j, k in enumerate(sizes)) == 150
    masks = np.array([[j >> k & 1 for k in range(5)] for j in range(32)])
    signs = (-1)**(5-masks.sum(axis=1))
    nodes, weights = np.polynomial.legendre.leggauss(6)
    cells = np.array(list(product(range(len(nodes)), repeat=5)))
    V = (1 + nodes[cells])/2
    weight = np.prod(weights[cells]/2, axis=1)
    emax = 0
    for t in range(24):
        # A discrete two-value alphabet at each site, finite positive common latent law.
        multi = rng.integers(1, 4, 8)
        acts = rng.uniform(-1.15, 1.15, (8, 5))
        l = np.repeat(1 / (1+np.exp(-acts)), multi, axis=0)
        p = np.prod(l[None, :, :] ** masks[:, None, :], axis=2).mean(axis=1)
        assert p[0] == 1
        theta = np.log(p)
        v0 = theta @ signs
        x = np.log(l)
        assert abs(cumulant(x) - moments(np.full((1, len(x)), 1/len(x)), x)[0]) < 2e-12
        # CP12, independently from the corner sum.
        r = np.exp(V @ x.T)
        r /= r.sum(axis=1)[:, None]
        emax = max(emax, abs(weight @ moments(r, x) - v0))
        # CP14 finite box, CP16, sorted CP17.
        shift = rng.normal(size=5)
        corner = (2*masks-1)*42 + shift
        emax = max(emax, abs(signs @ np.log(np.exp(corner @ masks.T) @ p) - v0))
        for j in range(5):
            a = np.array([k for k in range(32) if k & (1 << j) == 0])
            z = theta[a+(1 << j)]-theta[a]
            plus = -signs[a] > 0
            cost = sum(abs(np.sort(z[plus])-np.sort(z[~plus])))
            assert abs(v0) <= cost + 3e-14 <= 8*np.ptp(z) + 8e-14
            val = np.logaddexp(0, 39+z) - np.logaddexp(0, -39+z)
            emax = max(emax, abs(-signs[a] @ val - v0))
            assert z.max() <= x[:, j].max()+1e-14 and z.min() >= x[:, j].min()-1e-14
    assert emax < 3e-11, emax
    print('CP12–17: 24 positive latent tables, 52 partitions, 6^5 quadrature, max error < 3e-11')


def plateau():
    rng = np.random.default_rng(185192)
    count = 0
    for s in range(6, 66):
        ell = s*s
        for _ in range(6):
            # Genuine positive conditional odds are unnecessary for the deterministic inequality.
            coeffs = np.zeros(32)
            coeffs[0::2] = rng.uniform(-1e3, 1e3, 16)
            v0 = rng.uniform(0, 1)
            ratio = rng.uniform(-v0, v0, 16)
            ratio[15] = ell - rng.uniform(0, s)
            coeffs[1::2] = coeffs[0::2] + ratio
            for j in range(5):
                i = 1 << j
                other = np.array([a for a in range(32) if not a & i])
                d = 0 if not j else 30-i
                delta = coeffs[other+i]-coeffs[other]-(coeffs[d+i]-coeffs[d])
                signs = np.array([(-1)**a.bit_count() for a in other])
                scan = np.linspace(-ell+3*s, -s, 11)
                val = np.exp(-np.logaddexp(0, -scan[:, None]-delta)) @ signs
                err = math.exp(-2*s+v0)
                err += 15*math.exp(-s+2*v0) if not j else math.exp(-s) + 3.5*v0
                assert max(abs(val-1)) <= err + 2e-12
                count += len(scan)
    print('CP18–19: deterministic uniform switch bound on', count, 'readings')


def parity():
    for q in (2, 3, 4, 5):
        eps = F(1, 11)
        states = list(product(range(q), repeat=5))
        weights = {x: (1-eps)*int(sum(x)%q == 0)/q**4+eps/q**5 for x in states}
        for mask in range(31):
            row = {}
            for x, v in weights.items():
                y = tuple(x[j] for j in range(5) if mask >> j & 1)
                row[y] = row.get(y, 0) + v
            assert set(row.values()) == {F(1, q**mask.bit_count())}
        for x, v in weights.items():
            assert v*q**5 == eps + (1-eps)*q*int(sum(x)%q == 0)
    print('CP5–8: 124 uniform proper marginals of positive parity tables')


def grid():
    from collections import Counter
    # Symmetric dimensions are not essential.
    count = 0
    for m, p, q in [(1, 1, 3), (2, 2, 2), (3, 2, 2), (2, 3, 2), (2, 2, 3)]:
        L = m*p
        raw = Counter()
        ca, cb, tab, cv = (Counter() for _ in range(4))
        rows, cols, joint = (Counter() for _ in range(3))
        for args in product(range(q), repeat=1+m+p+L):
            y = args[0]
            a, b = args[1:1+m], args[1+m:1+m+p]
            u = args[-L:]
            v = tuple((y-a[k//p]-b[k%p]-u[k])%q for k in range(L))
            for k in range(L):
                assert (a[k//p]+b[k%p]+u[k]+v[k]) % q == y
            raw[y, a, u] += 1
            ca[(u, v), a] += 1
            cb[(u, v), b] += 1
            tab[(u, v), a, b] += 1
            cv[u, v] += 1
            rows[y, a, u] += 1
            cols[y, b, v] += 1
            joint[(u, v), y] += 1
        assert len(raw) == q**(1+m+L)
        assert set(rows.values()) == {q**p} and set(cols.values()) == {q**m}
        assert set(ca.values()) == set(cb.values()) == set(joint.values()) == {q}
        assert set(cv.values()) == {q*q} and set(tab.values()) == {1}
        for (c, a, b), v in tab.items():
            assert v*cv[c] == ca[c, a]*cb[c, b]
            assert q**(m-1)*ca[c, a] == q**m and q**(p-1)*cb[c, b] == q**p
        count += tab.total()
        # No side information, the pair loss is exactly one.
        t = Counter()
        for args in product(range(q), repeat=1+L):
            y, u = args[0], args[1:]
            v = tuple((y-x)%q for x in u)
            t[u, v] += 1
        assert len(t) == q**(1+L) and set(t.values()) == {1}
        assert F(q**(2*L), len(t)) == q**(L-1)
    print('CP26–29: full-extension counterexample,', count, 'roots')


def shearer():
    rng = np.random.default_rng(130192)
    def kl(q, r):
        return (q * np.log(q/r)).sum()
    count = 0
    for m, p in ((1, 1), (1, 3), (2, 2), (2, 4), (3, 3), (4, 2)):
        for _ in range(48):
            gridshape = (3, 2) + (2,)*(m+p)
            joint = np.exp(rng.normal(size=gridshape)*1.7)
            joint /= joint.sum()
            event = rng.uniform(size=gridshape) < .32
            while not event.any():
                event = rng.uniform(size=gridshape) < .32
            prob = joint[event].sum()
            q = joint*event/prob
            ref = rng.uniform(.2, .8, size=(3, m+p+1))
            r = np.zeros_like(joint)
            for s in range(3):
                row = joint[s].sum()
                for x in ref[s]:
                    row = np.multiply.outer(row, [x, 1-x])
                r[s] = row
            def div(t):
                axes = tuple(2+k for k in range(m+p) if k not in t)
                u = q.sum(axis=axes)
                v = r.sum(axis=axes)
                return kl(u[u>0], v[u>0])
            lhs = sum(div({j,m+k}) for j in range(m) for k in range(p))
            rhs = div(set(range(m+p))) + (p-1)*div(set(range(m))) + (m-1)*div(set(range(m,m+p)))
            rhs += (m-1)*(p-1)*div(set())
            assert lhs <= rhs + 2e-13
            # The log-density projection step, independently of any near product property.
            def proj(t):
                axes = tuple(2+k for k in range(m+p) if k not in t)
                return np.log(joint.sum(axis=axes, keepdims=True)/r.sum(axis=axes, keepdims=True))
            bound = (proj(set(range(m+p)))+(p-1)*proj(set(range(m)))
                     +(m-1)*proj(set(range(m,m+p)))+(m-1)*(p-1)*proj(set()))
            assert rhs <= (q*bound).sum()-m*p*math.log(prob)+2e-13
            count += 1
    print('CP27: conditional entropy inequalities for', count, 'positive joint tables')

def geometry():
    # 2D coordinates with four positive edge types. Transverse translations are identical.
    def nxt(x, d):
        return (x[0]+int(d==0), x[1]+int(d==1))
    def ends(e):
        return e[0], nxt(*e)
    counts = [0, 0]
    for sign in (0, -1, 1):
        for rmax in (14, 20):
            smax = rmax + 6
            def v(x):
                return x[1]+sign*x[0]
            def coord(e):
                return max(abs(x[0]) for x in ends(e)), max(abs(v(x)) for x in ends(e))
            H = (rmax-6, rmax)
            V = (smax-6, smax)
            edges = [((t, x), k) for t in range(-rmax-2,rmax+3)
                     for x in range(-smax-rmax-2,smax+rmax+3) for k in range(4)]
            coords = {e:coord(e) for e in edges}
            rows = {e for e,(a,b) in coords.items() if a in H and b <= smax}
            cols = {e for e,(a,b) in coords.items() if b in V and a <= rmax}
            C = {e for e in rows if any(abs(abs(v(x))-q)<=2 for x in ends(e) for q in V)}
            assert rows & cols <= C
            assert not ((rows-C) & (cols-C))
            for e in C:
                assert len([q for q in V if any(abs(abs(v(x))-q) <= 2 for x in ends(e))]) == 1
            for pos, d in edges:
                for k in range(d+1, 4):
                    f = {(pos,d), (pos,k), (nxt(pos,d),k), (nxt(pos,k),d)}
                    if not f <= coords.keys():
                        continue
                    assert not (f & (rows-C) and f & (cols-C))
                    for a, b in product(H,V):
                        if any(coords[e][0]<a and coords[e][1]<b for e in f):
                            for e in f:
                                x,y = coords[e]
                                assert x <= a and y <= b
                                assert x<a and y<b or (x==a and e in rows) or (y==b and e in cols)
                        counts[0] += 1
    for R in (12, 17, 23, 32):
        for q in range(1, (R-4)//3):
            for t, x, d in product(range(-R,R+1),range(-R,R+1),range(4)):
                pts = ends(((t,x),d))
                if not (all(z[0]==t for z in pts) and abs(t)==R
                        or all(z[1]==x for z in pts) and abs(x)==R):
                    continue
                if not all(max(map(abs,z))<=R for z in pts):
                    continue
                proj = [(i,j,i+j,i-j) for i,j in pts]
                holes = [not (min(a,b)>=w+2 or max(a,b)<=-w-2)
                         for a,b,w in zip(*proj,(q,q,2*q,2*q))]
                assert sum(holes)<=1
                counts[1]+=1
    print('CP3,22,25: projected plaquette cases', counts[0], 'boundary edges', counts[1])


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    five()
    parity()
    plateau()
    grid()
    shearer()
    geometry()
    if '--lean' in sys.argv:
        lean()
    print('CP192 OK')
