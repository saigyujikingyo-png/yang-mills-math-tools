"""Independent deterministic finite checks for TB. No Wilson sampling."""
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
    results = re.findall(r"'Window194\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window194\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 14
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def kernel(p):
    """Relative density in orthonormal coordinates; no Perron rescaling."""
    return p / np.sqrt(p.sum(1)[:, None] * p.sum(0)[None, :])


def projections(joint):
    s = joint.shape
    a = joint.ndim
    tags = tuple(range(0, a, 2)) + tuple(range(1, a, 2))
    es = s[::2]
    j = joint.transpose(tags).reshape(math.prod(es), -1)
    q = kernel(j)
    b = q @ q.T
    probs = j.sum(1)
    values = np.indices(es).reshape(len(es), -1)
    vs = []
    for i in (0, -1):
        v = np.eye(es[i])[values[i]] * np.sqrt(probs[:, None])
        vs.append(v/np.linalg.norm(v, axis=0))
    return b, vs


def chains():
    rng = np.random.default_rng(194)
    totals = np.zeros(8, dtype=int)
    for m in range(1, 5):
        for trial in range(36):
            sizes = [2 + int(trial % 2 == 0)] * (1+2*m)
            if m >= 3:
                sizes[1:] = [2] * (2*m)
            joint = rng.integers(1, 10, sizes[0]).astype(float)
            for j, (a, b) in enumerate(zip(sizes, sizes[1:])):
                w = rng.integers(1, 30, (a, b)).astype(float)
                w[:min(a,b), :min(a,b)] += np.eye(min(a,b))*70
                joint = joint[..., None]*w
            joint /= joint.sum()
            ids = np.arange(joint.ndim)
            cross = joint.sum(axis=tuple(ids[1:-1]))
            C = kernel(cross)
            s = np.linalg.svd(C, compute_uv=False)
            sizesig = []
            fact = np.eye(sizes[0])
            for j in range(2*m):
                jk = joint.sum(axis=tuple(i for i in ids if i not in (j, j+1)))
                c = kernel(jk)
                fact = fact @ c
                sizesig.append(np.linalg.svd(c, compute_uv=False))
            assert np.max(np.abs(C-fact)) < 2e-12
            totals[0] += 1
            for r in [np.zeros(2*m, int), *np.eye(2*m, dtype=int),
                      np.ones(2*m, int)]:
                tail = [a[k:] for a, k in zip(sizesig, r)]
                assert np.sum(s[sum(r):]**2) <= sum(math.prod(row)**2 for row in zip(*tail)) + 1e-10
                for cutoff in (1., 1.05, 1.1, 1.2, 1.5, 2.):
                    p = cross[cross >= cutoff*cross.sum(1)[:,None]*cross.sum(0)].sum()
                    assert np.linalg.norm(s[sum(r):])+math.sqrt(sum(r))+1e-12 >= p*math.sqrt(cutoff)
                    totals[1] += 1
            b, (l, v) = projections(joint)
            bv = v.copy()
            for j in range(m+1):
                assert np.max(np.abs(l.T @ bv - C)) < 1e-12
                bv = b @ bv
                totals[2] += 1
            if np.max(np.abs(l.T@bv-C)) > 1e-13:
                totals[3] += 1
            for w in (l, v):
                y = w.copy()
                vectors = []
                for _ in range(m):
                    y = b @ y
                    vectors.append(y.ravel())
                g = np.array(vectors) @ np.array(vectors).T
                assert np.linalg.eigvalsh(g-(C*C).sum())[0] > -5e-11
                totals[4] += 1
            roots = np.linalg.eigvalsh(b)[::-1]
            for i, sig in enumerate(s):
                x = min(1., max(0., roots[i]))
                bound = 1/math.cosh(2*m*math.acosh(x**-.5)) if x > 0 else 0
                assert sig < bound + 1e-11
                totals[5] += 1
            # On the same root test a localized conditional resampling of each block.
            joint = joint/joint.sum(axis=tuple(ids[:-1]))/sizes[-1]
            pred = joint.sum(axis=tuple(ids[1:-1])).max(1).sum()
            b, (l, v) = projections(joint)
            roots = np.linalg.eigvalsh(b)[::-1][:sizes[-1]]
            assert np.minimum(1, 4*m*m*(1-roots)).sum() <= 8*sizes[-1]*(1-pred)+1e-10
            z = rng.normal(size=sizes[-1])
            f = np.sqrt(sizes[-1])*z[np.indices(joint.shape)[-1]]
            def average(f, remove):
                return np.broadcast_to((joint*f).sum(axis=remove, keepdims=True) /
                                       joint.sum(axis=remove, keepdims=True), joint.shape)
            fs = [average(f, tuple(k for k in ids if k != j)) for j in ids]
            def sq(f):
                return (f*f*joint).sum()
            diffs = [sq(q-p) for p, q in zip(fs,fs[1:])]
            assert abs(sum(diffs)-sq(f-fs[0])) < 1e-10
            F0 = sum(fs[1:])/(2*m)
            for a in range(1, 2*m+1):
                for c in range(a, 2*m+1):
                    w = average(F0, tuple(range(a, c+1)))
                    assert sq(F0-w) <= ((c+1-a)/(2*m))**2 * sum(diffs[a-1:c]) + 1e-11
                    totals[6] += 1
            totals[7] += 1
    assert totals[3] == totals[0]
    return tuple(map(int, totals))


def table():
    """Exact base, all ordered tables, repeated indices and true row choices."""
    cnt = 0
    for s in range(1, 8):
        marg = [F(1,2), F(1,3), F(1,6)]
        mat = [[F(s if i == k else 1,s+2) for k in range(3)] for i in range(3)]
        mix = [sum(marg[i]*mat[i][j] for i in range(3)) for j in range(3)]
        for tau in [F(11,10), F(7,5), F(2), F(3)]:
            p = sum(marg[i]*mat[i][j] for i,j in product(range(3),repeat=2)
                    if mat[i][j] >= tau*mix[j])
            for n in range(2, 6):
                miss = F(0)
                for tab in product(range(3), repeat=n):
                    prior = math.prod(marg[i] for i in tab)
                    err = F(0)
                    v = F(0)
                    for j in range(3):
                        u = [mat[i][j] for i in tab]
                        hit = [i for i,y in enumerate(u) if y >= tau * mix[j]]
                        ans = hit[0] if len(hit)==1 else 0
                        err += (sum(u)-u[ans])/n
                        v += (sum(u) - sum(w*w for w in u)/sum(u))/n
                    if n == 2:
                        t2 = sum(2*mat[tab[0]][j]*mat[tab[1]][j] /
                                 (mat[tab[0]][j]+mat[tab[1]][j]) for j in range(3))
                        assert 2*v == t2
                    assert v <= 2*err
                    miss += err*prior
                    cnt += 1
                assert miss <= 1-p+(n-1)/tau
    return cnt


def red():
    count = 0
    for m in range(1, 6):
        for r in range(1, 11):
            rho = r/101
            t = np.array([[1+rho, 1-rho],[1-rho,1+rho]])*.5
            x = np.array([.5,.5])
            for _ in range(2*m):
                x = x[...,None]*t
            b, _ = projections(x)
            lam = np.linalg.eigvalsh(b)[-2]
            assert 0 < lam <= 4*rho**2+1e-13
            if m==1:
                assert abs(lam - 2*rho**2/(1+rho**2)) < 1e-13
            count += 1
    return count


if __name__ == '__main__':
    print("TB5-14 chains, tail, lags, one-too-many, moments, roots, block tests, tables", chains())
    print("TB9-10,15 rational tables", table())
    print("TB15 gapped products, single-copy rates", red())
    if '--lean' in sys.argv:
        lean()
    print("TB OK")
