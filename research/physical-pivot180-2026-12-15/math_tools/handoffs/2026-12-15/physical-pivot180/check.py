"""Independent deterministic finite checks for PU1–22. No Wilson sampling."""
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
    results = re.findall(r"'Pivot180\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Pivot180\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 14
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def rational():
    assert F(1, 192)-F(17, 4096) == F(13, 12288)
    assert F(13*10**6, 49152) > 260
    tested = 0
    for b in range(2, 24):
        for j in range(b+1):
            p = (F(j, b), F(b-j, b))
            for k in range(b+1):
                if k == j:
                    continue
                q = (F(k, b), F(b-k, b))
                score = tuple((v-u)/(v+u) for u, v in zip(p, q))
                mu = sum(u*z for u, z in zip(p, score))
                gap = sum((v-u)*z for u, v, z in zip(p, q, score))
                assert 0 < gap <= 2
                assert sum(u*(z-mu)**2 for u, z in zip(p, score)) <= gap
                for a in (F(0), F(1), F(1, 2), F(j, b), F(k, b)):
                    avg = a*score[0]+(1-a)*score[1]
                    if avg-mu-gap/3 < gap/16:
                        assert avg < mu+gap/2
                        assert mu+gap-avg-gap/3 >= gap/6
                    tested += 1
    return tested


def change_test():
    # 16 correlated segments, 4 symbols, 8 rows, one sparse coordinate per row.
    rng = np.random.default_rng(217180)
    z = rng.integers(1, 60, size=(8, 4)).astype(float)
    z[:4, :2] *= 60
    z[4:, 2:] *= 60
    z /= z.sum(1, keepdims=True)
    dst = np.linalg.norm(np.sqrt(z[:, None, :])-np.sqrt(z[None, :, :]), axis=2)
    eps = .45
    far = dst >= eps
    assert np.all(far[:4, 4:])
    g = (z[None, :, :]-z[:, None, :])/(z[None, :, :]+z[:, None, :])
    mu = (g*z[:, None, :]).sum(2)
    gap = (g*(z[None, :, :]-z[:, None, :])).sum(2)
    w = np.eye(2)[np.arange(8)//4] * (np.arange(8).reshape(-1, 1)+1)/9
    b = eps**2/64
    D = np.max(np.linalg.norm(w[:, None]-w[None], axis=2)/(dst+np.eye(8)))
    calls = [0, 0, 0]

    def read(cnt):
        avg = np.einsum('ijk,sk->sij', g, cnt/cnt[0].sum())
        delta = np.where(far[None, :, :], avg-mu-gap/3, 0)
        bhat = np.maximum(delta.max(axis=2), 0)
        loss = np.partition(bhat, 12, axis=0)[12]
        cand = np.all((avg-mu-gap/2 <= 1e-12) | ~far, axis=2)
        picks = cand.argmax(axis=1)
        for j in np.where(loss < b)[0]:
            assert (dst[j, picks] < eps).sum() >= 13
        out = np.maximum(0, (w-loss[:, None]/b).max(axis=0))
        assert (out > 0).sum() <= 1 and np.linalg.norm(out) <= 1
        for j in np.where(loss == 0)[0]:
            assert np.linalg.norm(w[j]-out) <= eps*D+1e-10
        calls[0] += 1
        calls[1] += int(np.any(out))
        calls[2] += int(np.any((loss > 0) & (loss < b)))
        return out, loss

    for n, r in product(range(8), (109, 2237, 20003)):
        for j in range(48):
            weights = np.linspace(0, .5, 48)[j]
            p = z[n]*(1-weights)+z[(n+4)%8]*weights
            counts = rng.multinomial(r, p, size=16)
            old, a = read(counts)
            s = rng.integers(16)
            i = rng.choice(4, p=counts[s]/r)
            counts[s, i] -= 1
            counts[s, (i+1)%4] += 1
            new, b0 = read(counts)
            assert np.abs(a-b0).max() <= 2/r+1e-12
            assert np.linalg.norm(new-old) <= 2*math.sqrt(2)/(r*b)+1e-12
    assert 0 < calls[2] < calls[1] < calls[0]
    return calls


def mask():
    # A weighted finite cycle of single-site moves, with nonproduct law.
    # Check PU12 by summation by parts. Conditional means use the whole mask exterior.
    rng = np.random.default_rng(99175)
    x = np.array(list(product([0, 1], repeat=9)), dtype=int)
    masks = np.array([[1, .6, 0, 0, 0, 0, 0, 0, 0],
                      [0, 0, 0, 1, .35, 0, 0, 0, 0],
                      [0, 0, 0, 0, 0, 0, 1, .4, 0]])
    ix = np.arange(len(x))
    flips = ix[:, None] ^ (2**np.arange(8, -1, -1))[None]
    err = 0.
    for _ in range(128):
        p = np.exp(rng.normal(size=len(x)))
        p /= p.sum()
        u = rng.normal(size=x.shape)
        t = rng.random(8)[x[:, 2::3] @ np.array([4, 2, 1])]
        g = rng.random(8)[x[:, 0::3] @ np.array([4, 2, 1])]
        f = .42*t+(1-t)*g
        div = lambda v: ((p[:, None]*v)[flips, np.arange(9)] -
                         p[:, None]*v).sum(1)/p
        lhs = np.dot(p*div(u), f)
        rhs = (p[:, None]*u*(t[flips]-t[:, None])*(.42-g[:, None])).sum()
        for a in masks:
            k = (x*(a == 0)) @ (2**np.arange(9))
            den = np.bincount(k, p)[k]
            fi = np.bincount(k, p*f)[k]/den
            rhs += np.dot(p*div(u*a), f-fi)
            assert abs(np.dot(p*div(u*a), fi)) < 1e-12
        err = max(err, abs(rhs-lhs))
    assert err < 5e-14
    return 128


def geometry():
    n = 0
    for m in range(1, 201):
        den = 2**m
        assert sum(math.comb(m, k)*2*k for k in range(m+1)) == m*den
        assert sum(math.comb(m, k)*(2*k-m)**2 for k in range(m+1)) == m*den
        n += 1
    from itertools import permutations
    points = [0, 3, 4, 5, 12, 15]
    rates = [1, 1, 2, 3, 2, 4]
    for radius in (4, 8, 12):
        prob = [F(0) for _ in points]
        for order in permutations(range(len(points))):
            r = sum(rates)
            q = F(1)
            for i in order:
                q *= F(rates[i], r)
                r -= rates[i]
            cells = [next(i for i in order if abs(y-points[i]) <= radius)
                     for y in points]
            for i, y in enumerate(points):
                if all(cells[i] == cells[j] for j, v in enumerate(points)
                       if 4*abs(y-v) <= radius):
                    prob[i] += q
        for i, y in enumerate(points):
            w = lambda a: sum(r for r, v in zip(rates, points)
                              if 4*abs(v-y) <= a*radius)
            assert prob[i] >= F(w(3), w(5))
    return n, 3*math.factorial(6)


if __name__ == "__main__":
    print("PU score comparisons", rational())
    print("PU reads, positive, margin", change_test())
    print("PU mask pairings", mask())
    print("PU cube dimensions, clock orders", geometry())
    if "--lean" in sys.argv:
        lean()
