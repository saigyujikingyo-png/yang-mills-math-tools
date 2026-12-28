"""Offline checks of the NDL finite estimates. No production sampling."""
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
    results = re.findall(r"'Needle253\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Needle253\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 21
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)







def menus():
    rng = np.random.default_rng(725301)
    count = 0
    for j, n, dx, dy in product((1, 2, 5, 11), (1, 4), (2, 7), (3, 8)):
        for _ in range(50):
            a = rng.integers(1, 100, (j, n)).astype(float)
            a /= np.linalg.norm(a, axis=1)[:, None]
            b = rng.integers(0, 100, (j, n, dx)).astype(float)
            c = rng.integers(0, 100, (j, n, dy)).astype(float)
            b[..., 0] += 1
            c[..., 0] += 1
            b /= np.linalg.norm(b, axis=2)[..., None]
            c /= np.linalg.norm(c, axis=2)[..., None]
            vals = np.einsum('js,jsx,jsy->jsxy', a, b, c)
            left = np.einsum('js,jsx->sx', a, b*b)
            right = np.einsum('js,jsy->sy', a, c*c)
            joint = np.sqrt(left[:, :, None]*right[:, None, :])/j
            assert np.linalg.norm(joint) <= 1+1e-13
            assert np.min(j*joint - vals.max(0)) > -1e-14
            count += 1
    return count


def signed_density():
    # Exact row normalization, including a zero row and negative entries.
    # The maximum-volume basis is chosen in the row hull (a smaller ball).
    from itertools import combinations
    rng = np.random.default_rng(725302)
    count = neg = 0
    for _ in range(800):
        raw = (rng.integers(-4, 5, (5, 2)) @ rng.integers(-3, 4, (2, 6)))
        raw[0] = 0
        if raw.sum() == 0:
            continue
        rows = [[F(int(x), int(raw.sum())) for x in row] for row in raw]
        if any(x < 0 for row in rows for x in row):
            neg += 1
        norms = [sum(map(abs, row)) for row in rows]
        assert sum(map(sum, rows)) == 1
        normed = [[x/(z or 1) for x in row] for z, row in zip(norms, rows)]
        pairs = list(combinations(range(5), 2))
        def area(pair):
            i, j = pair
            a, b = normed[i], normed[j]
            return abs(a[h]*b[k]-a[k]*b[h])
        for h, k in combinations(range(6), 2):
            at = max(pairs, key=area)
            if area(at):
                break
        else:
            continue
        dom = [abs(x)+abs(y) for x, y in zip(normed[at[0]], normed[at[1]])]
        assert sum(dom) == 2
        assert all(abs(x) <= z*d for row, z in zip(rows, norms)
                   for x, d in zip(row, dom))
        ref = rng.integers(0, 11, 30)
        pi = [F(int(x), int(ref.sum())) for x in ref]
        mass = [min(v, max(0, u)) for v, u in zip(pi, sum(rows, []))]
        err = sum(abs(u-v) for v, u in zip(pi, sum(rows, [])))/2
        assert sum(mass) >= 1-err
        count += 1
    assert neg > 700 and count > 700
    return count


def prices():
    count = 0
    for x, y, z, w in product(range(1, 10), repeat=4):
        p = [F(x, x+y), F(y, x+y)]
        q = [F(z, z+w), F(w, z+w)]
        mu = [[F(x, 10), F(z, 10)], [F(y, 10), F(w, 10)]]
        # A common public marginal, two conditional independent fillings.
        for a in (p, q):
            prod = sum(t*u*v for t, (u, v) in zip(a, mu))
            err = sum(t*min(u, v) for t, (u, v) in zip(a, mu))
            assert err**2 <= prod
        # Both ends retained with arbitrary dependence (stationary binary chain).
        t = min(p)/3
        coupling = [[p[0]-t, t], [t, p[1]-t]]
        keep = [min(u, v)/u for u, v in zip(p, q)]
        kept = sum(coupling[i][j]*keep[i]*keep[j] for i, j in product(range(2),repeat=2))
        assert kept >= 1-2*abs(p[0]-q[0])
        count += 1
    return count


def spans():
    count = 0
    for n in range(1, 14):
        for word in product((0, 1), repeat=n):
            hits = [a for a, z in enumerate(word) if z]
            D = max(hits, default=0)-min(hits, default=0)
            assert sum(word) <= 1+D
            for t in range(1, n+1):
                assert (D >= t) == any(word[i] and word[j]
                                       for i in range(n-t) for j in range(i+t, n))
            count += 1
    return count


def amplitudes():
    rng = np.random.default_rng(725303)
    count = 0
    for x, y, k in product((2, 3, 7), (2, 6, 9), (1, 2)):
        for _ in range(60):
            A = rng.random((x, y))
            A /= np.linalg.norm(A)
            L, s, R = np.linalg.svd(A, full_matrices=False)
            G = (L[:, :k]*s[:k]) @ R[:k]
            mass = np.sum(s[:k]**2)
            F0 = G/np.linalg.norm(G)
            U = ((L[:, :k]**2) @ s[:k])[:, None]
            V = (s[:k] @ (R[:k]**2))[None, :]
            phi = np.sqrt(U*V)/s[:k].sum()
            assert np.linalg.norm(phi) < 1+1e-13
            assert np.max(abs(F0)-math.sqrt(k)*phi) < 1e-13
            assert abs(np.sum(F0*A)**2-mass) < 1e-12
            for H in (0.5, 1, 2, 10):
                low = np.sum(A[A <= H*phi]**2)
                assert math.sqrt(mass) <= math.sqrt(low)+math.sqrt(k)/H+1e-13
            count += 1
    return count


def public_switch():
    table = [[F(int(w == i), 2) for w in (0, 1)] for i in (0, 1)]
    assert min(map(sum, table)) == F(1, 2)
    assert sum(min(a, b) for a, b in zip(*table)) == 0
    # One compressed event per column. Mixing two public positions can
    # *increase* the posterior product. A different table increases it on refinement.
    def posterior(aa, bb):
        return sum(a*b for a, b in zip(aa, bb))/2, sum(aa)*sum(bb)/4
    assert posterior(*table) == (0, F(1, 16))
    assert posterior(table[0], table[0]) == (F(1, 8), F(1, 16))
    return 3


if __name__ == '__main__':
    for test in (menus, signed_density, prices, spans, amplitudes, public_switch):
        print("NDL", test.__name__, test())
    if '--lean' in sys.argv:
        lean()
