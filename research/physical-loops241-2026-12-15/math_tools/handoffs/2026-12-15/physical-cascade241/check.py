"""Exact finite checks of CAS plus numerical tests on true periodic laws."""
from collections import defaultdict
from itertools import permutations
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
    results = re.findall(r"'Cascade241\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Cascade241\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 42
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def majority():
    # All 0,1,2 tables, including zeros and repeated maxima.
    tests = strict = 0
    for n in range(1, 7):
        entries = np.asarray(list(product(range(3), repeat=n)), dtype=np.int64)
        total = entries.sum(axis=1)
        pos = np.maximum(2*entries-total[:, None], 0)
        lhs = np.maximum(2*(entries @ entries.T)-np.outer(total, total), 0)
        rhs = pos @ pos.T
        assert np.all(lhs <= rhs)
        if n <= 2:
            assert np.array_equal(lhs, rhs)
        tests += lhs.size
        strict += int(np.sum(lhs < rhs))
    assert strict > 0
    return tests, strict


def cycles(perm):
    lengths = []
    active = set(range(len(perm)))
    while active:
        i, j = active.pop(), 1
        while perm[i] in active:
            active.remove(perm[i])
            j, i = j+1, perm[i]
        lengths.append(j)
    return lengths


def replica_products():
    # Integer identities, d! orientations. The omitted Perron factor cancels.
    # d <= 4, row sum <= 20, all products bounded by 24^2 * 20^12.
    products = twisted = 0
    for d, n in [(2, 4), (3, 4), (4, 4)]:
        G = list(permutations(range(d)))
        z = np.array(list(product(range(n), repeat=d)), dtype=int)
        action = [np.ravel_multi_index(z[:, g].T, (n,)*d) for g in G]
        signs = [(-1)**(d-len(cycles(g))) for g in G]
        assert signs.count(1) == signs.count(-1) == len(G)//2
        for q in [4, 8, 12]:
            v = np.array([1, 0, 0, 0])
            S = q*np.eye(n, dtype=np.int64)+1+np.outer(v, v)
            M = [np.linalg.matrix_power(S, t) for t in range(3*d+1)]
            tab = []
            for t in [1, 2, 3]:
                W = np.prod(M[t][z[:, None, :], z[None, :, :]], axis=-1)
                even = sum(W[:, g] for g, sign in zip(action, signs) if sign == 1)
                odd = sum(W[:, g] for g, sign in zip(action, signs) if sign == -1)
                det = even-odd
                good = np.maximum(2*W-even-odd, 0)
                tab.append((W, even, odd, det, good))
                for perm, indices in zip(G, action):
                    expected = math.prod(int(M[t*length].trace()) for length in cycles(perm))
                    assert W[:, indices].trace() == expected
                    twisted += 1
            (W, E, O, C, L), (V, A, B, D, J), (Y, R, T, H, F0) = tab
            half = len(G)//2
            assert np.array_equal(W @ V, Y)
            assert np.array_equal(C @ D, len(G)*H)
            assert np.array_equal(E @ A, half*R)
            assert np.array_equal(O @ B, half*R)
            assert np.array_equal(E @ B, half*T)
            assert np.all(np.maximum(C, 0) @ np.maximum(D, 0) >= half*np.maximum(H, 0))
            assert np.all(L @ J >= F0)
            if q == 12:
                assert np.any(F0 > 0)
            products += Y.size
    return products, twisted


def exact_paths(n, diagonal=4):
    step = np.array([[diagonal, 1], [1, diagonal]], dtype=np.int64)
    mats = [np.linalg.matrix_power(step, i) for i in range(2*n+1)]
    states = list(product(range(2), repeat=2))
    paths = []
    for x in product(range(2), repeat=n):
        paths.append((x+(x[0],), int(np.prod(step[x, np.roll(x, -1)]))))
    ratio = {}
    for t, m in enumerate(mats[1:n+1], 1):
        for a, (x, y) in enumerate(states):
            for b, (u, v) in enumerate(states):
                ratio[t, a, b] = F(int(m[x, v]*m[y, u]), int(m[x, u]*m[y, v]))
    return paths, ratio, int(mats[n].trace())**2, int(mats[2*n].trace())


def check_selection():
    # Prefix and suffix stopping times. Every candidate crosses time 4.
    n = 8
    paths, ratio, mass, swapped = exact_paths(n)
    bins = defaultdict(int)
    counted = 0
    for x, h in paths:
        for y, k in paths:
            i = next((t for t in [1, 2] if x[t] > y[t]), 3)
            j = next((t for t in [7, 6] if x[t] < y[t]), 5)
            bins[j-i, 2*x[i]+y[i], 2*x[j]+y[j]] += h*k
            counted += 1
    assert sum(bins.values()) == mass
    assert sum(ratio[key]*w for key, w in bins.items()) == swapped

    # Disjoint decision in the true law, two images after exchanging the tails.
    paths, ratio, mass4, swapped4 = exact_paths(4)
    total = 0
    for x, h in paths:
        for y, k in paths:
            i, j = (0, 1) if (x[1]-y[1])*(x[0]-y[0]) < 0 else (2, 4)
            total += h*k*ratio[j-i, 2*x[i]+y[i], 2*x[j]+y[j]]
    assert (mass4, swapped4, total) == (498436, 397186, 462466)
    return counted, mass, swapped, int(total)


def selected_ratios():
    # Conditional means for three overlapping arms and products on disjoint arms.
    paths, ratio, _, _ = exact_paths(6)
    families = [[(0, 3)], [(1, 4)], [(2, 5)], [(0, 2), (3, 5)],
                [(0, 1), (1, 2), (2, 5)]]
    rows = defaultdict(lambda: [0]+[F(0)]*len(families))
    for x, g in paths:
        for y, h in paths:
            z = tuple(2*a+b for a, b in zip(x, y))
            key = (5, z[0], z[5])
            table = rows[key]
            table[0] += g*h
            for j, arms in enumerate(families, 1):
                table[j] += g*h*math.prod(ratio[b-a, z[a], z[b]] for a, b in arms)
    checks = 0
    for key, (mass, *totals) in rows.items():
        for value, arms in zip(totals, families):
            assert value == mass*(ratio[key] if len(arms) % 2 else 1)
            checks += 1
    return checks


def adaptive():
    # Enumerate actual bridges in a full circle, with a nontrivial return arc.
    # A leaf's next split is chosen from already revealed endpoints.
    paths, ratio, mass, _ = exact_paths(8, diagonal=11)
    u = {key: max(F(0), 1-v) for key, v in ratio.items()}
    def value(z, i, j):
        return u[j-i, z[i], z[j]]
    count = active = hits = 0
    for h in [6, 8]:
        table = defaultdict(lambda: [0, 0])
        q = F(1, 2)
        for x, w in paths:
            for y, v in paths:
                z = tuple(2*a+b for a, b in zip(x, y))
                root = (h, z[0], z[h])
                subtotal = table[root]
                subtotal[0] += w*v
                count += 1
                if 1-u[root] >= q:
                    subtotal[1] += w*v
                    continue
                active += 1
                leaves = [(0, h)]
                while True:
                    candidates = [(i, j) for i, j in leaves if j > i+1]
                    if not candidates:
                        break
                    i, j = max(candidates, key=lambda a: (z[a[0]]+z[a[1]], a[1]-a[0]))
                    t = i+1+(2*z[i]+z[j]+i) % (j-i-1)
                    leaves.remove((i, j))
                    leaves.extend([(i, t), (t, j)])
                    defect = 1-math.prod(value(z, a, b) for a, b in leaves)
                    if defect >= q:
                        hits += 1
                        subtotal[1] += w*v
                        break
                    assert sum(float(ratio[b-a, z[a], z[b]]) for a, b in leaves) < math.log(2)
        assert sum(a for a, _ in table.values()) == mass
        for root, (total, hit) in table.items():
            assert q * hit <= total * (1-u[root])
    assert 0 < hits < active < count
    return count, active, hits


def graph():
    # Shortest paths of a symmetric graph advance exactly one layer per edge.
    # Count them by propagating forward, with no floating-point heat kernel.
    checked = 0
    for k in range(2, 19):
        B = 2
        L = (2*k+3)*B
        intervals = [(j*B, (j+k+2)*B) for j in range(1, k+1)]
        links = [(0, a, b) for a, b in intervals] + [(1, (k+1)*B, (k+2)*B)]
        edges = defaultdict(list)
        for t in range(L):
            for u in [0, 1]:
                edges[t, u].append(u)
        for c, (u, a, b) in enumerate(links, 2):
            for t in range(a, b):
                edges[t, u if t == a else c].append(1-u if t+1 == b else c)
        def routes(a, b, origin):
            q = {origin: 1}
            for t in range(a, b):
                q1 = defaultdict(int)
                for state, v in q.items():
                    for target in edges[t, state]:
                        q1[target] += v
                q = q1
            return q[0], q[1]
        assert routes(0, L, 0) == (1, k)
        assert routes(0, L, 1) == (1, 1)
        for a, b in intervals:
            for u in [0, 1]:
                assert routes(a-1, b+1, u) == (1, 1)
                checked += 1
        # The larger layer spacing used in the continuous-time proof.
        width = 64*(k+2)
        ell = (2*k+3)*width
        assert 32*ell <= width**2
        assert (k+2)*width >= F(ell, 2)
    return checked


def thermal_tests():
    rng = np.random.default_rng(174241)
    total = 0
    for d, ell in product([2, 3, 5, 8], [12, 24]):
        for mode in range(10):
            A = rng.random((2*d, d))
            S = A.T @ A + 2.**mode*np.eye(d)
            S /= np.linalg.eigvalsh(S)[-1]
            vals = np.linalg.eigvalsh(S)
            powers = [np.linalg.matrix_power(S, t) for t in range(ell+1)]
            K = powers[ell].trace()
            pi = np.diag(powers[ell])/K
            col = powers[ell//2]/np.sqrt(K*pi)[:, None]
            dist2 = np.sum((col[:, None]-col[None, :])**2, axis=-1)
            energy = -np.dot(vals**ell, np.log(vals))/K
            for t in [1, 2]:
                def pair(s):
                    P = powers[s]*powers[ell-s]/K
                    assert np.sum(P*dist2) <= 4*s*energy+5e-12
                    F0 = powers[s]/np.sqrt(np.outer(pi, pi))
                    v = np.log(F0)
                    D = (v[:, :, None, None]+v[None, None, :, :]-
                         v[:, None, None, :]-v.T[None, :, :, None])
                    wt = P[:, :, None, None]*P[None, None, :, :]
                    assert abs(np.sum(wt*np.exp(-D))-
                               np.sum(powers[ell]**2)/K**2) < 2e-11
                    return D, wt
                E, Q = pair(t)
                for m in [2, 3, 4, 5]:
                    D, P = pair(m*t)
                    u = -np.expm1(-np.maximum(E, 0))
                    g = -np.log1p(-u**m)
                    assert np.sum(P*np.maximum(D, 0)) <= np.sum(Q*g)+3e-10
                    assert np.all(g <= math.log(2)+np.maximum(E-math.log(m), 0)+2e-9)
                    total += 1
    return total


def torus():
    # Tensor square of the unit circle. Sample spacing and cutoff are diagnostic.
    x = (np.arange(8192)+.5)/8192-.5
    def one(t):
        return np.exp(-(x[:, None]+np.arange(-4, 5)[None, :])**2/(4*t)).sum(axis=1)/math.sqrt(4*math.pi*t)
    out = []
    for kappa, h in product([.02, .01], [.25, .125, .0625]):
        a = one(kappa*h)
        r = a*one(kappa*(4-h))
        r /= r.sum()
        assert np.all(one(kappa*h/2)**2 <= 2*a*a*(1+1e-12))
        mean_gap = 2*(r @ np.log(a)-np.log(a).mean())
        leading = 1/(24*kappa*h)
        assert abs(mean_gap-leading) < 2
        out.append(round(kappa*h*mean_gap, 6))
    return out


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ['--lean'])
    out = (majority(), replica_products(), check_selection(), selected_ratios(), adaptive(),
           graph(), thermal_tests(), torus())
    if '--lean' in sys.argv:
        lean()
    print('CAS241 majority, replicas, stopping, overlap, refinement, graph, thermal, torus:', out)
