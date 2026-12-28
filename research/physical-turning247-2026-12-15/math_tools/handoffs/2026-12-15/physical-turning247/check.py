"""Offline checks of the TRN finite estimates. No production sampling."""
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
    results = re.findall(r"'Turning247\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Turning247\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 22
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def merges():
    """All circular binary words in the small geometries, thicken then move."""
    count = moves = 0
    for half in range(2, 9):
        size = 2 * half
        for mask in range(1, 1 << size):
            if mask.bit_count() >= half:
                continue
            count += 1
            word = [int(mask >> j & 1) for j in range(size)]
            # Unit cells; put a cut inside each of two opposite empty cells.
            j = next(i for i in range(half) if not (word[i] or word[i + half]))
            w = word[j:] + word[:j]
            assert w[0] == w[half] == 0
            # Each group of occupied cells then lies in an arc strictly shorter than half.
            gaps = []
            ones = []
            for pos in (0, half):
                t = w[pos:pos+half]
                seg = [l for l in range(half) if t[l]]
                if seg:
                    assert max(seg) - min(seg) + 1 < half
                    ones.extend(l+pos for l in seg)
            first = [ones[(i+1) % len(ones)] + (size if i == len(ones)-1 else 0)
                     - x - 1 for i, x in enumerate(ones)]
            gaps = [F(h) for h in first if h]
            # Circular spans and gaps are rational. Recompute two antipodes
            # after every merge, including for nonintegral gaps.
            bands = [F(1)]
            start = next(i for i, h in enumerate(first) if h)
            for h in first[start:]+first[:start]:
                if h:
                    bands.append(F(1))
                else:
                    bands[-1] += 1
            bands = bands[1:]
            # Each gap precedes the correspondingly indexed band.
            assert len(bands) == len(gaps) and sum(bands) == mask.bit_count()
            while len(gaps) > 1:
                edges = np.cumsum([F(0)]+[i+j for i, j in zip(bands, gaps)], dtype=object).tolist()
                assert edges[-1] == size and sum(bands) < half
                if max(gaps) > half:
                    break
                pair = next((i, j) for i in range(len(gaps)) for j in range(i+1, len(gaps))
                            if max(edges[i]+half, edges[j]) <
                            min(edges[i]+gaps[i]+half, edges[j]+gaps[j]))
                i, j = pair
                assert edges[j] - edges[i] - gaps[i] < half
                assert size - (edges[j]-edges[i]) - gaps[j] < half
                eps = min(gaps[j], half-sum(bands))/2
                gaps[i] += gaps[j]-eps
                bands[j-1] += eps+bands[j]
                del bands[j], gaps[j]
                moves += 1
            assert sum(bands)+sum(gaps) == size and max(gaps) > half
    return count, moves


def strips():
    rng = np.random.default_rng(247015)
    count = 0
    for dim in range(2, 7):
        z = rng.uniform(.05, 1, (dim, dim))
        S = z.T @ z + np.eye(dim) / 5
        roots, U = np.linalg.eigh(S)
        S /= roots[-1]
        roots = roots / roots[-1]
        def sp(x):
            return (U * np.exp(x * np.log(roots))) @ U.T
        for k in (2, 3, 5):
            denom = sum(roots**(4*k))
            for a, b in product(range(1, 2*k+1), repeat=2):
                D = np.linalg.matrix_power(S, a) * rng.uniform(-1, 1, (dim, dim))
                E = np.linalg.matrix_power(S, b) * rng.uniform(-1, 1, (dim, dim))
                total = 4*k-a-b
                for frac in (0., .01235, .5, .876, 1.):
                    y = total*frac
                    r = min(2*k-a, y)
                    t = y-r
                    l = 2*k-a-r
                    u = 2*k-b-t
                    assert min(r, t, l, u) >= -1e-12
                    B = sp(l) @ D @ sp(r)
                    C = sp(t) @ E @ sp(u)
                    assert max(np.linalg.norm(B)**2, np.linalg.norm(C)**2) <= denom + 2e-12
                    z = y + 1j*rng.normal(0, 4*k)
                    test = np.trace(D @ sp(z) @ E @ sp(total-z))
                    assert abs(test) <= denom + 2e-12
                    assert abs(test - np.trace(B @ sp(z-y) @ C @ sp(y-z))) < 2e-12
                    count += 1
    # A nonnegative SPD matrix whose square root has a negative entry.
    S = np.array([[1., .5, .001], [.5, 1., .5], [.001, .5, 1.]])
    roots, U = np.linalg.eigh(S)
    assert roots[0] > 0 and sp(.5)[0, 2] < -.03
    return count


def recovery():
    rng = np.random.default_rng(247012)
    count = 0
    for r in (1, 2, 5, 9):
        for _ in range(11):
            P = rng.dirichlet(np.full(6, .2), r)
            if r > 2:
                P[-1] = P[0]
            p = np.mean(P, axis=0)
            Q = P.T @ P/r
            eps = rng.uniform(.0001, .01)
            B = Q + rng.normal(size=(6, 6)) * eps
            err = np.sum(abs(Q-B))
            D = np.sum(abs(Q-B), axis=0)/p
            assert abs(p@D-err) < 1e-13
            for f in product([-1., 0., 1.], repeat=6):
                y = np.array(f)
                h = np.max(abs((y@Q)/p)/(D+eps))
                assert abs(np.sum((P@y)**2) - r*y@Q@y) < 1e-12
                assert np.max(abs(P@y))**2 <= r*(err+eps)*h + 1e-12
                assert np.max(abs(P@y)) <= math.sqrt(r*(err+eps)) * (1+h)/2 + 1e-12
                count += 1
    for den in range(1, 45):
        t = F(1, den)
        a = [F(1, 2)-t/2, F(1, 2)+t/2]
        assert sum(abs((a[i]*a[j]+a[1-i]*a[1-j])/2-F(1, 4))
                   for i, j in product(range(2), repeat=2)) == t*t
        assert sum(abs(x-F(1, 2)) for x in a) == t
    return count


def decision():
    pairs = mixed = 0
    points = [F(i, 24) for i in range(25)]
    for x, y, p in product(points, repeat=3):
        h = min(x, p)+min(y, p)-p
        assert h <= min(x, y) and min(x, y)**2 <= x*y
        pairs += 1
    # Dependent reports. Equal masked marginals on the swapped labels.
    # For each orbit choose every integral coupling of a trit and a bit,
    # and group n replicas by the exact number of positive reports.
    tables = {}
    for t in product(range(5), repeat=6):
        if sum(t) != 4:
            continue
        tables.setdefault(sum(t[3:]), []).append((t[2]-t[0], t[5]-t[3]))
    for k, rows in tables.items():
        for (a, b), (c, d) in product(rows, repeat=2):
            if a+b != -(c+d):
                continue
            delta = F(a+b, 4)
            # Use sum of the sign scores, not independent signs on both sides.
            for N in (1, 2, 4, 7):
                R = F(0)
                for j in range(N+1):
                    weight = F(math.comb(N, j)*(4-k)**(N-j)*k**j, 4**N)
                    if weight:
                        h = ((N-j)*F(a+c, 2*(4-k)) if j < N else 0)
                        h += (j*F(b+d, 2*k) if j else 0)
                        R += weight*(h/N)**2
                assert R <= F(1, N)
                assert delta**2 <= 1
                mixed += 1
    return pairs, mixed


def trits():
    n = 0
    for length in range(2, 8):
        for drop in range(length):
            rows = {}
            for w in product(range(3), repeat=length):
                x = w[:drop]+w[drop+1:]
                tag = sum(w) % 3
                rows.setdefault(x, [0, 0, 0])[tag] += 1
                assert sum((-i)%3 for i in w[::-1]) % 3 == (-tag)%3
                n += 1
            assert all(z == [1, 1, 1] for z in rows.values())
    return n


if __name__ == "__main__":
    print("TRN10–11 circular placements / exact merges", merges())
    print("TRN4–6 signed insertions and complex displacements", strips())
    print("TRN12–13 finite posterior supports", recovery())
    print("TRN16–22 wagers / correlated reports", decision())
    print("TRN24 proper masks", trits())
    if "--lean" in sys.argv[1:]:
        lean()
