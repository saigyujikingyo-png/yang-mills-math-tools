"""Finite exact checks of FLT. No production data or Wilson simulation."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import prod, comb
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys


def lean():
    base = Path(__file__).resolve().parent
    core = base.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = base / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Filter253\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Filter253\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 20
    assert sorted(n for n, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def table_bounds():
    labels = 0
    rows = [tuple(F(x, 8) for x in (i, j, 8-i-j))
            for i in range(9) for j in range(9-i)]
    for p, q in product(rows, repeat=2):
        assert sum(a*b for a, b in zip(p, q)) <= max(p)
        for i in range(3):
            assert max(p) == p[i] or 2*(1-p[i]) >= 1
        labels += 1
    bins = 0
    for m, n in product(range(2, 5), repeat=2):
        for rows in product(range(1 << n), repeat=m):
            counts = [(a & b).bit_count() for j, a in enumerate(rows) for b in rows[:j]]
            assert sum(r.bit_count() for r in rows) <= n + sum(counts)
            assert sum(counts) <= sum(1+comb(k, 2) for k in counts)
            bins += 1
    return labels, bins


def height(x):
    return next((j//2+1 for j in reversed(range(len(x))) if x[j]), 0)


def swap(x):
    y = list(x)
    for j in range(1, len(y)-1, 2):
        y[j], y[j+1] = y[j+1], y[j]
    return tuple(y)


def shift(x, a, p):
    return ((x[0]+a) % p,) + x[1:]


def shells(m, p):
    # Average FLT11 by every possible image of the flag group and shift.
    # There is one zero shift and three individually uniform nonzero shifts.
    count = 0
    N = [1] + [(p*p-1)*p**(2*j-2) for j in range(1, m)]
    T = [[F(0)]*m for _ in range(m)]
    for x0 in product(range(p), repeat=2*(m-1)):
        x = x0+(0, 0)
        j = height(x)
        y = swap(x)
        assert swap(y) == x
        for a in range(p):
            h = height(shift(y, a, p))
            assert abs(j-h) <= 1
            assert j == 0 or not x[2*j-1] or h == j+1
            if h < m:
                T[j][h] += F(1 if a == 0 else 3, (1 if a == 0 else p-1)*N[j])
            count += 1
    assert T[0][0] == 1 and T[0][1] == 3
    for j in range(m):
        assert sum(T[j]) <= 4
        if j:
            assert T[j][j] <= F(4, p+1)
        for h in range(m):
            assert T[j][h]*N[j] == T[h][j]*N[h]
            if h != j:
                assert T[j][h]**2 * N[j] <= F(16, p*p-1)*N[h]
    # Exact Hilbert-Schmidt energy of the nonleading radial part for one sign.
    tr = sum(T[j][h]*T[h][j] for j, h in product(range(m), repeat=2))
    assert 1 < tr <= 1 + m*F(13, p)**2
    return count, str(tr)


SIGNS = (-1, 1)
PAIRS = tuple(product(SIGNS, repeat=2))


def reindex():
    count = 0
    for vals in permutations(range(5), 4):
        c = dict(zip(PAIRS, vals))
        for s, b, z, t in product(SIGNS, repeat=4):
            rev = {(b*d, s*w): -v % 5 for (d, w), v in c.items()}
            flip = {(d, w): c[d, d*w] for d, w in PAIRS}
            zp, tp = s*z, s*b*t
            good = []
            for d, f in PAIRS:
                assert (rev[b*d, zp]+c[d, z]) % 5 == 0
                assert (rev[b*f, b*f*tp]+c[f, f*t]) % 5 == 0
                assert flip[f, t] == c[f, f*t] and flip[d, d*z] == c[d, z]
                if c[d, z] == c[f, f*t]:
                    good.append((d, f))
                count += 1
            assert good == [(t*z, t*z)] and zp*tp == b*z*t
    return count


def applied_flag(rng, m, p):
    # Exact random upper block triangular map using elementary invertible rows.
    ops = []
    for j in range(m):
        lo = 2*j
        for _ in range(3):
            i = rng.randrange(2)
            ops.append((lo+i, lo+1-i, rng.randrange(p)))
        if j+1 < m:
            for i in range(2):
                ops.append((lo+i, rng.randrange(lo+2, 2*m), rng.randrange(p)))
    def action(x, inverse=False):
        y = list(x)
        for i, j, v in (reversed(ops) if inverse else ops):
            y[i] = (y[i] + (-1 if inverse else 1)*v*y[j]) % p
        return tuple(y)
    return action


def filters():
    rng = Random(253)
    count = hit = 0
    for p in (5, 7, 13, 31):
        for m in range(3, 16):
            randvec = lambda: tuple(rng.randrange(p) for _ in range(2*m))
            for _ in range(30):
                start = randvec()
                a = [start, start]
                z = rng.choice(SIGNS)
                eta = [1, -1]
                for j in range(1, m):
                    L, R = (applied_flag(rng, m, p) for _ in range(2))
                    b = randvec()
                    s = rng.choice(SIGNS)
                    f = rng.choice(SIGNS)
                    c = dict(zip(PAIRS, rng.sample(range(p), 4)))
                    plus = lambda x, y: tuple((r+t) % p for r, t in zip(x, y))
                    sub = lambda x, y: tuple((r-t) % p for r, t in zip(x, y))
                    nxt = []
                    for i in range(2):
                        key = c[eta[i], z]
                        x = R(shift(plus(swap(L(a[i])), b), key, p), True)
                        inv = L(shift(sub(swap(R(x)), swap(b)), -key, p), True)
                        assert inv == a[i]
                        nxt.append(x)
                    assert nxt[0][-2:] == nxt[1][-2:]
                    assert height(sub(*nxt)) <= j
                    assert j != 1 or nxt[0] != nxt[1]
                    if nxt[0] != nxt[1]:
                        hit += 1
                    count += 1
                    a, z, eta = nxt, s*z, [e*f for e in eta]
    return count, hit


def parity():
    ntests = 0
    for n in range(1, 9):
        states = list(product(SIGNS, repeat=n))
        even = [b for b in states if prod(b) == 1]
        for r in states:
            orbit = {tuple(x*y for x, y in zip(r, b)) for b in even}
            assert orbit == {a for a in states if prod(a) == prod(r)}
            ntests += len(even)
        for j in range(n):
            assert Counter(a[:j]+a[j+1:] for a in even) == Counter(
                a[:j]+a[j+1:] for a in states if prod(a) == -1)
    return ntests


def triples():
    checks = 0
    # All sign and colour assignments in the three-site version of FLT10.
    for colours in product((0, 1), repeat=3):
        if len(set(colours)) == 1:
            continue
        for tags in product(SIGNS, repeat=3):
            good = all(tags[i] == tags[j] for i, j in combinations(range(3), 2)
                       if colours[i] == colours[j])
            for s, b in PAIRS:
                choices = []
                for d in product(SIGNS, repeat=3):
                    keys = [(f, z*f**t) for f, z, t in zip(d, tags, colours)]
                    if len(set(keys)) == 1:
                        choices.append(d)
                    new = tuple(s*z*b**t for z, t in zip(tags, colours))
                    revkeys = [(b*f, z*(b*f)**t) for f, z, t in zip(d, new, colours)]
                    assert revkeys == [(b*i, s*j) for i, j in keys]
                    checks += 1
                if good:
                    eta = tags[colours.index(0)]*tags[colours.index(1)]
                    assert choices == [(eta,)*3]
                else:
                    assert not choices
    return checks


def cover():
    # Any omitted set meeting every consecutive half-circle contains a module.
    count = both = 0
    for half in range(2, 9):
        n = 2*half
        arcs = [sum(1 << ((i+k) % n) for k in range(half)) for i in range(n)]
        pairs = [(1 << i) | (1 << (i+half)) for i in range(half)]
        triples = [sum(1 << x for x in (a, b, c))
                   for a, b, c in combinations(range(n), 3)
                   if max(b-a, c-b, n+a-c) < half]
        for missing in range(1 << n):
            possible = all(missing & arc for arc in arcs)
            pair = any(missing & g == g for g in pairs)
            tri = any(missing & g == g for g in triples)
            assert possible == (pair or tri)
            count += 1
            both += tri and not pair
        for g in pairs + triples:
            for arc in arcs:
                assert g & arc
    assert both > 0
    return count, both


def circular():
    count = 0
    for n, top in ((2, 5), (4, 3), (6, 2)):
        size = n // 2
        gamma = F(size-1, n-1)
        tabs = []
        for dom in combinations(range(n), size):
            for image in permutations(range(n), size):
                vals = [n]*(n+1)
                for i, j in zip(dom, image):
                    vals[i] = j
                tabs.append(tuple(vals))
        for steps in range(1, top+1):
            s1 = s2 = dom2 = 0
            for seq in product(tabs, repeat=steps):
                t = list(range(n))
                for tab in seq:
                    t = [tab[i] for i in t]
                f = sum(i == j for i, j in enumerate(t))
                s1 += f
                s2 += f*(f-1)
                dom2 += (n-t.count(n))**2
                count += 1
            d = len(tabs)**steps
            assert F(s1, d) == F(1, 2**steps)
            assert F(s2, d) == (gamma/2)**steps
            assert F(dom2, d) == F(n, 2**steps)*(1+(n-1)*gamma**steps)
    return count


if __name__ == "__main__":
    print("FLT2–8", table_bounds())
    print("FLT10–12", reindex(), [shells(m, p) for m, p in ((2, 5), (3, 5), (3, 7), (4, 5))])
    print("FLT15–16", filters(), parity())
    print("FLT17–20", triples(), cover())
    print("FLT21–23", circular())
    if "--lean" in sys.argv:
        lean()
