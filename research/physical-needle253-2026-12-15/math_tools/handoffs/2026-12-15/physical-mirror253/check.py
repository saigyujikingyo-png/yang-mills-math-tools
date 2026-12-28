"""MRR exact finite checks. Only the Python standard library and cached Lean libraries."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import os
import re
import subprocess
import sys

def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    pr = subprocess.run(["elan", "run", release, "lean", "-j2",
                         "-DwarningAsError=true", str(path)],
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        text=True, env=env)
    print(pr.stdout, end="")
    pr.check_returncode()
    found = re.findall(r"'Mirror253\.(\w+)' depends on axioms: \[([^\]]+)\]", pr.stdout)
    found.extend((s, "") for s in re.findall(
        r"'Mirror253\.(\w+)' does not depend on any axioms", pr.stdout))
    assert len(found) == 28
    assert sorted(name for name, _ in found) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in found)

def corners():
    checks = exchange = 0
    for p, q in product(range(1, 6), repeat=2):
        def weight(x, y):
            return (3 + p*x[0] + q*y[0]) * (2 + q*x[-1] + p*y[-1]) * (
                (1+p*x[0]*x[1])*(2+p*x[1]*x[2])
                *(2+q*y[0]*y[1])*(1+q*y[1]*y[2]))
        arms = list(product(range(2), repeat=3))
        for a, b in product(range(3), repeat=2):
            masses = Counter()
            for x, y in product(arms, repeat=2):
                masses[x[a], y[b], x[0]^y[0], x[-1]^y[-1]] += weight(x, y)
            for u, v in product(range(2), repeat=2):
                mat = [[masses[u, v, i, j] for j in range(2)] for i in range(2)]
                assert mat[0][0]*mat[1][1] == mat[1][0]*mat[0][1]
                assert sum(mat[i][i] for i in range(2)) <= max(map(sum, mat))
                checks += 1
        for x, y, xx, yy in product(arms, repeat=4):
            if x[1] != xx[1]:
                continue
            left = weight(x, y)*weight(xx, yy)
            right = weight(x[:2]+xx[2:], y[:1]+yy[1:])*weight(
                xx[:2]+x[2:], yy[:1]+y[1:])
            assert right*(2+q*y[0]*y[1])*(2+q*yy[0]*yy[1]) == (
                left*(2+q*y[0]*yy[1])*(2+q*yy[0]*y[1]))
            exchange += 1
    return checks, exchange


def overlap():
    count = 0
    def bern(r):
        return (r, 1-r)
    for u, v, a, b in product(range(5), repeat=4):
        laws = [[bern(F(j, 4)) for j in pair] for pair in [(u, v), (a, b)]]
        weights = (bern(F(1, 3)), bern(F(1, 4)))
        true = [[sum(weights[i][j]*laws[i][j][r] for j in range(2))
                 for r in range(2)] for i in range(2)]
        omega = sum(weights[0][s]*weights[1][t]*min(laws[0][s][r], laws[1][t][r])
                    for r, s, t in product(range(2), repeat=3))
        for H in (1, 2, 4):
            pred = bern(F(1, 4))
            cap = [[sum(weights[i][j]*min(laws[i][j][r], H*pred[r]) for j in range(2))
                    for r in range(2)] for i in range(2)]
            bound = sum(cap[0][r]*cap[1][r]/pred[r] for r in range(2))
            assert sum(map(min, *cap))**2 <= bound <= H*omega
            assert (sum(map(min, *true)) <= sum(map(min, *cap)) +
                    sum(1-sum(c) for c in cap))
            count += 1
    for n in range(1, 17):
        for j in range(n+1):
            assert 2*j <= 2+j*(j-1)
    return count


def flip(v):
    b = list(v)
    for j in range(1, len(b)-1, 2):
        b[j], b[j+1] = b[j+1], b[j]
    return tuple(b)


def height(v):
    return max(((i//2)+1 for i, a in enumerate(v) if a), default=0)


def radial():
    cases = 0
    for p, m in ((2, 5), (3, 4), (5, 3)):
        for q in range(2, min(4, p)+1):
            size = [1] + [(p*p-1)*p**(2*i-2) for i in range(1, m)]
            counts = Counter()
            for v0 in product(range(p), repeat=2*(m-1)):
                v = v0+(0, 0)
                w = flip(v)
                assert flip(w) == v
                for d, f in product(range(q), repeat=2):
                    a = ((w[0]+d-f) % p,)+w[1:]
                    b = flip(a)
                    assert ((b[0]-d+f) % p,)+b[1:] == v
                    i, j = height(v), height(a)
                    if j < m:
                        counts[i, j] += 1
                    assert abs(i-j) <= 1
                    if i > 0 and v[2*i-1]:
                        assert j == i+1
                    cases += 1
            assert counts[0, 0] == q
            for i in range(m):
                assert sum(counts[i, j] for j in range(m)) <= size[i]*q*q
                if i:
                    assert (p+1)*sum(counts[i, j] for j in range(i+1)) <= size[i]*q*q
                for j in range(m):
                    assert counts[i, j] == counts[j, i]
    return cases


def delayed():
    # A specified invertible flag map sends the injected first coordinate
    # to the second coordinate of each next block before swapping.
    p, m = 7, 6
    def shear(v):
        a = list(v)
        for j in range(m):
            a[2*j+1] = (a[2*j+1]+a[2*j]) % p
        return tuple(a)
    def undo(v):
        a = list(v)
        for j in range(m):
            a[2*j+1] = (a[2*j+1]-a[2*j]) % p
        return tuple(a)
    def step(v, d, b):
        w = flip(shear(v))
        x = tuple((r+s+(d if i == 0 else 0)) % p for i, (r, s) in enumerate(zip(w, b)))
        pb = flip(b)
        back = tuple((r-s-(d if i == 0 else 0)) % p
                     for i, (r, s) in enumerate(zip(flip(x), pb)))
        assert undo(back) == v
        return x
    checks = 0
    for a in range(p):
        start = tuple((a+i) % p for i in range(2*m))
        masks = set()
        outputs = {}
        for ids in product(range(3), repeat=m-1):
            v = start
            tops = []
            for j, d in enumerate(ids):
                b = tuple((2*j+3*i) % p for i in range(2*m))
                v = step(v, d, b)
                tops.append(v[-2:])
                checks += 1
            masks.add(tuple(tops))
            assert v not in outputs
            outputs[v] = ids
        assert len(masks) == 1
    return checks


def masks():
    cases = 0
    for n in range(1, 5):
        tables = list(product(range(3), repeat=n))
        for a, b in product(range(3), repeat=2):
            den = 3**(2*n)
            sums = [0, 0]
            for x, y in product(tables, repeat=2):
                count = sum(1 for i in range(n) if x[i] == a and y[i] == b)
                sums[0] += 9*count
                sums[1] += (9*count-n)**2
                cases += 1
            assert sums[0] == n*den and sums[1] == 8*n*den
    for z, t, s in product(range(3), repeat=3):
        a, b = Counter(), Counter()
        for l in range(3):
            r, u = (z+l) % 3, (t+l) % 3
            a[r] += 1
            b[u] += 1
            assert (u-r) % 3 == (t-z) % 3
            assert ((r+s) - (z+s)) % 3 == l
            assert (-r-l*(-1)) % 3 == -z % 3
        assert list(a.values()) == [1]*3 and list(b.values()) == [1]*3
    return cases


def geometry():
    hidden = visible = splits = 0
    for k in range(2, 6):
        h, n = 2*k, 4*k
        all_edges = (1 << n)-1
        def pref(a, sign, length):
            return sum(1 << ((a+j if sign == 1 else a-1-j) % n)
                       for j in range(length))
        terms = [(pref(a, s, h+1-j), pref(a, -s, j))
                 for a, s, j in product((0, h), (-1, 1), range(1, k+1))]
        for p, q in terms:
            assert p & q == 0 and (p|q).bit_count() == h+1
        # Every mask missing at least one edge from every length-h interval.
        long = [pref(a, 1, h) for a in range(n)]
        for bits in range(1 << n):
            if any(bits & r == r for r in long):
                continue
            assert not any(bits & (p|q) == p|q for p, q in terms)
            hidden += 1
        for i in range(n):
            for length in range(h+1, n+1):
                bits = pref(i, 1, length)
                assert any(bits & (p|q) == p|q for p, q in terms)
                visible += 1
        for i in range(1, h-1):
            for j in range(i+1, h):
                hole = pref(i, 1, j-i)
                other = hole << h
                public = all_edges ^ (hole|other)
                assert not any(public & (p|q) == p|q for p, q in terms)
                for private in (hole, other):
                    # Upper/lower table outside both gaps; the two walls
                    # bring back the remaining parts of a long vector.
                    assert any(((public|private) & p) == p and (public & q) == q
                               for p, q in terms)
                splits += 1
    return hidden, visible, splits


def reflection():
    # A positive conditional Gram on a three-position toy x-circle.
    # Keep the y-normalization supplied by the original two arms.
    alphabet = list(product(range(3), repeat=2))
    arms = list(product(range(3), repeat=3))
    tests = [(1, -1, 0), (1, 0, 1), (1, -1, 1), (0, 0, 1)]
    count = 0
    for y in alphabet:
        def weight(a):
            return (1+(a[0] == y[0]))*(1+(a[1] == y[1]))*(1+(a[2] == a[0]))
        z = sum(weight(a) for a in arms)
        for v in tests:
            f = {a: sum(v[j]*a[j] for j in range(3)) for a in arms}
            raw = sum(weight(a)*weight(b)*f[a]*f[b] for a, b in product(arms, repeat=2))
            assert raw == sum(weight(a)*f[a] for a in arms)**2
            assert F(raw, z*z) == F(sum(weight(a)*f[a] for a in arms), z)**2
            count += 1

    for length in range(2, 8):
        closed = [s for s in product((-1, 0, 1), repeat=length) if sum(s) % 3 == 0]
        assert Counter(s[0] for s in closed) == Counter({i: 3**(length-2) for i in (-1, 0, 1)})
        assert sum(-s[0]**2 for s in closed) == -2*3**(length-2)
        count += 1
    return count


if __name__ == "__main__":
    print("MRR1–7", corners(), overlap())
    print("MRR8–14", radial(), delayed())
    print("MRR15–18", reflection(), masks(), geometry())
    if "--lean" in sys.argv:
        lean()

