"""Offline rational and finite checks for the round 94 cold-end reduction."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import re


def ten_boxes():
    weights = Counter()
    for axes, a in zip(("201", "111", "021", "003"), (49, 84, 134, 1)):
        for j, b in enumerate((7, -8, 1)):
            key = "".join(str(int(u) + (i == j)) for i, u in enumerate(axes))
            weights[key] += a * b
    assert weights == {"301": 343, "211": 196, "202": 49, "121": 266, "112": 84,
                       "031": -1072, "022": 134, "103": 7, "013": -8, "004": 1}
    w = Counter()
    norm = 0
    for key, a in weights.items():
        i, j, k = map(int, key)
        w[j + 2*k] += a
        norm += abs(a) * 7**(j + 2*k)
    assert sum(w.values()) == sum(a * 7**j for j, a in w.items()) == 0
    assert 12 * norm * 432 == 1296 * 11712 * 16807
    assert 11712 < 65536 and 11 * 65536 * 49 > 20000 * 3 * 22**2
    knots = [sum(a * max(F(1), F(7**i, 7**j)) for i, a in w.items()) for j in range(2, 9)]
    slopes = [sum(a * 7**i for i, a in w.items() if i > j) for j in range(2, 9)]
    assert knots == [0, 294, 504, 804, 0, 6, 0]
    assert slopes == [-16807, -84035, -840350, 15764966, -823543, 5764801, 0]
    print("RAW weights 10, total and volume 0, PROFILE knots", [int(x) for x in knots])
    print("PROFILE slopes", slopes, "derivative threshold 11712")


def rank(edges):
    components = {}
    answer = 0
    for x, y in edges:
        a, b = components.setdefault(x, x), components.setdefault(y, y)
        if a != b:
            answer += 1
            components = {z: a if r == b else r for z, r in components.items()}
    return answer


def flags():
    complete = list(combinations(range(4), 2))
    lows = [min(rank(sub) for sub in combinations(complete, j)) for j in range(7)]
    assert lows == [0, 1, 2, 2, 3, 3, 3]
    assert min(F(lows[j]) - j*F(21, 40) for j in range(1, 6)) >= F(1, 4)
    for d in product(range(3), repeat=4):
        vertices = [(i, e) for i in range(4) for e in range(d[i])]
        graph = [(a, b) for a, b in combinations(vertices, 2) if a[0] != b[0]]
        assert rank(graph) == (sum(d)-1 if sum(bool(x) for x in d) >= 2 else 0)
    for n in (4, 8):
        full, chosen, private = defaultdict(list), defaultdict(list), Counter()
        for x in product(range(n), repeat=4):
            for i, j in complete:
                base, edges = list(x), []
                for u in (i, j):
                    sign = -1 if (x[u] - (u == 0)) % n == n-1 else 1
                    base[u] = (x[u] + (sign < 0)) % n
                    edges.append((u, sign))
                full[tuple(base)].append(edges)
                if (i, j) == (0, 1) and all(t % 4 in (0, 3) for t in x[:2]) and x[2] % 2 and x[3] % 2:
                    chosen[tuple(base)].append(edges)
                    private[((x[0] + (x[0] % 4 == 0)) % n, *x[1:])] += 1
        assert len(private) == n**4//16 and max(private.values()) == 1
        assert sum(map(rank, full.values())) == 3*n**4-3
        assert all(rank(e) == len(e) for e in chosen.values())
        for f, k in ((2, 3), (6, 5)):
            v = n**4
            assert k**3*f * F(f)**(-3*v-1) * k**(3*v-3) == F(k, f)**(3*v)
    print("FLAGS 81 degrees, 64 subgraphs, FOREST/WARD/LIFT tori 4^4 and 8^4")


def clock_and_charge():
    for a in range(6, 21):
        valid = sum(j >= 6 and p >= 2 for d, j, p in product(range(a+1), repeat=3))
        assert valid == (a+1)*(a-5)*(a-1)
    count = Counter()
    for order in permutations(range(4)):
        for s in product((-1, 1), repeat=4):
            for i, j in combinations(range(4), 2):
                u, v = sorted((order[i], order[j]))
                count[u, v, s[u], s[v]] += 1
    assert len(count) == 24 and set(count.values()) == {96}
    print("JET valid triples A=6..20, 384 signed frames, each face corner share 1/4")


def gegenbauer():
    for m, x in product((8, 18, 32), (F(-2, 3), F(0), F(4, 5), F(5, 4))):
        z = [F(1), x]
        for k in range(1, 20):
            z.append(((2*k+m-2)*x*z[-1] - k*z[-2]) / (k+m-2))
        p = [F(1)]
        for j in range(20):
            assert min(p) >= 0 and sum(p) == 1 and sum(a*b for a, b in zip(p, z)) == x**j
            nxt = [F(0)] * (len(p)+1)
            for k, a in enumerate(p):
                step = F(k, 2*k+m-2)
                nxt[k+1] += a * (1-step)
                if k:
                    nxt[k-1] += a * step
            p = nxt
    print("FINITE 240 exact Gegenbauer expansions, degrees 0..19")


def hermite():
    # Physicists' Hermite polynomials, squared norms 2^j j! in exp(-x^2)/sqrt(pi).
    h = [[1], [0, 2]]
    for j in range(1, 16):
        h.append([2*x - 2*j*y for x, y in zip([0]+h[-1], h[-2]+[0, 0])])
    def moment(j):
        return F(0) if j % 2 else F(factorial(j), 4**(j//2)*factorial(j//2))
    for i, j in product(range(len(h)), repeat=2):
        inner = sum(a*b*moment(s+t) for s, a in enumerate(h[i]) for t, b in enumerate(h[j]))
        assert inner == (2**i*factorial(i) if i == j else 0)
    print("MOMENTS Hermite Gram 17 x 17, normalized diagonal 1")


def electric():
    # A single spatial loop with its Gauss average, S3 in the standard representation.
    group = list(permutations(range(3)))
    def mul(g, h):
        return tuple(g[j] for j in h)
    def inv(g):
        return tuple(g.index(i) for i in range(3))
    def kind(g):
        return {3: 0, 1: 1, 0: 2}[sum(i == a for i, a in enumerate(g))]
    def loop(g, h, y):
        return kind(mul(mul(g, y), inv(mul(y, h))))
    action = [0, 1, F(3, 2)]
    wilson = [F(1), F(1, 4), F(1, 8)]
    def avg(a):
        return sum(a[k]*n for k, n in enumerate((1, 3, 2))) / 6
    z = avg(wilson)
    w = [x/z for x in wilson]
    center = avg([a*x for a, x in zip(action, w)])
    d = [x*(center-a) for a, x in zip(action, w)]
    def kernel(v):
        return [[sum(v[loop(g, h, y)] for y in group)/36 for h in group] for g in group]
    def times(a, b):
        return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]
    def trace(a):
        return sum(r[i] for i, r in enumerate(a))
    chars = [(1, 1, 1), (1, -1, 1), (1, 0, F(-1, 2))]
    def spec(v):
        return [avg([a*x for a, x in zip(ch, v)]) for ch in chars]
    r, dr = spec(w), spec(d)
    assert r[0] == 1 and min(r) > 0 and min(dr) == 0
    t = kernel(w)
    t3 = times(times(t, t), t)
    for v in (w, d, [F(1)]*3):
        assert trace(times(kernel(v), t3)) == sum(a*b**3 for a, b in zip(spec(v), r))
    print("DELETION S3 Gauss trace, deletion and derivative exact", str(trace(times(t, t3))))


def curvature():
    def times(a, b):
        w, x, y, z = a
        p, q, r, s = b
        return (w*p - x*q - y*r - z*s, w*q+x*p+y*s-z*r,
                w*r-x*s+y*p+z*q, w*s+x*r-y*q+z*p)
    def inv(a):
        return (a[0], *(-x for x in a[1:]))
    for t in (F(1, 3), F(1, 10), F(1, 100)):
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        for u in (F(0), F(1, 20), F(1, 200)):
            p, q = (1-u*u)/(1+u*u), 2*u/(1+u*u)
            x = (c*p-s*q, s*p+c*q, 0, 0)
            y = (c*p+s*q, 0, s*p-c*q, 0)
            comm = times(times(x, y), inv(times(y, x)))
            assert 1-comm[0] == 2*(s*s-q*q)**2
    print("CURVE 9 rational SU(2) commutators, action 2(sin^2(a)-sin^2(h))^2")


def local_links():
    root = Path(__file__).resolve().parent
    for file in root.glob("*.md"):
        for ref in re.findall(r'\]\(([A-Z][A-Z0-9_]*\.md)\)', file.read_text(encoding="utf-8")):
            assert (root / ref).is_file(), (file.name, ref)
    print("Local Markdown cross-references OK")


if __name__ == "__main__":
    ten_boxes()
    flags()
    clock_and_charge()
    gegenbauer()
    hermite()
    electric()
    curvature()
    local_links()
    print("Finite checks only. No cold bound, continuum proof or spectral gap certified.")
