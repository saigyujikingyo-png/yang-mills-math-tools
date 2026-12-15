"""Finite checks for CR1–71. Run with python3 -I -B check.py."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, comb, exp, isclose, log, pi, tanh
from pathlib import Path
from random import Random
import re

rng = Random(1253107)


def close(x, y, tol=2e-10):
    if not isclose(x, y, abs_tol=tol, rel_tol=tol):
        raise AssertionError((x, y))


def normalize(weights):
    mass = sum(weights.values())
    return {k: F(w, mass) for k, w in weights.items()}


def transpose(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
            for row in a]


def transfer():
    kernel = [[7, 1, 2], [1, 5, 1], [2, 1, 8]]
    powers = [[[int(i == j) for i in range(3)] for j in range(3)]]
    for _ in range(12):
        powers.append(mm(powers[-1], kernel))
    cases = 0
    for d in range(5, 11):
        z = sum(powers[d][i][i] for i in range(3))
        means = {}
        for l in range(1, d):
            q = {(i, j): F(powers[l][i][j]*powers[d-l][j][i], z)
                 for i, j in product(range(3), repeat=2)}
            assert sum(q.values()) == 1
            means[l] = sum(float(w)*log(powers[l][i][j])
                           for (i, j), w in q.items())
        for a, g1, b in product(range(1, d), repeat=3):
            g2 = d-a-g1-b
            if g2 < 1:
                continue
            p = {(i, j, k, l): F(powers[a][i][j]*powers[g1][j][k] *
                                 powers[b][k][l]*powers[g2][l][i], z)
                 for i, j, k, l in product(range(3), repeat=4)}
            assert sum(p.values()) == 1
            px, py = defaultdict(F), defaultdict(F)
            for (i, j, k, l), w in p.items():
                px[i, j] += w
                py[k, l] += w
            mi = sum(float(w)*log(w/(px[i, j]*py[k, l]))
                     for (i, j, k, l), w in p.items())
            close(mi, log(z)+means[g1]+means[g2]-means[d-a]-means[d-b])
            cases += 1
    print("CR11   transfer identity", cases)


def mask(indices):
    return sum(1 << i for i in indices)


def posterior():
    # Twelve observed bits, with an everywhere positive integer weight.
    weights = [rng.randrange(1, 100) for _ in range(1 << 12)]

    @lru_cache(None)
    def counts(s):
        out = defaultdict(int)
        for b, w in enumerate(weights):
            out[b & s] += w
        return out

    def ratio(b, x, y, z):
        assert not (x & y or x & z or y & z)
        def n(s):
            return counts(s)[b & s]
        return F(n(x|y|z)*n(z), n(x|z)*n(y|z))

    @lru_cache(None)
    def ent(s):
        n = counts(s)
        mass = sum(n.values())
        return sum(w*log(mass/w) for w in n.values())/mass

    def mi(x, y, z=0):
        return ent(x|z)+ent(y|z)-ent(z)-ent(x|y|z)

    def split(b, us, vs, z):
        total, pfx = F(1), 0
        for e in us:
            pfy = 0
            for f in vs:
                total *= ratio(b, 1 << e, 1 << f, z|pfx|pfy)
                pfy |= 1 << f
            pfx |= 1 << e
        return total

    h0, a0 = mask([0]), mask([1])
    x, y, g, r = mask([2, 3]), mask([4, 5]), mask([6, 7, 8, 9]), mask([10])
    j, a, full = h0|x, a0|y, r|g
    for b in range(len(weights)):
        left = (ratio(b, j, a, full)*ratio(b, h0, a0, r) /
                (ratio(b, h0, a0, full)*ratio(b, j, a, r)))
        pos1 = ratio(b, y, g, h0|a0|r)
        pos2 = ratio(b, x, g, h0|a|r)
        right = pos1*pos2/(ratio(b, y, g, a0|r)*ratio(b, x, g, h0|r))
        assert left == right
        assert pos1 == split(b, [4, 5], [6, 7, 8, 9], h0|a0|r)
        assert pos2 == split(b, [3, 2], [8, 6, 7, 9], h0|a|r)
        assert ratio(b, j, g, a|r) == (
            ratio(b, j, a, full)*ratio(b, j, g, r)/ratio(b, j, a, r))
    # Conditional total correlation identity underlying CR31.
    t = 1 << 11
    cells = [x, y, a0, h0]
    tc = sum(ent(z|t)-ent(t) for z in cells)-ent(sum(cells)|t)+ent(t)
    assert sum(mi(z, g, t) for z in cells) <= ent(g)+tc+1e-10

    def bernoulli_mix(s, exclude):
        free = s ^ exclude
        n = free.bit_count()
        c = free
        while True:
            # Integral of r^k (1-r)^(n-k) over the unit interval.
            yield c, F(1, (n+1)*comb(n, c.bit_count()))
            if not c:
                break
            c = (c-1) & free

    avg = 0.
    for e in [1 << i for i in (2, 3)]:
        for f in [1 << i for i in (6, 7, 8, 9)]:
            for s, p in bernoulli_mix(x, e):
                for u, q in bernoulli_mix(g, f):
                    avg += float(p*q)*mi(e, f, r|s|u)
    close(avg, mi(x, g, r))
    print("CR16,31,36,38,65   positive posterior tables", len(weights))


def replay():
    messages = {}
    states = list(product(range(2), repeat=4))
    p = normalize({s: rng.randrange(1, 70) for s in states})

    def speaker(history):
        if len(history) == 0:
            return 0
        if len(history) == 1:
            return 2 if history[0] else 3
        if len(history) == 2:
            return 1
        if len(history) == 3 and history[-1]:
            return 3 if history[0] else 2
        return None

    for s in states:
        prefix = ()
        while (who := speaker(prefix)) is not None:
            prefix += (s[who] ^ (sum(prefix) % 2),)
        messages[s] = prefix
    weights = defaultdict(F)
    for s, w in messages.items():
        for j in range(len(w)+1):
            weights[w[:j]] += p[s]
    cases = 0
    for i, j in product(range(2), range(2, 4)):
        replay_mass = defaultdict(dict)
        for s, w in messages.items():
            known = tuple(v for k, v in enumerate(s) if k not in (i, j))
            charged, free = F(1), F(1)
            for l in range(len(w)):
                ratio = weights[w[:l+1]]/weights[w[:l]]
                if speaker(w[:l]) in (i, j):
                    charged *= ratio
                else:
                    free *= ratio
            assert charged*free == weights[w]
            replay_mass[known][w] = charged
        for choices in replay_mass.values():
            assert sum(choices.values()) <= 1
            for n in (2, 3, 5, 8):
                assert sum(v >= F(1, n) for v in choices.values()) <= n
            cases += 1
    print("CR19–22   correlated inputs, adaptive speaker replay", cases)


def swap():
    for _ in range(22):
        p = normalize({(x, y): rng.randrange(1, 160)
                       for x, y in product(range(4), range(3))})
        px, py = defaultdict(F), defaultdict(F)
        for (x, y), mass in p.items():
            px[x] += mass
            py[y] += mass
        direct = backward = average = sym = second = 0.
        for (x, y), mass in p.items():
            q = px[x]*py[y]
            direct += float(mass)*log(mass/q)
            backward += float(q)*log(q/mass)
            projected = F()
            for (u, v), other in p.items():
                r = mass*other/(p[x, v]*p[u, y])
                projected += other/r
                z = log(r)
                w = float(mass*other)
                average += z*w
                sym += z*tanh(z/2)*w
                second += z*z*w
            assert projected == q/mass
        close(average, 2*(direct+backward))
        close(sym, average)
        assert 4*direct <= second+1e-12
    for n in (24, 100, 1500):
        for b in (1., 1.2, 2., 10.):
            vals = [b*rng.uniform(-3, 9) for _ in range(n-1)]
            vals += [3*b*n-sum(vals)]
            weights = [max(s-2*b, 0.) for s in vals]
            assert sum(weights) >= n*b-1e-9
            loss = sum(w*exp(b-s) for w, s in zip(weights, vals) if w > 0)
            assert loss / sum(weights) <= exp(-b-1)/b+1e-10
    print("CR43,44,63   swap symmetry and selection weights")


def thermal():
    # Two binary staple variables and their two independent heat baths.
    def chi_squared(dist):
        px, py = defaultdict(F), defaultdict(F)
        for (x, y), p in dist.items():
            px[x] += p
            py[y] += p
        value = sum((p-px[x]*py[y])**2/(px[x]*py[y])
                    for (x, y), p in dist.items())
        return value, px, py

    for _ in range(40):
        p = normalize({(x, y): rng.randrange(1, 70)
                       for x, y in product(range(2), repeat=2)})
        a = [normalize({u: rng.randrange(1, 15) for u in range(3)})
             for _ in range(2)]
        b = [normalize({v: rng.randrange(1, 15) for v in range(4)})
             for _ in range(2)]
        out = {(u, v): sum(p[x, y]*a[x][u]*b[y][v] for x, y in p)
               for u, v in product(range(3), range(4))}
        corr2, px, py = chi_squared(p)
        chi, pu, pv = chi_squared(out)
        covariance = F()
        for u, v in out:
            cov = sum((a[x][u]-pu[u])*(b[y][v]-pv[v])*w
                      for (x, y), w in p.items())
            covariance += cov**2/(pu[u]*pv[v])
        assert covariance == chi
        hs_a = sum(px[x]*(a[x][u]-pu[u])**2/pu[u]
                   for x, u in product(px, pu))
        hs_b = sum(py[y]*(b[y][v]-pv[v])**2/pv[v]
                   for y, v in product(py, pv))
        assert chi == corr2*hs_a*hs_b <= corr2*min(hs_a, hs_b)
    # The S^3 Haar partition function is 2 I_1(r)/r. Evaluate it via
    # its convergent series, independently of the cap lower bound.
    c = 3*pi**3*exp(0.5)/8
    for r in (0., .1, 1., 2., 5., 12., 25., 64., 128., 256.):
        total = term = 1.
        for n in range(1, 401):
            term *= r*r/(4*n*(n+1))
            total += term
        assert 1 <= exp(r)/total <= c*(1+r)**1.5
    print("CR59–62   two conditional heat baths and SU(2) cap")


def flat_model():
    # Linear observations of independent bits. Entropies are binary ranks.
    side = 20
    def field(t, x):
        return 1 << ((t % side)*side+(x % side))
    tmark, xmark = 1 << (side**2), 1 << (side**2+1)
    def row(t, x):
        return (field(t, x)^field(t, x+1)
                ^ (tmark if (x+1) % side == 0 else 0))
    def column(t, x):
        return (field(t, x)^field(t+1, x)
                ^ (xmark if (t+1) % side == 0 else 0))
    def rank(vs):
        pivots = {}
        for y in vs:
            while y:
                k = y.bit_length()
                if k not in pivots:
                    pivots[k] = y
                    break
                y ^= pivots[k]
        return len(pivots)
    def mi(x, y, z=None):
        z = z or set()
        return rank(x|z)+rank(y|z)-rank(z)-rank(x|y|z)

    d = side//2
    for t in range(side):
        assert mi({tmark}, {row(t, x) for x in range(side)}) == 1
        assert mi({xmark}, {column(x, t) for x in range(side)}) == 1
    def arm(t):
        return {row(t, x) for x in range(d)}
    def inside(t):
        return {row(t, x) for x in range(1, d-1)}
    A, J = arm(0)|arm(d), arm(d//2)
    A0, J0 = inside(0)|inside(d), inside(d//2)
    F0 = {column(t, x) for t in range(d) for x in (0, d)}
    full = {column(t, x) for t in range(side) for x in (0, d)}
    assert mi(J, A, F0) == 1
    assert mi(J0, A0, F0) == mi(J0, A0, full) == 0
    assert mi({xmark, tmark}, A|F0|J) == 0
    trials = 0
    for i, j in product(range(d//2), range(d//2, d)):
        G = {column(t, x) for t, x in product((i, j), (0, d))}
        R = F0-G
        assert mi(J, A, R) == mi(J0, A0, R) == 0
        assert mi(J, G, A|R) == 1 and mi(A, G, J|R) == 2
        assert mi(J, G, R) == 0 and mi(A, G, R) == 1
        x, y = J-J0, A-A0
        left = mi(J, A, F0)-mi(J0, A0, F0)-mi(J, A, R)+mi(J0, A0, R)
        right = (mi(y, G, J0|A0|R)-mi(y, G, A0|R)
                 +mi(x, G, J0|A|R)-mi(x, G, J0|R))
        assert left == right == 1
        trials += 1
    print("CR36,66   finite flat field, gap pairs", trials)


def truncation():
    # Dimension on S^3 and the uniform L^2 tail after the extra inverse
    # square root of a one-edge marginal. Work in logs to avoid underflow.
    cases = 0
    for b in (0., .05, .5, 1., 3., 12., 50., 1e3, 1e6):
        for ld in (.01, .2, 1., 4., 30., 710., 1e5):
            d = ceil(64*(1+b+ld))
            dim = comb(d+3, 3)+comb(d+2, 3)
            assert dim == (d+1)*(d+2)*(2*d+3)//6
            if b > 0:
                bound = 12*b+(d+1)*(1+log(6*b)-log(d+1))
                assert bound <= -8*ld
            cases += 1
    # Nontrivial integral powers. The conditional means have dimension
    # two after centering. An independent copy on the same side gives
    # V_e and V_f, and the opposite-side copy gives R_ef.
    both = normalize({(a, b): rng.randrange(1, 50)
                      for a, b in product(range(3), repeat=2)})
    laws = [[normalize({v: rng.randrange(1, 40) for v in (-1, 0, 1)})
             for _ in range(3)] for _ in range(2)]

    def moment(i, a, n):
        return sum(p*v**n for v, p in laws[i][a].items())

    for i, j in ((0, 0), (1, 1), (0, 1)):
        for k, l in product((1, 2, 3), repeat=2):
            left = sum(w*moment(i, key[i], k) for key, w in both.items())
            right = sum(w*moment(j, key[j], l) for key, w in both.items())
            product_ij = sum(w*moment(i, key[i], k)*moment(j, key[j], l)
                             for key, w in both.items())
            actual = sum(w*px*py*(x**k-left)*(y**l-right)
                         for key, w in both.items()
                         for x, px in laws[i][key[i]].items()
                         for y, py in laws[j][key[j]].items())
            assert product_ij-left*right == actual
    print("CR67–71   polynomial tail and independent one-link copies", cases)


def page():
    path = Path(__file__).with_name("README.md")
    doc = path.read_text(encoding="utf-8")
    tags = [int(n) for n in re.findall(r"\\tag\{CR(\d+)\}", doc)]
    assert tags == list(range(1, 72)), tags
    for name in re.findall(r"\]\(([^)]+)\)", doc):
        assert (path.parent / name.split("#", 1)[0]).is_file(), name
    assert doc.count(r"\(") == doc.count(r"\)")
    displays = doc.replace("\\\\", "")
    assert displays.count(r"\[") == displays.count(r"\]")
    assert all(c.isprintable() or c in "\t\n\u3000" for c in doc)
    print("README   CR1–71, links and mathematical delimiters")


if __name__ == "__main__":
    page()
    transfer()
    posterior()
    replay()
    swap()
    thermal()
    flat_model()
    truncation()
    print("All finite checks passed")
