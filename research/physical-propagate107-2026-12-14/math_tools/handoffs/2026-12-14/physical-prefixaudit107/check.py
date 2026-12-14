"""Exact, offline checks for the prefix audit. Only the Python standard library."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import prod


def spectral_checks():
    count = 0
    exponents = (2, 3, 4, 5, 8, 16, 32)
    for tail in combinations_with_replacement(range(1, 6), 3):
        # x = exp(-w/4), including possible additional zero energies.
        x = [F(i, 5) for i in (5, *tail)]

        @lru_cache(maxsize=None)
        def heat(t):
            assert 4 * t == int(4 * t)
            return sum(y ** int(4 * t) for y in x)

        def rank(t):
            return heat(t) ** 2 / heat(2 * t)

        def exp2j(t):
            return heat(1) * heat(t) / heat(F(1 + t, 2)) ** 2

        weights = [y**4 / heat(1) for y in x]
        X = rank(1)
        assert X * weights[0] >= 1
        coeff, loss = {}, {}
        for t in exponents:
            coeff[t] = c = heat(F(1 + t, 2)) / heat(t)
            loss[t] = L = X * (1 - 1 / exp2j(t))
            assert L == X * sum(p * (1 - c*y**(2*(t-1)))**2
                                for p, y in zip(weights, x))
            assert 1 <= c and (c-1)**2 <= L
            b2 = heat(1) / heat(t)
            # exp(2 J_t) <= b^2, (b-1)^2 <= 2 L_t without a square root.
            assert 1 <= exp2j(t) <= b2
            assert max(0, b2 + 1 - 2 * L)**2 <= 4*b2
        for p, t in product(exponents, repeat=2):
            a = F(t - 1, p - 1)
            d = a.denominator
            assert loss[t]**d <= ((max(1, a)**2 * loss[p])**d *
                                  coeff[p] ** (2 * max(0, a.numerator - d)))
        for q in (F(3, 2), 2, 4, 8, 16):
            assert exp2j(min(2, q))**2 <= X / rank(q) <= exp2j(2*q)**3
        assert X / rank(2) <= exp2j(32)**2
        r = sum(p**2 for p in weights)
        s = sum(p**3 for p in weights)
        Q = (s - r**2) / r**3
        assert Q == sum(p * (p-r)**2 for p in weights) / r**3
        assert Q == X * (exp2j(3) - 1) == loss[3] * exp2j(3)
        assert loss[2] <= loss[3] <= X - rank(2)
        count += 1
    print("finite spectra", count, "ordered time comparisons", len(exponents)**2 * count)


def coarse_matrix_checks():
    def multiply(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
                for row in a]

    def norm2(a):
        return sum(x*x for row in a for x in row)

    a = [[F(1, 7), F(4, 7)], [F(4, 7), F(4, 7)]]
    assert norm2(a) == 1 and a[0][0]*a[1][1] < a[0][1]**2
    a2 = multiply(a, a)
    a3 = multiply(a2, a)
    r, s = norm2(a2), norm2(a3)
    residual = [[x - r*y for x, y in zip(row3, row1)]
                for row3, row1 in zip(a3, a)]
    assert norm2(residual) == s - r**2 > 0
    for j, k in product(range(1, 10), repeat=2):
        r_min, r_max = r - F(j, 100), r + F(j, 100)
        s_min, s_max = s - F(k, 100), s + F(k, 100)
        lo = max(0, s_min - r_max**2)/r_max**3
        hi = max(0, s_max - r_min**2)/r_min**3
        assert r_min > 0 and lo <= (s - r**2)/r**3 <= hi
    for p, expected in [([F(1, 2)]*2, 0), ([F(2, 3), F(1, 6), F(1, 6)], F(4, 9))]:
        assert sum(p) == 1 and sum(y**2 for y in p) == F(1, 2)
        assert (sum(y**3 for y in p)-F(1, 4))*8 == expected
    print("indefinite coarse matrix, 81 interval pairs and equal-purity control OK")


def compare_pair(a, x):
    q = x // a
    assert a*q == x and q % 4 == 0
    # Half shift. The other spatial generator is twice the closure minus (0,x).
    assert (2*a, 2*(x//2) - x) == (2*a, 0)
    # In the two diagonal bases, clear the second column via the first.
    assert (x-(q//2)*2*a, x) == (0, x)
    assert (x//2-(q//4)*2*a, x//2+(q//4)*2*a) == (0, x)
    assert 2*a*(x//2) == a*x


def shape_and_slope_checks():
    for c in (16, 32):
        compare_pair(8, 2*c)
        compare_pair(2, c)

        def curr(t):
            return sorted((t, 2, 4, c))

        def nxt(s):
            return sorted((2*s, 4, 8, 2*c))

        def middle(s):
            return sorted((2*s, 4, 16, c))

        def terminal(t):
            return sorted((4, c//2, t, 4))

        assert nxt(4) == sorted((8, 2*c, 8, 4))
        assert middle(1) == curr(16)
        assert terminal(32) == (nxt(2) if c == 16 else middle(2))
        for j in range(17):
            s = 1 + F(j, 16)
            assert prod(nxt(s)) == prod(middle(s)) == prod(curr(16*s))
            weight = 28 / (32 - s)
            assert weight*s + (1-weight)*32 == 4 and F(28, 31) <= weight < 1
        assert F(16, 31) + 32*F(15, 31) == 16
        assert prod(terminal(32)) == prod(curr(32))
    for c in (4, 8, 16, 32):
        zeta = F(1, 4) + F(1, 16) + F(1, c*c)
        assert zeta <= F(3, 8) and 1/zeta - F(3, 2) >= F(7, 6)
        assert 1 - F(1, 4) - F(4, c*c) >= F(1, 2)
        assert F(16 * 4 * c, 8 * c) == 8
    compare_pair(2, 8)
    compare_pair(2, 32)
    compare_pair(4, 16)
    # Common V(v) = Z(v;4,4,8). Geometries 123 and 122 have different slopes.
    def v_box(v):
        return sorted((v, 4, 4, 8))

    assert sorted((16, 2, 4, 8)) == sorted((2, 4, 8, 16))
    assert F(2, 3)*8 + F(1, 3)*32 == 16
    assert v_box(2) == sorted((4, 2, 4, 8))
    assert v_box(4) == sorted((8, 4, 4, 4))
    assert v_box(16) == sorted((4, 4, 8, 16))
    assert 7*4 - 6*2 == 16 and 7-6 == 1
    for v in (4, 5, 6):
        assert 2*v*4*2*4 == v*8*2*4
        assert F(2*v-1, 3) <= F(11, 3) < 4 and F(7, 3) < v
    assert 5 + 3 == 8 and 2*8 == 16
    assert sorted((8, 8, 2, 4)) == sorted((2, 4, 8, 8))
    assert v_box(2) == sorted((8, 2, 4, 4))
    assert v_box(8) == sorted((4, 4, 8, 8))
    assert 3*4 - 2*2 == 8 and 3-2 == 1
    delta = F(1, 256)
    assert 2/(1 + 2*delta) > 1 and 2*64*delta == F(1, 2)
    print("four half-shift geometries, spectator weights and pressure constants OK")

def shape_closure(seed, with_v=False):
    def key(edges):
        return tuple(v - min(edges) for v in sorted(edges))

    labels = range(6)
    targets = {key(e) for e in combinations_with_replacement(labels, 4)}
    assert len(targets) == 56
    upper = {key((*seed, j)) for j in labels}
    if with_v:
        assert seed == (1, 2, 2)
        upper.add(key((2, 2, 2, 3)))
    lower = set(upper)
    history = []
    # Read only the previous round when computing the next one.
    while True:
        history.append((len(upper), len(lower)))
        up, lo = set(upper), set(lower)
        for edge in combinations_with_replacement(labels, 3):
            for j in range(4):
                a, b, c = (key((*edge, j+k)) for k in range(3))
                if {a, c} <= upper:
                    up.add(b)
                if b in lower and a in upper:
                    lo.add(c)
                if b in lower and c in upper:
                    lo.add(a)
                if j < 3 and {a, b, c} <= upper & lower:
                    d = key((*edge, j+3))
                    up.add(d)
                    lo.add(d)
        for edge in combinations_with_replacement(labels, 2):
            for j in range(4):
                a, b = key((*edge, j, j+2)), key((*edge, j+1, j+1))
                if a in upper:
                    up.add(b)
                if b in lower:
                    lo.add(a)
        if up == upper and lo == lower:
            break
        upper, lower = up, lo
    if seed == (1, 2, 2) and not with_v:
        assert upper != targets and lower != targets
    else:
        assert upper == lower == targets
    print("synchronous shape closure", seed, "+V(4)" if with_v else "", history)


def prefix_checks():
    # 2/3 < log(2) <= 2/3 + 1/36 by the odd atanh series.
    lo, hi = F(2, 3), F(2, 3) + F(1, 36)
    heights = tuple(F(i, 4) for i in (0, 5, 6, 10, 27))
    count = 0
    for row in product(heights, repeat=5):
        # Heights are 2 D log U_i. No value on this grid straddles 2 log 2.
        radius = [max(h - abs(i-j) for i, h in enumerate(row)) for j in range(len(row))]
        assert all(x <= 2*lo or x > 2*hi for x in radius)
        assert all(abs(x-y) <= 1 for x, y in zip(radius, radius[1:]))
        covered = {j for j, x in enumerate(radius) if x > 2*hi}
        actual = {j for i, h in enumerate(row) if h > 2*hi
                  for j in range(len(row)) if abs(i-j) < h - 2*hi}
        assert covered == actual and len(covered) <= (2+1/(2*hi))*sum(row)
        count += 1
    # e^(1/2) < 1 + 1/2 + (1/8)/(1-1/4), by a geometric series.
    rho = F(19, 20)
    assert 2*rho**3 == F(6859, 4000) > 1 + F(1, 2) + F(1, 8)/(1-F(1, 4))
    assert 1 + F(1, 2*4*lo) <= 2
    assert F(2, 16) == F(1, 8)
    assert F(1, 2) * (1-F(3, 100)) - F(11, 2048) > rho/2
    print("prefix envelopes", count, "and launch margins OK")


if __name__ == "__main__":
    spectral_checks()
    coarse_matrix_checks()
    shape_and_slope_checks()
    for shape in ((2, 3, 5), (1, 2, 5), (1, 2, 4), (1, 2, 3)):
        shape_closure(shape)
    shape_closure((1, 2, 2))
    shape_closure((1, 2, 2), with_v=True)
    prefix_checks()
