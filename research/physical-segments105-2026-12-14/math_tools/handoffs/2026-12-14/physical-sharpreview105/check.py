#!/usr/bin/env python3
"""Exact finite controls for ATLAS, WINDING and the weighted Fourier estimate."""
from fractions import Fraction as Q
from itertools import product
from math import lcm


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def slope():
    # For 0<x<=1/16, x-x**3/6 <= sin(x) <= x and
    # x+x**3/6 <= sinh(x) <= x/(1-x**2/6), by the series.
    x = Q(1, 16)  # p/2
    v = x * Q(99, 100)
    good = 4 * ((x-x**3/6)**2 - (v/(1-v*v/6))**2)
    bad = 4 * (x*x - (x+x**3/6)**2)
    require(good > 0 > bad, "a fixed mesh need not have unit slope")
    print("PASS free symbol at p=1/8, lower at 0.99p =", good,
          "upper at p =", bad)


# Real 2-by-2 matrices in row order.
def mul(a, b):
    return tuple(a[2*i]*b[j]+a[2*i+1]*b[2+j] for i, j in product(range(2), repeat=2))


def scale(s, a):
    return tuple(s*t for t in a)


def total(terms):
    return tuple(map(sum, zip(*terms)))


def sign(i):
    return (-1 if i % 2 else 1)


I = (1, 0, 0, 1)
O = (0, -1, 1, 0)
ZERO = (0,)*4
powers = (I, O, scale(-1, I), scale(-1, O))


def winding():
    # A = B ((1+r^2)I-r(U+U^*)) B on Z, with B_{j+T}=O B_j O^*.
    # P_b=(-1)^b on a mode p=pi with L=3, so F=P_L=-I.
    t, r, cut = 5, Q(1, 2), 2

    def base(j, inv=False):
        turn, x = divmod(j, t)
        a, b = Q(x+1), Q(2*x+3)
        if turn % 2:
            a, b = b, a
        return (1/a, 0, 0, 1/b) if inv else (a, 0, 0, b)

    def precision(a, b, color):
        mat = {}
        for j in range(t):
            mat[j, j] = scale(1+r*r, mul(base(j), base(j)))
            u = (j+1) % t
            link = scale(sign(a), I) if j == cut else I
            if u == 0:
                link = scale(color*sign(b), O)
            e = scale(-r, mul(mul(base(j), link), base(u)))
            mat[j, u], mat[u, j] = e, (e[0], e[2], e[1], e[3])
        return mat

    def lifted(a, b, color, wrong=False):
        def term(j, u, h):
            # All nonzero windings repeat after four periods on each half-line.
            c = r**abs(u+h*t-j) / (1-r*r)
            if h:
                c /= 1-r**(4*t)
            c *= sign(a*((u > cut)-(j > cut))+h*(a+b))
            c *= color if h % 2 else 1
            block = mul(base(j, True), base(u+h*t, True))
            rot = powers[h % 4]
            return scale(c, mul(rot, block) if wrong else mul(block, rot))

        return {(j, u): total(term(j, u, h) for h in range(-4, 5))
                for j, u in product(range(t), repeat=2)}

    def residual(mat, cov):
        def errors(j, u):
            v = total(mul(mat[j, l], cov[l, u]) for l in range(t) if (j, l) in mat)
            return max(abs(x-y) for x, y in zip(v, I if j == u else ZERO))
        return max(errors(j, u) for j, u in product(range(t), repeat=2))

    defect = Q(0)
    for a, b, color in product(range(2), range(2), (-1, 1)):
        mat, cov = precision(a, b, color), lifted(a, b, color)
        require(residual(mat, cov) == 0, "A C = I for right multiplication")
        defect = max(defect, residual(mat, lifted(a, b, color, wrong=True)))
        first = lifted(a+3, b, -color)
        require(lifted(a, b+3, -color) == cov, "last cut, color shift")
        for (j, u), block in cov.items():
            require(first[j, u] == scale(sign((j > cut)+(u > cut)), block),
                    "interior cut, conjugation")
    require(defect > 0, "wrong ordering must be detectable")
    print("PASS 8 exact circle inverses and both periods, left-order residual =", defect)


def phases():
    # Frequency unit pi/5. P_5=-I on every odd mode. At each vertex
    # incoming and outgoing sums agree modulo 10, not necessarily on Z.
    t, cuts, lengths, cap = 15, (3, 8, 14), (3, 4, 5), 3
    edges = [(1, 5, 1), (1, 5, 1), (5, 10, -3),
             (5, 10, -5), (10, 1, 3), (10, 1, -1)]
    terms = []
    for j, u, p in edges:
        options = []
        for h in (-1, 0, 1):
            count = tuple(h+(u > c)-(j > c) for c in cuts)
            distance = abs(u+h*t-j)
            require(sum(d*abs(n) for d, n in zip(lengths, count)) <= distance, "W6")
            options.append((h, tuple(n*p for n in count), min(abs(p), cap)*distance))
        terms.append(options)

    survivors = removed = clipped = 0
    for vector in product(*terms):
        freq = tuple(map(sum, zip(*(v[1] for v in vector))))
        cost = sum(d*min(abs(x), cap) for d, x in zip(lengths, freq))
        require(cost <= sum(v[2] for v in vector), "truncated weight subadditivity")
        winding_sum = sum(v[0] for v in vector)
        if sign(winding_sum) == -1:
            require(all(x % 2 for x in freq), "frozen color retains half-integers")
            removed += 1
            continue
        require(all(x % 2 == 0 for x in freq), "color projection")
        labels = [x//2 for x in freq]
        require(len(set(labels)) == 2 and len({x % 5 for x in labels}) == 1,
                "different lifts, one discrete character")
        nearest = abs((labels[0]+2) % 5-2)
        require(cost >= sum(lengths)*min(2*nearest, cap), "all gaps contribute")
        survivors += 1
        clipped += int(2*nearest > cap)
    require(min(survivors, removed, clipped) > 0, "nontrivial controls")
    # A single open contraction has no local invariance.
    h, freq, _ = terms[0][1]
    require(h == 0 and freq == (1, 0, 0), "Haar alone cannot close an open line")
    print("PASS 3 cuts, 6 factors, surviving =", survivors,
          "removed by Haar =", removed, "clipped =", clipped)


def recovery():
    q0, bound, M = 11, 5, 30
    moduli = [q0*t for t in range(1, M+1)]
    common = lcm(*moduli)
    require(common == q0*lcm(*range(1, M+1)), "shared factor")
    require(common*(M+1) >= q0*2**M, "binomial bound")
    for a, b in product(range(-bound, bound+1), repeat=2):
        require((a-b) % q0 or a == b, "unique lift in the small interval")
    require(all((common+1) % q == 1 for q in moduli), "counterexample without height")
    require(6 % 5 == 1 and 6 % 7 == (-1) % 7, "different small lifts")
    print("PASS modulus for all q0*t =", common, "invisible increment =", common)


if __name__ == "__main__":
    slope()
    winding()
    phases()
    recovery()
