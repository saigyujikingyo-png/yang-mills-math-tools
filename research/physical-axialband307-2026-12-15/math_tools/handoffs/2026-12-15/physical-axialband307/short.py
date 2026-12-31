"""Short354 finite checks. No network, third-party packages, file writes or sampling."""

from cmath import cosh, exp, sinh, sqrt
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, factorial, floor, gcd, log1p, pi, prod, tanh

counts = Counter()


def check(group, value):
    if not value:
        raise AssertionError((group, counts[group]))
    counts[group] += 1


def plus(i, v, j, w):
    return tuple(i * x + j * y for x, y in zip(v, w))


def seam_basis():
    psi = (F(2, 13), F(-7, 37))
    t, x, eta = F(101, 3), F(37, 41), F(11, 8)
    for p in range(2, 46):
        for b in range(1, p):
            if gcd(b, p) > 1:
                continue
            a = pow(b, -1, p)
            m = (a * b - 1) // p
            P, V = (t, 0, 0, 0), (b * t / p, x, *psi)
            check('basis', a * b - m * p == 1)
            check('basis', plus(-m, P, a, V) == (t / p, a * x, *(a * y for y in psi)))
            check('basis', plus(-b, P, p, V) == (0, p * x, *(p * y for y in psi)))
        for c in range(p):
            g = gcd(p, c)
            d, u = p // g, c // g
            h = pow(u, -1, d) if d > 1 else 0
            ell = (h * u - 1) // d
            P = (eta, c * x, *(c * y for y in psi))
            V = (0, p * x, *(p * y for y in psi))
            check('basis', h * u - d * ell == 1)
            check('basis', plus(d, P, -u, V) == (d * eta, 0, 0, 0))
            check('basis', plus(h, P, -ell, V) == (h * eta, g * x, *(g * y for y in psi)))


def filters():
    r, b = F(1, 256), F(1, 8)
    for n in (15, 16, 33, 64, 128, 255):
        cut = ceil(n * b / 2)
        cs = [0] * (n + 1)
        for j in range(cut, n + 1):
            for h in range(n - j + 1):
                cs[h + j] += comb(n, j) * comb(n - j, h) * (-1) ** h
        norm = sum(abs(c) * r ** j for j, c in enumerate(cs))
        # Stronger than exp(-b n / 4) since 1-y <= exp(-y).
        check('filter', norm <= (1 - b / 4) ** n)
        for v in (0, b / 32, b / 16, b, F(1, 4), F(3, 4), 1, F(3, 2)):
            val = sum(c * v ** j for j, c in enumerate(cs))
            exact = sum(comb(n, j) * v ** j * (1 - v) ** (n - j)
                        for j in range(cut, n + 1))
            check('filter', val == exact)
            if v <= b / 16:
                check('filter', 0 <= val <= (1 - b / 4) ** n)
            elif v <= 1:
                check('filter', 0 <= 1 - val <= (1 - b / 8) ** n)
            else:
                check('filter', abs(val) <= (2 * v) ** n)


    # Actual parameter ratios with d=1, D=17/16, a=log(256), so r=2^-17
    # and b_0=2^-9. For these cutoffs use binomial inversion in integers.
    for n in (1023, 1024, 1025, 2049, 3073):
        k = (n + 1023) // 1024
        norm_num = 0
        choose = 1
        for j in range(1, n + 1):
            choose = choose * (n - j + 1) // j
            if j >= k:
                norm_num += (choose * comb(j - 1, k - 1)) << (17 * (n - j))
        check('filter', norm_num <= 2047 ** n << (6 * n))
        for power, regime in ((9, 'top'), (13, 'bottom')):
            base = 1 << power
            failure = sum(comb(n, j) * (base - 1) ** (n - j) for j in range(k))
            if regime == 'top':
                check('filter', failure << (3 * n) <= 4095 ** n)
            else:
                check('filter', base ** n - failure <= 2047 ** n << (2 * n))


def weighted_sum(*terms):
    return tuple(sum(s * val for s, val in zip((c for c, _ in terms), entries))
                 for entries in zip(*(A for _, A in terms)))


def matrix_exp(A):
    # Entries (00, 01, 11) of a complex symmetric matrix.
    a, b, d = A
    u, v = (a + d) / 2, (a - d) / 2
    z = sqrt(v * v + b * b)
    pre = exp(u)
    sym = pre * (sinh(z) / z if z else 1)
    cen = pre * cosh(z)
    return cen + v * sym, b * sym, cen - v * sym


def trace(A):
    return A[0] + A[2]


def trace_product(A, B):
    return A[0] * B[0] + 2 * A[1] * B[1] + A[2] * B[2]


def matrix_test():
    J = (-1.2, 0.55, 0.4)
    K = (0.5, 0.3, -0.1)
    L = (-0.3, 0.2, -0.4)
    for t in (8, 32, 128, 512, 2048):
        for gap in (0, 0.4, 2.1, t / 8):
            for xi in (0.125, 1.0, 2.5, t ** 0.5):
                A = weighted_sum((-1, (0, 0, gap)), (1j * xi, J))
                B = matrix_exp(A)
                exact_arg = weighted_sum((1, A), (-xi ** 2 / (2 * t), K),
                                         (-1j * xi ** 3 / t ** 2, L))
                exact = trace(matrix_exp(exact_arg))
                corr = trace(B) - xi ** 2 / (2 * t) * trace_product(B, K)
                check('matrix', abs(corr - exact) <=
                      3 * (xi ** 3 + xi ** 4) / t ** 2 + 2e-12)
                h = 1e-4
                diff = (trace(matrix_exp(weighted_sum((1, A), (h, K)))) -
                        trace(matrix_exp(weighted_sum((1, A), (-h, K))))) / (2 * h)
                check('matrix', abs(diff - trace_product(B, K)) < 2e-8)


def lagrange(nodes, target, bound):
    weights = [prod((target - z) / (y - z) for z in nodes if y != z) for y in nodes]
    check('interpolation', sum(map(abs, weights)) <= bound)
    for k in range(len(nodes)):
        check('interpolation', sum(w * y ** k for w, y in zip(weights, nodes)) == target ** k)


def nodes():
    for m in (256, 301, 512, 1023, 2048):
        for n in (2, 5, 8, 13):
            for q in (1, 2, 3, max(1, m // (16 * n))):
                if 16 * n * q > m:
                    continue
                ps = [q * ((m + 2 * q - 1) // (2 * q) + i * (m // (4 * n * q)))
                      for i in range(n)]
                xs = sorted(F(m, p) for p in ps)
                check('nodes', F(1) <= xs[0] < xs[-1] <= 2)
                check('nodes', min(b - a for a, b in zip(xs, xs[1:])) >= F(1, 8 * n))
                for p in ps:
                    for j in range(q):
                        check('nodes', 2 <= (F(1, p) + F(j, q)).denominator <= m)
                lagrange(xs, F(0), F((32 * n) ** (n - 1), factorial(n - 1)))
    # Small arcs only test enumeration and interpolation, not the huge S17 cutoff.
    for m in (256, 512, 1024):
        w = F(1, 8)
        for theta in (F(31, 151), F(4, 19) + F(5, m), F(3, 7) + F(3, m), F(71, 103)):
            hits = sorted({F(a, p) for p in range(m // 2, m + 1)
                           for a in range(ceil(p * (theta - w / m)),
                                          floor(p * (theta + w / m)) + 1)
                           if gcd(a, p) == 1})
            check('arcs', len(hits) >= 3)
            check('arcs', min(b - a for a, b in zip(hits, hits[1:])) >= F(1, m * m))
            n = min(12, len(hits))
            lagrange(hits[:n], theta, (2 * w * m) ** (n - 1) / factorial(n - 1))
    ell = 3 * 10 ** 6
    check('constants', F(27, 10) ** 21 > 130 * ell)
    check('constants', F(3, 4) + F(2 * 21 + 130 + 2, ell) < F(4, 5))
    check('constants', F(1, 40960) > F(1, 100000))
    check('constants', 16 * F(22, 7) * 3 * F(1, 10**9) * 10**5 < F(1, 4))


def strip():
    for gamma in (F(1), F(1, 4), F(1, 16), F(1, 64)):
        for a in (F(1), F(7, 5), F(2)):
            for n in (3, 11, 19):
                q = 5
                t = int(32 * n * q / gamma) + 11
                step = q * floor(gamma * t / (8 * n * q))
                ss = [F(t, q * floor(a * t / q) - i * step) for i in range(n)]
                check('strip', 1 / a <= min(ss) <= max(ss) <= 1 / a + gamma / 3)
                for i, y in enumerate(ss):
                    v = pi * y / (4 * gamma)
                    z = exp(-2 * v).real
                    logloss = log1p(z) - log1p(-z)
                    lower = 2 * exp(-pi / 6 - pi / (2 * a * gamma)).real
                    check('strip', logloss >= lower * (1 - 1.e-12))
                    for j in range(i):
                        delta = y - ss[j]
                        check('strip', delta >= gamma * (i - j) / (64 * n))
                        gap = tanh(pi * delta / (4 * gamma))
                        check('strip', gap >= tanh(pi / 256) * (i - j) / n)
                        if gamma == 1:
                            zi, zj = tanh(v), tanh(pi * ss[j] / (4 * gamma))
                            check('strip', abs((zi - zj) / (1 - zi * zj) - gap) < 1.e-13)


def tilts():
    # Midpoint weights are integral. The endpoint multipliers are q^(-Y), q^Y.
    for m in (3, 7, 11):
        weights = {y: (1 + (y + 3) ** 2) * comb(2 * m, y + m) for y in range(-m, m + 1)}
        for q in (F(5, 4), F(2), F(9, 4)):
            for i in range(-m, m):
                for j in range(i, m + 1):
                    sc = [sum(weights[y] * q ** (r * y) for y in range(i, j + 1))
                          for r in (-1, 0, 1)]
                    check('midpoint', sc[1] ** 2 <= sc[0] * sc[2] <= q ** (j - i) * sc[1] ** 2)


def walk():
    for m in (2, 3, 5, 8, 13, 19, 24):
        dist = Counter({0: 1})
        for _ in range(m):
            out = Counter()
            for x, n in dist.items():
                for j in range(-m, m + 1):
                    out[x + j] += n * (m + 1 - abs(j))
            dist = out
        z = (m + 1) ** (2 * m)
        check('walk', sum(dist.values()) == z)
        check('walk', all(dist[k] == dist[-k] for k in dist))
        check('walk', max(dist) == -min(dist) == m ** 2)
        for q in range(2, m + 1):
            residues = [sum(n for k, n in dist.items() if k % q == r) for r in range(q)]
            # Per residue, at most q-1 nontrivial Fourier terms, each <= 4^{-m}.
            check('walk', max(abs(q * x - z) for x in residues) * 4 ** m <= (q - 1) * z)
            # Parseval for the unnormalized residue transform.
            check('walk', sum((q * x - z) ** 2 for x in residues) * 4 ** (2 * m)
                  <= q * (q - 1) * z ** 2)


def gaussian():
    for t in (7, 10, 31, 64, 256):
        for mass in (0.5, 1, 2):
            for b in (2, 4, 8):
                j = floor(b * t * t / (2 * pi))
                p = 2 * pi * j / t
                e = (mass ** 2 + p ** 2) ** 0.5
                check('gaussian', abs(e / t - b) <= 2 * pi / t ** 2 + mass / t)
                for h in (-j, -1, j + 2):
                    tot = 2 * e + (mass ** 2 + (2 * pi * h / t) ** 2) ** 0.5
                    check('gaussian', 2 * pi * abs(2 * j + h) / t <= tot)


if __name__ == '__main__':
    for test in (seam_basis, filters, matrix_test, nodes, strip, tilts, walk, gaussian):
        test()
    for name, n in sorted(counts.items()):
        print(name, n)
    print('PASS', sum(counts.values()))
