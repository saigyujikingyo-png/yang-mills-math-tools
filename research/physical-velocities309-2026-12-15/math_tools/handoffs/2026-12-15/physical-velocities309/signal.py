"""Independent finite tests of SA1–19 and selected V identities. Standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, cos, cosh, exp, factorial, floor, gcd, log, pi, sin, tanh
import cmath
import math

checks = Counter()


def require(group, ok):
    if not ok:
        raise AssertionError(group)
    checks[group] += 1


def totients():
    # The finite part of SA4 uses integer arithmetic only.
    n = 4096
    phi = list(range(n + 1))
    for p in range(2, n + 1):
        if phi[p] == p:
            for j in range(p, n + 1, p):
                phi[j] -= phi[j] // p
    total = 0
    for j in range(1, n + 1):
        total += phi[j]
        require("SA4", 10 * total >= 3 * j * j)
        require("V31", 9 * total >= 2 * (j + 1) ** 2)
        if j < 200:
            count = sum(gcd(k, j) == 1 for k in range(1, j + 1))
            require("totient", count == phi[j])
    require("SA4-tail", sum(F(1, j * j) for j in range(1, 51)) + F(1, 50) < F(1000, 607))
    # log(4096) < 12, so no floating-point logarithm is needed.
    require("SA4-tail", F(3 + 2 * 12, 4096) < F(7, 1000))
    require("V31-tail", sum(F(1, j) for j in (4, 9, 25, 49, 14)) < F(1, 2))
    return phi


def sieve(phi):
    # Counts by the determinant aq-jp and independently by intervals of a.
    for T, A, q in product((137, 289, 683), (F(1), F(6, 5), F(7, 4)), range(1, 18)):
        d = 1 / A
        s, R = d * F(13, 10), d * F(1, 12)
        J = floor(q * (s - R) / d)
        den = floor(A * T)
        for j in {0, 1, q - 1}:
            if gcd(j, q) != 1 or j >= q:
                continue
            by_n, by_p = set(), set()
            layers = defaultdict(list)
            primitive, sieved = 0, 0
            for n in range(1, J + 1):
                for p in range(ceil(n * T / (q * (s + R))), floor(n * T / (q * (s - R))) + 1):
                    if (j * p + n) % q:
                        continue
                    a = (j * p + n) // q
                    by_n.add((a, p))
                    g = gcd(a, p)
                    require("gcd layer", n % g == 0 and 2 <= p <= den)
                    if gcd(g, 6) == 1:
                        sieved += 1
                    if g == 1:
                        primitive += 1
                    layers[g].append(T * (F(a, p) - F(j, q)))
            low, high = F(j, q) + (s - R) / T, F(j, q) + (s + R) / T
            for p in range(2, den + 1):
                for a in range(ceil(p * low), floor(p * high) + 1):
                    if 1 <= a * q - j * p <= J:
                        by_p.add((a, p))
            require("two counts", by_n == by_p)
            for g, points in layers.items():
                pts = sorted(points)
                for u, v in zip(pts, pts[1:]):
                    require("SA3 spacing", (v - u) * A * A * T >= g * g)
                require("SA3 layer", (len(pts) - 1) * g * g <= 2 * R * A * A * T)
            # Small primes 2 and 3, inclusion-exclusion uses at most four terms.
            main = F(T * sum(phi[1:J + 1]), q * q) * (1 / (s - R) - 1 / (s + R))
            require("SA3 sieve", sieved >= main - 4 * J)
            require("SA3 large", sieved - primitive <= J + 2 * R * A * A * T / 3)
            require("SA3 total", primitive >= main - 5 * J - 2 * R * A * A * T / 3)


def fourier():
    # The product of two finite probability polynomials gives an exactly
    # nonnegative characteristic function. Concentrating the omitted tail at 0
    # preserves real positivity. A hard energy test need not preserve it.
    for n in (2, 3, 6, 11, 19):
        a = [1 + (7 * j + 3) % 11 for j in range(n + 1)]
        nu = Counter()
        for i, j in product(range(n + 1), repeat=2):
            nu[i - j] += a[i] * a[j]
        mass = sum(nu.values())
        for h in range(73):
            u = 2 * pi * h / 73
            z = cmath.exp(1j * u)
            val = sum(weight * z ** k for k, weight in nu.items()) / mass
            pol = sum(w * z ** j for j, w in enumerate(a)) / sum(a)
            require("SA2 real square", abs(val - abs(pol) ** 2) < 2e-13)
            for N in range(n):
                tail = sum(w for k, w in nu.items() if abs(k) > N)
                vals = sum(w * z ** k for k, w in nu.items() if abs(k) <= N)
                trunc = (tail + vals) / mass
                require("SA2 truncated", -1e-12 <= trunc.real <= 1 + 1e-12
                        and -1e-12 <= (trunc - val).real <= 2 * tail / mass + 1e-12)
            for v in (-2, -.4, 0, .3, 1.2):
                centered = sum(w * cmath.exp((1j * u - v) * (j - n / 2))
                               for j, w in enumerate(a)) / sum(a)
                require("SA2 centered", abs(centered) <= exp(n * abs(v) / 2) * (1 + 1e-12))
            for Q in (2, 3, 5, 8):
                parts = [sum(w * z ** k for k, w in nu.items() if k % Q == r) / mass
                         for r in range(Q)]
                for r in range(Q):
                    require("SA17 dominance", abs(parts[r]) <= parts[0].real + 1e-12)
            for N in (37, 1024):
                rounded = {k: N * w // mass for k, w in nu.items()}
                rounded[0] += N - sum(rounded.values())
                pr = sum(w * z ** k for k, w in rounded.items()) / N
                require("V15 rounding", abs(pr.imag) < 1e-12 and pr.real + 1e-12 >= val.real
                        and abs(pr - val) <= 2 * len(nu) / N + 1e-12)
    # A static component of mass 1/2 and a pair ±1 of mass 1/4.
    require("hard filter", (F(1, 2) - 2 * F(1, 4) >= 0) and -2 * F(1, 4) < 0)


def strip():
    for gamma, h, k in product((.125, .25, .50), (3, 8, 20), range(-53, 54)):
        y = 2 * pi * k / 19
        m = cosh(gamma * min(h, abs(y)))
        require("V4 tail", int(abs(y) >= h) <= 2 * m * exp(-gamma * h) + 1e-14)
        require("V5", (gamma * min(h, abs(y))) ** 2 <= 2 * (m - 1) + 1e-14)
        if abs(y) < h:
            for u in (.1, .7, 3.1):
                require("V4 positivity", abs(cmath.cos((u + 1j * gamma) * y)) <= m + 1e-11)
    for x, y in product((-.6, -.2, 0, .7, 1.1), repeat=2):
        real = (tanh(x) - tanh(y)) / (1 - tanh(x) * tanh(y))
        require("V4 disk", abs(real - tanh(x - y)) <= 2e-14)
    for n in (2, 3, 12, 47, 1024):
        a = [math.sqrt(2 / (n + 1)) * sin(pi * j / (n + 1)) for j in range(1, n + 1)]
        require("V6a sine", abs(sum(x * x for x in a) - 1) < 1e-13)
        corr = sum(x * y for x, y in zip(a, a[1:]))
        require("V6a coefficient", abs(corr - cos(pi / (n + 1))) < 1e-13)
    # On the shifted line verify the V10 squared numerator majorant.
    for eps in (.01, .08, .55, 1.0):
        v = pi * eps / 4
        for j in range(-90, 91):
            u = pi * j / 180
            z = cmath.cos(u + 1j * v) ** 2 + 4 * eps * eps
            require("V10", z.real > 0 and
                    abs(z) <= cos(u) ** 2 + math.sinh(v) ** 2 + 4 * eps * eps + 1e-14)


def finite_differences():
    for r in range(1, 25):
        b = [(-1 if j % 2 else 1) * comb(2 * r, j + r) for j in range(-r, r + 1)]
        require("SA11 norm", sum(b) == 0 and sum(abs(x) for x in b) == 4 ** r)
        require("SA11 center", (2 * r + 1) * b[r] >= 4 ** r)
        for s in range(2 * r + 1):
            moment = sum(x * (j - r) ** s for j, x in enumerate(b))
            require("SA11 order", moment == (0 if s < 2 * r else (-1) ** r * factorial(2 * r)))
        for j in range(81):
            y = pi * j / 53
            diff = sum(x * cos(2 * (i - r) * y) for i, x in enumerate(b)) / (4 ** r)
            require("SA11 sine", abs(diff - sin(y) ** (2 * r)) < 2e-13)
    for den in range(3, 55):
        for num in range(den // 2 + 1, den):
            alpha = F(num, den)
            r = floor((1 - alpha) / (2 * alpha - 1)) + 1
            require("SA8 entropy", (1 + F(1, r)) * (1 - alpha) < alpha)
    for t, radius, N in product((3, 6, 9), range(1, 40), (1, 3, 5)):
        # e^(u/2) = radius, costs on each side of the split.
        cost = F((2 * t ** 2 * radius + 1) * N, N * t ** 2 * radius ** 2)
        require("SA12 bins", cost + F(1, radius) <= F(4, radius))
        u = 2 * log(radius)
        kmax = floor(t ** 2 * radius / math.sqrt(1 + u))
        lmax = floor(math.sqrt(t * (1 + u)))
        cells = N * (2 * kmax + 1) * (2 * lmax + 1) ** 2
        require("SA19 bins", cells <= 27 * N * t ** 3 * radius * math.sqrt(1 + u))


def smoothed_example():
    # A finite cyclic analogue checks convolution on g, BEFORE squaring
    # Fourier coefficients, and the enlarged support of its autocorrelation.
    for n, steps in product((131, 157), (2, 5, 7, 9)):
        g = [max(0, 10 - min(k, n - k)) for k in range(n)]
        f = g.copy()
        for _ in range(steps):
            f = [f[(k - 1) % n] + f[k] + f[(k + 1) % n] for k in range(n)]
        for k in range(n):
            corr = sum(x * f[(i + k) % n] for i, x in enumerate(f))
            require("SA20 support", (corr > 0) == (min(k, n - k) <= 18 + 2 * steps))
            z = cmath.exp(2j * pi * k / n)
            base = sum(x * z ** i for i, x in enumerate(g))
            actual = sum(x * z ** i for i, x in enumerate(f)) / 3 ** steps
            w = ((1 + 2 * z.real) / 3) ** (2 * steps)
            require("SA20 smoothing", abs(abs(actual) ** 2 - abs(base) ** 2 * w) < 5e-8)
    for T in (10, 50, 100, 500):
        for j in range(1, 100):
            small = j / (100 * pi * T)
            lower = 1 - 1 / (3 * pi * pi * T)
            require("SA20 retention", (sin(small) / small) ** (2 * T) >= lower - 1e-12)
            large = 2 + j / 5
            require("SA20 tail", abs(sin(large) / large) ** (2 * T) <= 4.0 ** (-T))
    for n, shift in product((4, 18, 55), (F(1, 2), F(1), F(2))):
        total = sum(comb(n, j) * shift ** j for j in range(n + 1))
        require("SA20 tilt", total == (1 + shift) ** n)
        p = shift / (1 + shift)
        for j in range(n + 1):
            term = comb(n, j) * shift ** j / total
            require("SA20 binomial", term == comb(n, j) * p ** j * (1 - p) ** (n - j))
    # Shift all excess to zero within each energy level. Different levels
    # retain independent, exponentially small discrepancies.
    a = [3, 7, 11, 4, 2]
    counts = Counter()
    for i, j in product(range(5), repeat=2):
        counts[i - j] += a[i] * a[j]
    for mass in (547, 4096, 38081, 795017):
        p = {k: F(c, sum(counts.values())) for k, c in counts.items()}
        m = {k: floor(q * mass) for k, q in p.items()}
        m[0] += mass - sum(m.values())
        require("SA20 levels", sum(m.values()) == mass)
        tv = sum(abs(F(m[k], mass) - p[k]) for k in p) / 2
        require("SA20 rounding", tv <= F(len(m), mass))
        for k in p:
            require("SA20 symmetry", m[-k] == m[k] and (k == 0 or F(m[k], mass) <= p[k]))


def weights():
    for B, delta, g, rate in product((F(1, 3), F(1, 2), F(2)), (F(1, 25), F(1, 17)),
                                      (F(1, 100), F(1, 30)), (F(1, 2), F(3, 4))):
        L, T = 101, 1519
        x = 1 - delta
        F0 = L + delta * B * L + rate * delta ** 2 * T
        forced = F0 + x * (B * L + g * T)
        require("SA14 return", forced == (1 + B) * L + (x * g + rate * delta ** 2) * T)
        for Y in (B * L, T, 3 * T):
            log_count = F0 + x * Y
            log_p1 = F0 - L - delta * Y
            require("withdrawal", log_count == log_p1 + L + Y)
    for d, gap in product((F(1, 2), F(2, 3), F(1)), (F(1, 100), F(1, 20))):
        rho = 1 - (d - gap) / (d - gap / 2)
        require("SA15 exponent", 0 < rho < 1 and rho == gap / (2 * d - gap))
        for logT, K in product((100, 1000, 10000), (3, 8)):
            h = K * log(logT) / logT
            lhs = logT - log(logT) - (d - gap * h) * logT / float(d)
            rhs = (float(gap / d) * K - 1) * log(logT)
            require("SA18 exponent", abs(lhs - rhs) < 5e-12)


if __name__ == "__main__":
    sieve(totients())
    fourier()
    strip()
    finite_differences()
    smoothed_example()
    weights()
    for name, count in checks.items():
        print(f"{name:<24} {count:>7}")
    print(f"total {sum(checks.values())}")
