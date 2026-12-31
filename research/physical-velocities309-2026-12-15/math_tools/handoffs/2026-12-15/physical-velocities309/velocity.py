"""Independent finite checks for Speed361. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, cos, cosh, exp, floor, fsum, gcd, log, pi, sin, sinh, sqrt, tanh

counts = Counter()


def check(label, value):
    if not value:
        raise ArithmeticError(label)
    counts[label] += 1


def denominators():
    for gamma in (F(1, 4), F(1, 16), F(1, 32)):
        for a in (F(1), F(5, 4), F(2)):
            for q in (1, 2, 9):
                for u in (1 / a, F(7, 5), F(17, 5)):
                    t = 50000 * q / gamma
                    n = 13
                    low, high = t / (u + gamma / 4), t / u
                    step = q * floor((high - low) / (2 * n * q))
                    pp = [q * ceil(low / q) + i * step for i in range(n)]
                    for i, p in enumerate(pp):
                        check("nodes", q < p <= a * t and u <= t / p <= u + gamma / 4)
                        for j in range(q):
                            check("inverse", 2 <= (F(1, p) + F(j, q)).denominator <= a * t)
                        for j in range(i):
                            gap = t / pp[j] - t / p
                            check("separation", gap >= gamma * (i - j) / (64 * n))
                            rho = tanh(pi * float(gap / gamma) / 4)
                            check("disk", rho >= tanh(pi / 256) * (i - j) / n)


def farey():
    def phi(n):
        return sum(gcd(k, n) == 1 for k in range(1, n + 1))

    def tau(n):
        return sum(n % k == 0 for k in range(1, n + 1))

    total = 0
    for j in range(1, 1025):
        total += phi(j)
        check("density", 9 * total >= 2 * (j + 1) ** 2)
        check("minimum", (9 * total == 2 * (j + 1) ** 2) == (j == 2))
    check("primes", sum(F(1, p * p) for p in (2, 3, 5, 7)) + F(1, 14) < F(1, 2))
    for a in (F(1), F(6, 5), F(3, 2)):
        for t in (301, 1321):
            for q in range(1, 8):
                for j in range(q):
                    if gcd(q, j) > 1:
                        continue
                    for center in (F(5, 4), F(8, 3), F(10, 3)):
                        radius = F(1, 20)
                        lo, hi = center - radius, center + radius
                        points = []
                        for n in range(1, floor(q * a * lo) + 1):
                            number = 0
                            for p in range(ceil(n * t / (q * hi)), floor(n * t / (q * lo)) + 1):
                                if (n + j * p) % q:
                                    continue
                                k = (n + j * p) // q
                                if gcd(k, p) == 1:
                                    s = t * (F(k, p) - F(j, q))
                                    check("primitive", 2 <= p <= a * t and lo <= s <= hi)
                                    points.append(s)
                                    number += 1
                            main = F(t * phi(n), q * q) * (1 / lo - 1 / hi)
                            check("divisors", abs(main - number) <= tau(n))
                        points.sort()
                        for x, y in zip(points, points[1:]):
                            check("spacing", y - x >= 1 / (a * a * t))


def extremizer():
    for n in (8, 16, 64, 128, 256, 512):
        vec = [sqrt(2 / (n + 1)) * sin(pi * (j + 1) / (n + 1)) for j in range(n)]
        for j, x in enumerate(vec):
            left = vec[j - 1] if j else 0
            right = vec[j + 1] if j + 1 < n else 0
            check("eigenvector", abs((left + right) / 2 - cos(pi / (n + 1)) * x) < 1e-13)
        for j in range(n + 1):
            corr = fsum(a * b for a, b in zip(vec, vec[j:]))
            v = j / n
            limit = (1 - v) * cos(pi * v) + sin(pi * v) / pi
            check("correlation", abs(corr - limit) <= 4 / n)


def edge():
    # Numerical norm quotient of the entire-line f in V10, before projection.
    # At the boundary the phase drops out of |f|^2, so no oscillatory quadrature.
    last = 100.
    for inv in (16, 64, 256, 1024, 4096):
        eps = 1 / inv
        v = pi * eps / 4
        correction = 4 * eps ** 2

        def sample(t, border):
            u = pi * t / 2
            a, b = exp((t - 1) / eps), exp((-t - 1) / eps)
            if border:
                re = (cos(u) * cosh(v)) ** 2 - (sin(u) * sinh(v)) ** 2
                im = 2 * cos(u) * sin(u) * cosh(v) * sinh(v)
                num = sqrt((re + correction) ** 2 + im ** 2)
                den = (1 + 2 * cos(.5) * a + a * a) * (1 + 2 * cos(.5) * b + b * b)
                return num / den
            factor = exp(-exp(pi * (t - 1) / eps) - exp(-pi * (t + 1) / eps))
            return (cos(u) ** 2 + correction) * factor / ((1 + a) * (1 + b)) ** 2

        width = eps / 32
        vals = [2 * width * fsum(sample((i + .5) * width, side)
                                 for i in range(32 * (inv + 40))) for side in (False, True)]
        value = log(vals[1] / vals[0]) * (2 / eps + 2 * log(4) / pi) ** 2
        error = abs(value - pi ** 2 / 2)
        check("edges", 0 < vals[0] < vals[1] and error < last)
        print("edge", inv, "%.9f" % value)
        last = error
    check("limit", last < .02)


def autocorrelation():
    for period in (48, 96, 144):
        g = [max(0, 16 - (i - 4) ** 2) for i in range(period)]
        z = sum(x * x for x in g)
        autocorr = [sum(x * g[(k + j) % period] for k, x in enumerate(g))
                    for j in range(period)]
        nu = [fsum(g[i] * cos(2 * pi * k * (i - 4) / period) for i in range(9)) ** 2
              / (z * period) for k in range(period)]
        for j, item in enumerate(autocorr):
            direct = fsum(x * cos(2 * pi * j * k / period) for k, x in enumerate(nu))
            check("autocorr", abs(direct - item / z) < 2e-13 and item >= 0)
            if 7 <= j <= period - 7:
                check("empty", item == 0)
        for q in (1, 2, 3, 4, 6):
            for r in range(q):
                check("residue", abs(q * fsum(nu[r::q]) - 1) < 1e-12)
        b, n = 5, 3
        law = Counter({0: 1})
        for _ in range(n):
            result = Counter()
            for k, count in law.items():
                for i in range(1 - b, b):
                    result[k + i] += count * (b - abs(i))
            law = result
        check("degree", max(law) == n * (b - 1) and min(law) == -n * (b - 1))
        weights = {k: c * nu[k % period] for k, c in law.items()}
        norm = fsum(weights.values())
        for j in range(period):
            val = fsum(x * cos(2 * pi * j * k / period) for k, x in weights.items()) / norm
            check("smooth", val >= -1e-12)
            size = 100000
            rounded = {k: floor(size * val / norm) for k, val in weights.items()}
            rounded[0] += size - sum(rounded.values())
            after = fsum(x * cos(2 * pi * j * k / period) for k, x in rounded.items()) / size
            check("round", after >= val - 1e-12)


def withdrawal():
    for q in range(1, 7):
        for r in range(q):
            for h in range(1, 7):
                original = [(y, (k * k + 1) * (h + 1 + y), k * k)
                            for y in range(-h, h + 1)
                            for k in range(-h - q, h + q + 1) if k % q == r]
                for tilt in (F(7, 6), F(3, 2)):
                    a = F(sum(w * f for _, w, f in original), sum(w for _, w, _ in original))
                    b = (sum(w * f * tilt ** y for y, w, f in original)
                         / sum(w * tilt ** y for y, w, _ in original))
                    check("withdraw", b >= tilt ** (-2 * h) * a)


if __name__ == "__main__":
    for test in (denominators, farey, extremizer, edge, autocorrelation, withdrawal):
        test()
    for key in sorted(counts):
        print(key, counts[key])
    print("PASS", sum(counts.values()))
