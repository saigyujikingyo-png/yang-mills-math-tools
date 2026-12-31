"""Finite exact checks for Audit.md. Run with python3 -IB, standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import factorial, gcd, prod
from pathlib import Path
import re

counts = Counter()


def check(group, result):
    if not result:
        raise AssertionError((group, counts[group]))
    counts[group] += 1


def bezout(p, q):
    a = pow(p, -1, q) if q > 1 else 0
    return a, (1 - a * p) // q


def periods():
    for q in range(2, 65):
        Y = 100 * q * q
        for p in range(1, q // 2 + 1):
            if gcd(p, q) != 1:
                continue
            alpha, k = F(p, q), q // (2 * p)
            omega = F(3 * p - q, 2 * q + 1)
            a, b = bezout(p, q)
            check("unshifted", a * p + b * q == 1 and
                  (q * alpha - p, Y * (a * alpha + b)) == (0, F(Y, q)) and
                  a * omega == F(a, q) * (q * omega))
            check("centers", F(1, 2) <= 1 - k * alpha < F(3, 4))
            for A in (1, -1):
                for B in (1, -1):
                    check("signs", 1 - A ** k * B <= (1 - A) + (1 - B))
            for shift in (-2, 0, 2):
                eta = alpha + F(shift, Y)
                for x in (F(9, 10), F(11, 10)):
                    for f, n, g, m in ((1, 0, k, -1), (-k, 1, 1, 0)):
                        r = f * eta + n
                        t = -f * x / (Y * r)
                        X, L = x / r, Y * r * (1 - t * t)
                        check("endpoints", g * n - f * m == 1 and
                              0 < abs(t) <= F(4 * q, Y) and X >= F(11, 10) and
                              L / 2 >= F(Y, 8 * q) and X * L == x * Y * (1 - t * t) and
                              g * x + t * Y * (g * eta + m) == X and
                              f * x + t * Y * r == 0 and Y * r + t * f * x == L)
                        check("half period", (2 * (L / 2), 2 * 1 - 2, 2 * (f * omega / 2))
                              == (L, 0, f * omega))


def transverse():
    for den in range(1, 32):
        for b in (-5, -2, 0, 1, 3):
            for j in (1, 2, 7, 19):
                phi, xi, psi = F(2 * j - 3, den), F(j, 7), F(-den, 13)
                p, q = (b * phi).as_integer_ratio()
                a, c = bezout(p, q)
                X, V = F(j, 5), F(7 * den, 3)
                s = (b * phi, b * (xi - phi * psi))
                check("cyclic", s[0] * psi + s[1] == b * xi and
                      (q * b * phi - p) * V == 0 and (a * b * phi + c) * V == V / q and
                      q * s[1] == q * b * xi - p * psi and
                      a * b * xi + c * psi == F(a, q) * (q * b * xi - p * psi) + psi / q and
                      q * X * V / q == X * V)
    for r in (F(1, 19), F(-27, 2), F(113, 7)):
        for x in (-3, 1, 6):
            for y in (-5, 0, 8):
                check("shear", abs(r) * (y / abs(r) + (1 if r > 0 else -1) * x) == y + r * x)


def grouped_weights():
    for L in range(1, 12):
        for p in range(1, 8):
            scale = 8 * p
            # Each test point has an integer numerator, with spacing >= 3/scale.
            pts = [scale * (i - L) + 2 * p + 4 * j + 1 + ((i * i + j) % 2)
                   for i in range(2 * L) for j in range(p)]
            weights = []
            for index, x in enumerate(pts):
                i = index // p + 1
                row = pts[:index] + pts[index + 1:]
                a = prod(-t for t in row)
                c = prod(x - t for t in row)
                weights.append(F(a, c))
                check("numerators", abs(a) <= scale ** (len(row)) * factorial(L) ** (2 * p))
                lower = F(factorial(i - 1) * factorial(2 * L - i), (2 * L) ** 2) ** p
                cross = prod(abs(x - t) for j, t in enumerate(pts) if j // p + 1 != i)
                check("denominators", cross >= scale ** (len(pts) - p) * lower and
                      abs(c) * 32 ** p >= cross * scale ** (p - 1))
                check("weights", abs(weights[-1]) <= (128 * L ** 3) ** p)
            for power in sorted({0, 1, min(2, len(pts) - 1), len(pts) - 1}):
                check("lagrange", sum(w * x ** power for w, x in zip(weights, pts)) == (power == 0))


def meshes():
    # In coordinates Y theta, enumerate only reduced nodes in the desired interval.
    for Y, target, x, shifted in ((3600, F(3, 2), F(9, 10), False),
                                  (2500, F(1250) - F(1, 4), F(9, 10), True),
                                  (4900, F(4900, 3) + F(1, 4), F(11, 10), True)):
        P = target + (x if shifted else 0)
        order = 20 * Y if shifted else 8 * Y // 9
        bins = [[] for _ in range(4)]
        for j in range(Y // 20, order + 1):
            l = (j * P.numerator) // (Y * P.denominator)
            for a in (l, l + 1):
                if gcd(a, j) != 1:
                    continue
                num = Y * a * P.denominator - j * P.numerator
                den = j * P.denominator
                if 64 * abs(num) > den:
                    continue
                cell = F(128 * num, den) + 2
                index = int(cell)
                if index < 4 and F(1, 4) <= cell - index <= F(3, 4):
                    bins[index].append(F(Y * a, j))
        for nodes in bins:
            nodes.sort()
            check("mesh cells", len(nodes) >= 3)
            for a, b in zip(nodes, nodes[1:]):
                check("mesh spacing", b - a >= F(1, 400 * Y))


def subtraction():
    # Paired tiny displacements cancel their linear term at every tested heat time.
    h, eps = 10 ** 600, F(1, 10 ** 310)
    for x in range(1, 17):
        err = (h // 2) * ((1 + eps) ** x + (1 - eps) ** x) - h
        check("true roots", 0 <= err <= 2 ** x * h * eps ** 2 and h * eps > 10 ** 280)
        for phase in (-1, 1):
            residual = 3 * F(2, 3) ** x + phase * 5 * F(7, 11) ** x
            trace = residual + err + h
            check("subtraction", (trace - h) - residual == err)
    for x in (F(1, 10), F(1), F(21, 20)):
        a = F(1, 4)
        v = 1 + a * (1 - x)
        check("bias sign", v - 1 == -a * (x - 1))


def gaussian():
    C, rho = 3, F(1, 4)
    gamma = rho ** 2 / (64 * C)
    for sqrtY in (2, 64, 1000):
        Y = sqrtY * sqrtY
        for d in (F(1, 1000), F(1, 8), F(1), F(3), F(13, 5)):
            r = gamma * max(min(1, d), F(1, sqrtY))
            for sigma in (-r / 2, F(0), r / 2):
                sigma = max(-gamma * min(1, d) / 2, min(gamma * min(1, d) / 2, sigma))
                b = r + sigma
                check("rate", b * sqrtY >= gamma / 2 and
                      (-3 * b * d / 4 + (2 + 2 * C ** 2 + C) * r ** 2) * Y
                      <= -gamma * d * min(1, d) * Y / 4 + 1)
                for t in (-2 * d, -3 * d / 4):
                    for W in (-5 * d, -d / 2, F(0)):
                        check("shift identity", b ** 2 / 4 + b * t - r * W - (W - t - b / 2) ** 2
                              == sigma * W - (W - t) ** 2)
                for v in (F(0), rho / 8, rho / 2, F(1)):
                    check("inner", C * r * v <= v * v / 8 + 2 * C ** 2 * r ** 2)
                    if v >= rho / 2:
                        check("outer", C * r <= v * v / 8)
                check("cut", abs(sigma) * d / 2 - d * d / 16 <= -d * d / 32 and
                      abs(sigma) * 2 * d - (2 * d) ** 2 / 16 <= -(2 * d) ** 2 / 32)


def links():
    report = Path(__file__).with_name("Audit.md")
    for link in re.findall(r"\]\(([^)]+\.md)\)", report.read_text(encoding="utf-8")):
        check("links", (report.parent / link).is_file())


if __name__ == "__main__":
    for test in (periods, transverse, grouped_weights, meshes, subtraction, gaussian, links):
        test()
    print(dict(counts))
    print(f"{sum(counts.values()):,} checks passed")
