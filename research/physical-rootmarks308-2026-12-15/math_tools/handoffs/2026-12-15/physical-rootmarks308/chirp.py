"""Finite algebra and scalar checks for CH1–13. No Wilson measurements."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, cos, exp, log, pi, sin
from pathlib import Path
import re

counts = Counter()


def check(group, test):
    assert test, group
    counts[group] += 1


def uv(t, x):
    return t + x, x - t


def tx(u, v):
    return (u - v) / 2, (u + v) / 2


def add(p, c, q):
    return tuple(a + c * b for a, b in zip(p, q))


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def geometry():
    for j in range(15, 165, 3):
        T = F(7 * j + 1, 9)
        for x in (F(1, 7), F(1, 2), F(1), F(11, 10), F(5, 2)):
            q = ceil(T / x)
            a = T / q
            for i in range(0, 25):
                h = i * x / (1000 * T)
                s = a - h
                u0, S = a - 2 * h, T - q * h
                V = 2 * S
                phi = -u0 / V
                check("CH6 round", q * a == T and s <= x and x - a <= x**2 / T)
                check("CH6 data", S == q * s and u0 > 0 and q * h < u0)
                col, long = uv(s, h), uv(F(0), T)
                check("CH6 target", col == (a, phi * V))
                check("CH6 integer basis", add(long, -q, col) == (0, V))
                old, other = tx(u0, phi * V), tx(F(0), V)
                check("CH6 initial", old == (u0, 0))
                check("CH6 initial seam", add(other, q, old) == (-q * h, S))
                check("CH6 area", det(col, long) == 2 * s * T == a * V)
                check("CH6 initial area", det(old, other) == S * u0 == u0 * V / 2)


def lse(entries):
    v = max(entries)
    return v + log(sum(exp(x - v) for x in entries))


def rates():
    # Ordered multiplicities need no joint eigenbasis. The scalar root path
    # saturates either end of CH4 and has both signs of initial exponent.
    for T in (5, 10, 32, 90):
        M = 2 * T
        for y in (0.1, 0.5, 1.0, 1.25):
            for h in (0, 1 / T**2, 1 / (10 * T), 1 / T):
                b = exp(2 * h)
                for shift in range(1, 25):
                    lam = [M - ((i + shift) % 50) * T / 8 for i in range(1, 60)]
                    moved = [M - (M - v) * exp(2 * h * cos(i)) for i, v in enumerate(lam)]
                    raw = lse([y * x for x in moved])
                    low = lse([b * y * x for x in lam]) - y * (b - 1) * M
                    chord = (2 * b - 1) * lse([y * x for x in lam]) - 2 * (b - 1) * lse(
                        [y * x / 2 for x in lam]) - y * (b - 1) * M
                    check("CH5 rate", raw + 1e-10 >= low)
                    check("CH5 half chord", low + 1e-10 >= chord)


def angles():
    for i in range(-25, 26):
        for j in range(-25, 26):
            u, v = 2 * pi * i / 51, 2 * pi * j / 51
            check("CH2 joint", 1 - cos(u + v) <= 2 * (2 - cos(u) - cos(v)) + 1e-13)
    for k in range(1, 200):
        for K in (F(1, 2), F(1), F(k), F(k, 3), F(2 * k, 3)):
            v = 2 * pi * k / float(K)
            check("CH1 average", 1 - sin(v) / v >= 1 - 1 / (2 * pi))
    # Product of three Fejer characteristic functions, from a finite law.
    for n in range(2, 14):
        law = {k: F(n - abs(k), n * n) for k in range(1 - n, n)}
        check("CH2 mass", sum(law.values()) == 1)
        vals = [sum(float(p) * cos(2 * pi * k * i / (2 * n)) for k, p in law.items())
                for i in range(2 * n)]
        check("CH2 sign", min(vals) > -1e-13)
        check("CH2 zero", abs((sum(vals) / (2 * n))**3 - float(law[0]**3)) < 1e-13)


def margins():
    for M in (1, 2, 4, 13, 100):
        a = 8 * (6 * M + 1)
        for alpha in (F(1, 67), F(3, 4), F(1)):
            eps = alpha / 11
            check("CH9 cutoff", alpha > 4 * eps > 3 * eps)
            check("CH8 multiplicity", F(2, 3) * a - 3 * eps > 6 * M + 3)
            check("CH8 boxes", 6 * M + 3 - alpha > 4 * M and 6 * M + 1 < 6 * M + 3)
            check("CH10 removal", 4 * M > M + 1)
    for T in range(40, 650, 10):
        gamma, L, B = F(1, 8), F(T, 21), F(2, 5)
        for R in range(1, T // 8 + 1):
            for s in (R, 2 * R):
                x = F(T - s, T)
                term = L + B * L * s / T + gamma * s**2 / T
                check("CH11 discard", L + (B * L + gamma * R / 2) * s / T - term
                      <= -gamma * s**2 / (2 * T))
                check("CH11 counts", term + x * (B * L + gamma * R / 4)
                      >= (1 + B) * L + gamma * R / 8)
                check("CH13 tilt", term - L - B * L * s / T == gamma * s**2 / T)


def links():
    root = Path(__file__).resolve().parent
    for path in root.glob("*.md"):
        for link in re.findall(r'\]\(([^)]+)\)', path.read_text()):
            check("sources", (root / link).is_file())


if __name__ == "__main__":
    geometry()
    rates()
    angles()
    margins()
    links()
    for name in sorted(counts):
        print(f"{name}  {counts[name]:,}")
    print(f"PASS  {sum(counts.values()):,} finite checks")
