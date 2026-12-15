"""Offline exact and numerical checks for Z1-Z34. No writes or private data."""
from __future__ import annotations

import cmath
import math
import re
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
checks: dict[str, int] = {}
errors: dict[str, float] = {}


def require(section, ok, *info):
    if not ok:
        raise AssertionError((section, *info))
    checks[section] = checks.get(section, 0) + 1


def close(section, actual, expected, tol=2e-12):
    err = abs(actual - expected) / max(1.0, abs(expected))
    errors[section] = max(errors.get(section, 0.0), err)
    require(section, err < tol, actual, expected, err)


def frac_window(u, p, q):
    # Integral from 0 to u of v^(p-1)/(1+v)^(p+q).
    y = u / (1 + u)
    return sum((-1) ** j * math.comb(q - 1, j) * y ** (p + j) / (p + j)
               for j in range(q))


def windows():
    for m in (2, 3, 8, 16, 32, 48):
        for num in range(1, 25):
            u = F(num, 8)
            w = 4 * u / (1 + u) ** 2
            delta = frac_window(u, m, m + 1) - frac_window(u, m + 1, m)
            require("rational-window", w**m == 4**m * m * delta, m, u)
            require("reciprocal", w == 4 / u / (1 + 1 / u) ** 2)
            close("sech", float(w), 1 / math.cosh(math.log(float(u)) / 2) ** 2)
        for j in range(-6, 7):
            theta = j * math.pi / (24 * m)
            z = cmath.exp(1j * theta)
            close("unit-circle", (4 * z / (1 + z) ** 2) ** m,
                  math.cos(theta / 2) ** (-2 * m))
            for s in (0.02, 0.25, 1, 4, 50):
                u = s * z
                kernel = (4 * u / (1 + u) ** 2) ** m
                require("sector-real", kernel.real >= 0)
                require("sector-angle",
                        abs(cmath.phase(4 * u / (1 + u) ** 2)) <= abs(theta) + 1e-14)


def poisson():
    # On the circle, use a single odd harmonic mode as boundary data.
    for mode in range(1, 8):
        for h in (-0.49, -0.25, 0, 0.2, 0.5):
            count = 1024
            total = []
            for j in range(count):
                phi = math.pi * (j + 0.5) / count
                base = (1 - h * h) / (1 - 2 * h * math.cos(phi) + h * h) ** 2
                require("poisson-bounds", 4 / 27 <= base <= 16)
                total.append(base * math.sin(phi) * math.sin(mode * phi))
            close("poisson-derivative", 2 * math.fsum(total) / count,
                  mode * h ** (mode - 1))


def scales():
    # Finite multisets include exact boundary points for the half-open windows.
    for mask in range(1, 256):
        vals = [F(16) ** (i - 5) for i in range(8) if mask & (1 << i)]
        vals += [v * F(4, 3) for v in vals] + [F(1), F(1, 16), F(1, 16)]
        for k in range(1, 7):
            v = 16 ** k
            cocycle = sum(int(v * a < 1) - int(a < 1) for a in vals)
            direct = -sum(F(1, v) <= a < 1 for a in vals)
            require("scale-cocycle", cocycle == direct)
            telescoped = -sum(F(1, 16) <= a * 16**j < 1
                              for j in range(k) for a in vals)
            require("scale-telescope", telescoped == direct)
            for e in (F(1, 20), F(1, 16), F(1, 2)):
                count = sum(int(a < e) - int(v * a < e) for a in vals)
                require("scale-flow", count == sum(e / v <= a < e for a in vals))
    # Exact cancellation on the two-sided formal sequence, with vanishing tails.
    for x in (0.002, 0.01, 0.3, 1, 4, 15, 60):
        diff = math.fsum(math.exp(-16 ** (i + 1) * x) - math.exp(-16 ** i * x)
                         for i in range(-26, 26))
        close("negative-drift", diff, -1)
    # A one-dimensional monotone flat error has no uniform derivative ratio.
    for m in range(4, 20):
        ratio = math.exp(1.5 * m) / 16
        require("flat-counterexample", ratio > m)


def integral(func, lower, upper, steps=8000):
    # Composite Simpson rule on a finite interval, even number of subintervals.
    dx = (upper - lower) / steps
    return (dx / 3) * (func(lower) + func(upper) +
                       math.fsum((4 if j % 2 else 2) * func(lower + j * dx)
                                 for j in range(1, steps)))


def projection():
    for d in range(1, 15):
        for m in range(0, 9):
            value = sum(cmath.exp(-2j * math.pi * m * b / d)
                        for b in range(d) if math.gcd(b, d) == 1)
            close("ramanujan", value, round(value.real))
            if not m:
                require("euler-phi",
                        round(value.real) == sum(math.gcd(b, d) == 1 for b in range(d)))
    # Z24-Z25 test with d(r) = e^-r, q(r) = e^(-2r).
    # Only finitely many primitive denominators are kept on both sides.
    for t, length in ((1.0, 8.0), (1.5, 13.0)):
        for m in (0, 1, 3):
            p = 2 * math.pi * m / length
            area = length * t
            for d in range(1, 5):
                reduced = [b for b in range(d) if math.gcd(d, b) == 1]
                ram = sum(math.cos(2 * math.pi * m * b / d) for b in reduced)
                def lhs(alpha):
                    terms = []
                    for b in reduced:
                        for shift in range(-8, 9):
                            r = d * math.hypot(t, length * (alpha - b / d - shift))
                            w = area / r
                            terms.append(w**2 * math.exp(-r) + w * math.exp(-2 * r))
                    return math.fsum(terms) * math.cos(2 * math.pi * m * alpha)
                def rhs(y):
                    r = math.hypot(t, y)
                    w = t / (d * r)
                    return (length * w**2 * math.exp(-d * r) +
                            w * math.exp(-2 * d * r)) * math.cos(p * y)
                close("fourier-unfold", integral(lhs, 0, 1, 512),
                      2 * ram * integral(rhs, 0, 52, 4096), 1e-10)
    # Z27 for a single atom at mass r, including its continuous companion.
    for d in range(1, 8):
        for r in (F(1, 3), F(1), F(7, 5)):
            for t in (F(1), F(5, 3), F(7)):
                require("double-scaling", (r + 1 / (d * t)) / d**3 ==
                        (d * r + 1 / t) / d**4)
                for e in (F(3, 4), F(1), F(2), F(11)):
                    cutoff = max(0, e - d * r) + (d * r if e >= d * r else 0)
                    require("cumulative-law", cutoff == e * (e >= d * r))


def add(a, b):
    out = [F(0)] * max(len(a), len(b))
    for poly in (a, b):
        for i, c in enumerate(poly):
            out[i] += c
    return out


def mul(a, b):
    result = [F(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            result[i + j] += ca * cb
    return result


def evaluate(poly, x):
    value = F(0)
    for c in reversed(poly):
        value = value * x + c
    return value


def cheb(j, a):
    base = [F(-1), 2 / a]
    p, q = [F(1)], base
    for _ in range(j):
        p, q = q, add(mul(mul([F(2)], base), q), mul([F(-1)], p))
    return p


def filters():
    for a in (F(1, 4), F(1, 2), F(2, 3)):
        for n in (2, 3, 5):
            for m in (2, 5):
                roots = [a, (1 + a) / 2, (1 + a) / 2, F(1)]
                b = cheb(n, a)
                p = cheb(m, a)
                for yi in roots:
                    bi = evaluate(b, yi)
                    require("outer-cheb", bi >= 1)
                    p = mul(p, mul([1 / (1 + bi)], add(b, [-bi])))
                p = mul(p, p)
                degree = 2 * (m + n * len(roots))
                require("poly-degree", len(p) == degree + 1)
                require("poly-norm", sum(map(abs, p)) <= (3 + 4 / a) ** degree)
                for yi in roots:
                    require("poly-zeros", evaluate(p, yi) == 0)
                for j in range(33):
                    require("poly-exterior", 0 <= evaluate(p, j * a / 32) <= 1)
    for j in range(1, 15):
        eps = 2 ** (-j)
        n = math.ceil(eps ** (-0.5))
        for pos in (0.25, 0.3, 0.4, 0.5):
            x = 2 * math.exp(eps * (1 - pos)) - 1
            v = math.acosh(x)
            derivative = (x + 1) * n * math.sinh(n * v) / math.sinh(v)
            require("edge-speed", derivative >= 1 / eps)
            require("edge-height", 1 <= math.cosh(n * v) < 30)
            require("edge-amplification", v >= math.sqrt(eps))


def fejer():
    # Shifted positive trigonometric windows used in Z38-Z40.
    def kernel(n, angle):
        if angle == 0:
            return 1.0
        return (math.sin(n * angle / 2) / (n * math.sin(angle / 2))) ** 2
    d = 80
    for power in range(4, 12):
        eps = 2 ** (-power)
        n = math.ceil(d / math.sqrt(eps))
        m = math.floor(0.28 / math.sqrt(eps))
        def theta(rel):
            return math.acos(2 * math.exp(-(1 + rel) * eps) - 1)
        center = theta(1.5)
        require("target-width", min(center - theta(1), theta(2) - center) > 1 / n)
        for j in range(41):
            phi = theta(1 + j / 40)
            rate = m * abs(math.sin(m * phi)) / math.sqrt(math.expm1((2 + j / 40) * eps))
            require("annulus-speed", 0.04 <= rate * eps <= 1)
            inside = center + (j - 20) / (20 * n)
            kc = (kernel(n, inside - center) + kernel(n, inside + center)) / 2
            require("annulus-inner", kc >= 0.25)
        for j in range(513):
            phi = math.pi * j / 512
            value = (kernel(n, phi - center) + kernel(n, phi + center)) / 2
            if phi < theta(1) or phi > theta(2):
                require("annulus-outer", value <= 1 / 16)
            if (j % 64) == 0:
                total = 1 / n + 2 / n * math.fsum(
                    (1 - i / n) * math.cos(i * center) * math.cos(i * phi)
                    for i in range(1, n))
                close("fejer-shift", total, value)
        # A square-root edge density exactly gives the required shell power.
        mass = 2 * (math.sqrt(2 * eps) - math.sqrt(eps))
        close("annulus-power", mass / math.sqrt(eps), 2 * (math.sqrt(2) - 1))


def compensation():
    for i in range(1, 9):
        y = F(i, 8)
        for s in (2, 3, 5, 10):
            n = 4 * s * 8
            r = sum(math.comb(s + j - 2, j) * (1 - y) ** j for j in range(n + 1))
            require("negative-binomial", y / 2 <= y**s * r <= y)
    for power in range(10, 22):
        r = 2 ** (-power)
        for bits in (10, 13, 16, 19):
            h = r / 2**bits
            left = 2 * math.atan(math.sqrt(math.expm1(2 * r)))
            right = 2 * math.atan(math.sqrt(math.expm1(2 * r + h)))
            center, width = (left + right) / 2, right - left
            require("small-interval", center < 0.1 and center / width >= 1000)
            start = center / (8 * width)
            target = math.ceil((start - math.pi / 2) / math.pi) * math.pi + math.pi / 2
            m = math.ceil(target / center)
            require("angle-choice", 1 / (8 * width) <= m <= 1 / (4 * width)
                    and math.pi / 3 <= m * center % math.pi <= 2 * math.pi / 3)
            for t in (0, 0.25, 0.5, 0.75, 1):
                v = math.expm1(2 * r + h * t)
                phi = 2 * math.atan(math.sqrt(v))
                rate = m * abs(math.sin(m * phi)) / math.sqrt(v)
                require("short-interval-speed", 0.05 <= h * rate <= 0.30)


def links():
    text = (HERE / "README.md").read_text(encoding="utf-8")
    numbers = list(map(int, re.findall(r"\\tag\{Z(\d+)\}", text)))
    require("formulae", numbers == list(range(1, 45)), numbers)
    for dest in re.findall(r"\]\(([^)]+)\)", text):
        if not dest.startswith(("https:", "http:")):
            require("links", (HERE / dest.split("#")[0]).is_file(), dest)


def main():
    for suite in (windows, poisson, scales, projection, filters, fejer, compensation, links):
        suite()
    for name in checks:
        print(name, checks[name], ("max_error=%.3g" % errors[name]) if name in errors else "")
    print("PASS", sum(checks.values()))


if __name__ == "__main__":
    main()

