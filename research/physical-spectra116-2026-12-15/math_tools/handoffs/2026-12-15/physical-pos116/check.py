"""Finite checks for the pressure and positive exponent argument, standard library only."""

import cmath
import math
import re
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path


total = 0


def verify(condition, details):
    global total
    if not condition:
        raise AssertionError(details)
    total += 1


def close(x, y, tol, label):
    err = abs(x - y) / max(1.0, abs(x), abs(y))
    verify(err <= tol, (label, x, y, err))
    return err


def exact_checks():
    # P3 with t <= 1/2 forces A'_+(t) <= 0.
    for j in range(1, 41):
        t = Q(j, 80)
        for k in range(31):
            p = Q(k, 30)
            q = Q(1)
            floor = max(p / t**2, p + (q - p) / t**2)
            verify(floor >= q / (2 * t**2), ("P3", t, p))
            verify(2 * q - floor <= 0, ("slope", t, p))
    # R7 removes the common plateau and gives exactly a nonnegative tilted sum.
    roots = [Q(2), Q(7, 6), Q(1), Q(1), Q(3, 5), Q(5, 11)]
    for plateau in (0, 17, 10**60):
        for t in range(4, 30):
            for d in (1, 2):
                def trace(v):
                    return plateau + sum(r**v for r in roots)

                z = trace(t) - 2 * trace(t - d) + trace(t - 2 * d)
                weights = [r**t * (1 - r**(-d)) ** 2 for r in roots]
                verify(sum(weights) == z > 0, ("tilt", plateau, t, d))
    # R2 of #85 bounds the movement of a whole fixed-width window.
    for x in range(3, 55):
        for q in (Q(1, 7), Q(1), Q(17, 5)):
            for r in (q / 4, q / 2, 3 * q / 4):
                for beta in (Q(0), Q(3)):
                    for err in (-1, 0, 1):
                        u = (q - r) * (x + 1) + beta - err
                        if u < 0:
                            continue
                        for m in (Q(x - 1, x), Q(x, x - 1)):
                            v = m * u
                            old = q * x + beta - v
                            bound = 1 + (q - r) + u / (x - 1)
                            verify(abs(old - r * x) <= bound, ("R10", x, q, r, beta, err))
                            verify(bound <= 1 + 3 * q + (beta + 1) / 2,
                                   ("uniform motion", x, q, r, beta, err))
    # R15 for four successive doublings, exact integer heat sums.
    for k in range(1, 16):
        a, b = Q(1, 4 * k), Q(1, 8 * k)
        verify(a**16 + b**16 <= (a + b)**16 <= Q(1, 2)**15 * (a + b), ("R15", k))
    # R16, R17 before the additive error.
    for b in (Q(1, 5), Q(1), Q(7, 3)):
        for i in range(1, 13):
            q = b * Q(i, 12)
            h = Q(15)
            for l in (Q(1), h / (2 * b), h / b, 2 * h / b, 3 * h / b):
                diff = max(h, b * l) - q * l - (1 - q / b) * h
                verify(diff >= 0 and (l != h / b or diff == 0), ("R17", b, q, l))
    # P2 smallness after any fixed offset, tested jointly on |d| <= floor(k/2).
    for k in range(2, 41):
        for d in range(-(k // 2), k // 2 + 1):
            q = Q(1, 16 ** (2 * k))
            bound = Q(1, 4 ** (k + d)) + 3 * q + 3 * (4 ** (k + d)) * q
            verify(bound <= 2 * Q(1, 2**k), ("R18 fixed shift", k, d))
    verify(Q(4 * 8 * 32, 32**4) == Q(1, 1024), "R23")
    # Lower Hellinger bound used in R22.
    for a in range(31):
        for b in range(31):
            lhs = Q((a - b) ** 2, 2)
            rhs = Q(a * a, 4) - Q(b * b, 2)
            verify(lhs - rhs == Q((a - 2 * b) ** 2, 4), ("R22", a, b))


GAMMA = math.pi / 12


def log_f(v):
    """Use the untransformed odd-mode product, including for complex arguments."""
    verify(v.real > 0, ("Re v", v))
    d = cmath.exp(-math.pi * v)
    p = d
    s = GAMMA * v
    while abs(p) > 1e-20:
        s += 2 * cmath.log(1 + p)
        p *= d * d
    return s


def stripped(t, l):
    # Invert both short arguments in the exact product model.
    return cmath.exp(log_f(t * l) + 2 * log_f(l / t))


def tilted(t, l, d=0.125):
    return stripped(t, l) - 2 * stripped(t - d, l) + stripped(t - 2 * d, l)


def shape_checks():
    inversion_error = 0.0
    for j in range(1, 101):
        for y in (0, 0.125, 0.5):
            z = j / 32 * (1 + 1j * y)
            inversion_error = max(inversion_error,
                                  close(log_f(z), log_f(1 / z), 8e-14, "odd modes"))
    a = lambda t: GAMMA * (t + 2 / t)
    b = lambda t: GAMMA * max(t, 1 / t)
    for i in range(1, 401):
        t = i / 40
        verify(a(t) - GAMMA * t / 2 >= 2 * GAMMA - 1e-14, ("smooth", i))
        verify(b(t) - GAMMA * t / 2 >= GAMMA / 2 - 1e-14, ("corner", i))
    # Time/space swap with two equal spectators, and the two leading pressures.
    for t in (0.5, 0.75, 1, 2, 3, 4):
        for l in (1, 1.5, 3, 6, 9):
            close(stripped(t, l), stripped(l, t), 2e-13, "axis swap")
            close(a(l), GAMMA * l + 2 * GAMMA / l, 2e-15, "product pressure")
            close(b(l), GAMMA * l, 2e-15, "sum pressure")
    # R8 and R11 tested at the analytic saddle, without subtracting two huge plateaux.
    for l in (64, 128, 256, 512):
        d = 0.125
        decay = a(2) - a(2 - d)
        close(tilted(2, l) / math.exp(l * a(2)), 1, 2.1 * math.exp(-decay * l), "R8")
        for h in (0.25, 0.5, 1.0):
            xi = h / math.sqrt(l)
            z = 2 + 1j * xi
            phi = tilted(z, l) / tilted(2, l) * cmath.exp(-1j * xi * GAMMA * l / 2)
            normal = math.exp(-GAMMA * h * h / 4)
            close(phi, normal, 0.5 / math.sqrt(l) + 3 * math.exp(-decay * l), "R11")
    print(f"maximum normalized inversion error = {inversion_error:.3g}")


def odd_coefficients(kmax):
    # [z^k] prod_{d odd} (1+z^d)^4, by its logarithmic derivative.
    deriv = [0] * (kmax + 1)
    for d in range(1, kmax + 1, 2):
        for r in range(1, kmax // d + 1):
            deriv[d * r] += (4 if r % 2 else -4) * d
    c = [1]
    for k in range(1, kmax + 1):
        numerator = sum(deriv[i] * c[k - i] for i in range(1, k + 1))
        verify(numerator % k == 0 and numerator >= 0, ("odd coefficient", k))
        c.append(numerator // k)
    # Independent finite products, including all four copies of each odd level.
    cap = min(kmax, 120)
    p = [1] + [0] * cap
    for d in range(1, cap + 1, 2):
        for _ in range(4):
            for k in range(cap, d - 1, -1):
                p[k] += p[k - d]
    verify(p == c[:cap + 1], "independent integer product")
    return c


def counts():
    lengths = (24, 48, 72, 96, 120, 144, 168, 192)
    c = odd_coefficients((lengths[-1] ** 2 + 2 + 2 * lengths[-1]) // 24)
    for l in lengths:
        lo = (l * l + 2 - 2 * l + 23) // 24
        hi = (l * l + 2 + 2 * l) // 24
        verify(all((lo <= k <= hi) == (abs(24 * k - l * l - 2) <= 2 * l)
                   for k in range(hi + 3)), ("window", l))
        # A large-axis excitation lowers lambda by at least pi L.
        verify(l*l + 2 - 12*l*l < 0, ("large mode", l))
        count = sum(c[lo:hi + 1])
        ratio = count * math.sqrt(l) * math.exp(-2 * GAMMA * l)
        verify(0.2 < ratio < 2, ("R2 sample", l, count, ratio))
        print(f"L={l:3d}  count={count}  scaled={ratio:.8f}")


def plateau_checks():
    coeffs = (1 / 64, 1 / 16, 1)
    for kind in ("product", "sum"):
        def ordinary(t):
            vals = [math.exp(log_f(t * c).real) for c in coeffs]
            return math.prod(vals) if kind == "product" else sum(vals)

        a, b, c, d = map(ordinary, (1, 2, 16.5, 32))
        lim = (a + d) / 2 - c
        verify(lim > 0, ("positive curvature", kind))
        for power in (24, 48, 72, 96):
            m = 10.0**power
            j = 0.5 * (math.log1p(a / m) + math.log1p(d / m)) - math.log1p(c / m)
            x = m * (1 + a / m) ** 2 / (1 + b / m)
            close(x * j, lim, 1e-9, ("absolute cost", kind))
            pressure = (3 if kind == "product" else 1) * GAMMA
            l = math.log(m) / pressure
            z = 3 * log_f(l).real if kind == "product" else log_f(l).real + math.log(3)
            top = GAMMA * (l + 2 / l) if kind == "product" else GAMMA * l
            ratio = (math.log(m) + math.log1p(math.exp(z - math.log(m))) - top) / math.log(m)
            close(ratio, 1 - GAMMA / pressure, 1.5 / math.log(m), ("valley", kind))


def moving_circle():
    # One spatial section with m zero exponents and finitely many outliers.
    # Decimal arithmetic retains the tiny J(T) at very large m.
    with localcontext() as ctx:
        ctx.prec = 140
        d = Decimal
        for multiplicity in (1, 4):
            for a in (d("0.03125"), d("0.5"), d("1.25")):
                for power in (3, 16, 48, 80):
                    m = d(10)**power

                    def z(t):
                        return m + multiplicity * (a * t).exp() + (a * t / 2).exp() + (-t).exp()

                    x = z(d(1)) ** 2 / z(d(2))
                    h = (d(2) + x).ln()
                    prev = d(0)
                    for tt in (2, 4, 8, 16, 32, 64, 128, 256, 512):
                        t = d(tt)
                        j = (z(d(1)).ln() + z(t).ln()) / 2 - z((t + 1) / 2).ln()
                        verify(prev <= j <= x.ln() / 2, ("circle monotonicity", a, tt))
                        prev = j
                        error = abs((1 + x * j).ln() - min(a * t, h))
                        verify(error <= 6 + 3 * t.ln(), ("R22 sample", a, tt, error))
                        if power == 80 and a == d("1.25") and tt == 64:
                            normalized = 2 * x * j * (-a * t).exp()
                            verify(abs(normalized - multiplicity) <= d("1e-14"),
                                   ("R26 sample", multiplicity, normalized))


def chebyshev():
    # T_m(2z-1) by the three-term recurrence. Check the exact 6m grid.
    prev, cur = [1], [-1, 2]
    for m in range(1, 21):
        coeff = [0] * (6 * m + 1)
        for i, ci in enumerate(cur):
            for j, cj in enumerate(cur):
                for shift, mult in ((0, 1), (2 * m, -2), (4 * m, 1)):
                    coeff[i + j + shift] += ci * cj * mult
        verify(len(cur) == m + 1 and coeff[-1] > 0, ("degree", m))
        verify(sum(coeff) == 0 and sum(i * a for i, a in enumerate(coeff)) == 0,
               ("double cancellation", m))
        verify(all(1 <= 1 + Q(i, 6 * m) <= 2 for i in range(len(coeff))),
               ("rational times", m))
        for z in (Q(1, 4), Q(7, 8), Q(1), Q(9, 8)):
            value = sum(a * z ** (6 * m + i) for i, a in enumerate(coeff))
            x = 2 * z - 1
            s, t = Q(1), x
            for _ in range(1, m):
                s, t = t, 2 * x * t - s
            verify(value == z ** (6 * m) * (1 - z ** (2 * m)) ** 2 * t**2,
                   ("integer polynomial", m, z))
        nex = [0] * (len(cur) + 1)
        for i, a in enumerate(cur):
            nex[i] -= 2 * a
            nex[i + 1] += 4 * a
        for i, a in enumerate(prev):
            nex[i] -= a
        prev, cur = cur, nex
    # Exponential rate of a single positive root in R29, on the logarithmic scale.
    for delta in (0.01, 0.1, 0.5, 1, 2):
        for m in (10**5, 10**6, 10**7):
            u = m * math.acosh(2 * math.exp(delta / (6 * m)) - 1)
            logw = u + math.log1p(math.exp(-2 * u)) - math.log(2)
            logv = delta + 2 * math.log(math.expm1(delta / 3)) + 2 * logw
            close(3 * logv**2 / (8 * m), delta, 0.013, ("R29", delta, m))


def links():
    page = Path(__file__).with_name("README.md")
    for link in re.findall(r"\]\(([^)]+\.md)\)", page.read_text(encoding="utf-8")):
        verify((page.parent / link).is_file(), ("missing link", link))


if __name__ == "__main__":
    exact_checks()
    shape_checks()
    counts()
    plateau_checks()
    moving_circle()
    chebyshev()
    links()
    print(f"{total} finite checks passed")
