"""Read-only finite checks for the mathematical handoff in README.md."""

from collections import Counter
from fractions import Fraction as F
from math import (
    ceil, comb, cos, e, exp, factorial, floor, fsum, gcd, isclose,
    log, log1p, pi, sin, sqrt,
)
from pathlib import Path
import cmath
import re


counts = Counter()


def verify(group, condition):
    if not condition:
        raise AssertionError(group)
    counts[group] += 1


def close(x, y, tol=1e-10):
    return isclose(x, y, rel_tol=tol, abs_tol=tol)


def integer_lattice():
    """The two oriented changes of basis, before taking absolute values."""
    for p in range(2, 79):
        for b in range(1, p):
            if gcd(b, p) != 1:
                continue
            a = pow(b, -1, p)
            k = (1 - b * a) // p
            length = F(7 * p, 11)
            width = F(5, 13)
            new1 = (k * length + a * b * length / p, a * width)
            new2 = (-b * length + p * b * length / p, p * width)
            check = (
                p * k + a * b == 1 and
                new1 == (length / p, a * width) and
                new2 == (0, p * width) and
                new1[0] * new2[1] - new1[1] * new2[0] == length * width
            )
            verify("integer_basis", check)

    for j in range(1, 60):
        for y in (F(4), F(3), F(15, 7)):
            t = 2 * j * y
            first = (y + y, y - y)
            other = (t - j * first[0], t - j * first[1])
            verify("diagonal", first == (2 * y, 0) and other == (0, t))
            verify("diagonal", first[0] * other[1] / 2 == y * t)
            first_inv = ((y - y) / 2, (y + y) / 2)
            other_inv = (-t / 2, t / 2 - j * first_inv[1])
            verify("diagonal", first_inv == (0, y) and other_inv == (-t / 2, 0))
            verify("diagonal", -first_inv[1] * other_inv[0] == y * t / 2)
            # A homogeneous example has H(y) = 1/y on both charts.
            for q0 in (F(0), F(1, 200), F(1, 100)):
                def original(length):
                    return q0 * length + 1 / length

                diamond = q0 * y / 2 + 1 / y
                verify("diagonal", original(y) / 2 < diamond < original(y / 2))

    verify("diagonal", F(1024, 16**5) == F(1, 1024))
    for xx in range(96, 129):
        x = F(xx, 32)
        rho = (x / 8) ** 2 + (x / 32) ** 2
        verify("diagonal", rho <= F(17, 64) and (1 + 3 * rho) / 2 <= F(115, 128))
    for mult, expected in ((F(3, 2), F(341, 384)), (F(2), F(115, 128))):
        for numer in range(18):
            rho = F(numer, 64)
            verify("area_slack", mult * rho + (1 - rho) / mult <= expected)
            for p in (2, 3, 15, 1001):
                for s in (F(3999, 1000), F(4), F(401, 100), F(7), F(729)):
                    for y in (F(399, 100), F(4), F(4001, 1000)):
                        z1 = min(mult * s, p * y)
                        bound = mult * y / 4 * (rho + (1 - rho) * (4 / z1)**2)
                        verify("area_slack", z1 >= 4 and bound <= F(91, 100))


def wall_observables():
    # A non-negative amplitude R = I_h + [a Pi + b(I-Pi)] in direct sum.
    # On the active cycle the plane translations permute the second argument.
    for size in range(3, 14):
        for h in (2, 31, 2**90):
            for a, b in ((F(7, 4), F(1, 4)), (F(2), F(4, 3))):
                row = [b * (i == 0) + (a - b) / size for i in range(size)]
                z0 = h + size * sum(v * v for v in row)
                row_square = [sum(row[k] * row[(j - k) % size] for k in range(size))
                              for j in range(size)]
                z2 = h + size * sum(v * v for v in row_square)
                verify("wall_rank", z0 == h + a**2 + (size - 1) * b**2)
                verify("wall_rank", z2 == h + a**4 + (size - 1) * b**4)
                pmax = a**2 / z0
                verify("wall_pmax", pmax * z0**2 >= z2)
                for k in (2, 3, 7, 39):
                    trace_power = (h + a**(2*k) + (size-1)*b**(2*k)) / z0**k
                    verify("wall_pmax", pmax**k <= trace_power <= pmax**(k - 1))
                entry_square = h + size * sum(v**4 for v in row)
                verify("wrong_wall_square", entry_square != z2)
                for step in range(1, size):
                    zd = h + size * sum(x * row[(i + step) % size] for i, x in enumerate(row))
                    affinity = zd / z0
                    rank = z0**2 / z2
                    norm_difference = size * sum((x - row[(i + step) % size])**2
                                                 for i, x in enumerate(row)) / z0
                    verify("wall_rank", norm_difference == 2 * (1 - affinity))
                    verify("wall_rank", rank * (1 - affinity) ==
                           z0 * (z0 - zd) / z2 == z0 * size * b**2 / z2)
                    verify("wall_pmax", (1 - affinity) / pmax == size * (b / a)**2)
                    if 2 * step == size:
                        odd_heat = (size // 2) * (b / a)**2
                        verify("wall_pmax", (1 - affinity) / pmax == 2 * odd_heat)
    # Synthetic scalar powers for the uniform asymptotic identity EX11b.
    for n in (1, 2, 4, 15, 50, 150, 500):
        for u in (0, n, 2 * n - 1, 2 * n, 3 * n, 4 * n, 4 * n + 1, 8 * n, 60 * n):
            h = 2**u
            z0, z2, zd = h + 2**(4 * n), h + 2**(2 * n), h + 2**n
            y = F(z0 * (z0 - zd), z2)
            expected = 2 ** (4 * n + max(4 * n, u) - max(2 * n, u))
            verify("wall_rate", F(1, 4) <= (1 + y) / expected <= F(4))
            pmax = F(2**n, z0)
            deficit = F(z0 - zd, z0)
            y_star = deficit / pmax
            verify("wall_pmax_rate", 1 + y_star == 2**(3 * n))
            verify("wall_pmax_rate", 1 <= y_star <= y)
            if u >= 60 * n:
                # Replacing pmax**(-1) with pmax**(-9/10) erases the signal.
                verify("wall_pmax_slow", deficit**10 / pmax**9 < F(1, 2**(25*n)))
            if u >= 8 * n:
                verify("wall_rate", F(z0 - zd, z0) <= F(1, 2**(4 * n)) and y > 2**(3 * n))


def binary_wall_games():
    # A symmetric non-negative stochastic R with positive spectrum and
    # non-uniform row norms.  Translation permutes each orbit cyclically.
    for size in (2, 3, 4, 6):
        for blocks in (2, 3):
            states = range(size * blocks)
            base = [1 + i // size for i in states]
            scale = 2 * blocks * sum(base)
            matrix = [[F(base[i] * base[j], scale) +
                       (i == j) * (1 - F(base[i] * sum(base), scale))
                       for j in states] for i in states]
            norms = [sum(x*x for x in row) for row in matrix]
            z = sum(norms)
            verify("wall_games", len(set(norms)) > 1 and all(sum(r) == 1 for r in matrix))
            square = [[sum(x*y for x, y in zip(one, two)) for one in matrix] for two in matrix]
            purity = sum(v*v for row in square for v in row) / z**2
            pmax = 1 / z
            residual = overlap = F(0)
            for i in states:
                for j in states:
                    # The common pair weight norms[i]*norms[j]/z**2 has
                    # already been included in these inhomogeneous densities.
                    for a, b in zip(matrix[i], matrix[j]):
                        p, q = norms[j] * a*a, norms[i] * b*b
                        residual += 2 * p*q / (p + q)
                        overlap += min(p, q)
            residual /= z**2
            overlap /= z**2
            verify("wall_games", purity <= residual <= pmax)
            verify("wall_games", residual / 2 <= overlap <= residual)
            for step in range(1, size):
                def shift(j):
                    return j // size * size + (j + step) % size
                gain = deficit = F(0)
                for row in matrix:
                    for j in states:
                        a, b = row[j], row[shift(j)]
                        gain += (a*a - b*b)**2 / (a*a + b*b)
                        deficit += (a - b)**2
                gain /= 2 * z
                deficit /= 2 * z
                verify("wall_games", 0 < deficit <= gain <= 2 * deficit)
                verify("wall_games", deficit / pmax <= gain / residual <= 2 * deficit / purity)
                verify("wall_games", deficit / pmax <= gain / overlap <= 4 * deficit / purity)


def sparse_tests():
    x = F(4)
    for beta in (F(101, 100), F(5, 4), F(3, 2), F(2)):
        factor = F(17, 64) + F(47, 64) / beta**2
        for j in (40, 200, 821, 8192):
            for den in range(2, int(F(j) / (x * beta)) + 1):
                small = min(F(j, den), den*x)
                verify("sparse_rate", beta*x <= small and small**2 <= j*x)
                for rho in (F(0), F(1, 8), F(17, 64)):
                    verify("sparse_rate", rho + (1-rho)*(x/small)**2 <= factor < 1)
    for k in (1, 2, 3, 5, 8, 21):
        for q in range(2, 15):
            # Shifts of a finite nonnegative amplitude. Include ties.
            row = [F((i**2 + 3*k) % (2*k + 1) + 1) for i in range(q)]
            z = sum(a*a for a in row)
            bayes = 1 - max(a*a for a in row) / z
            affinities = [sum(a * row[(i+j) % q] for i, a in enumerate(row)) / z
                          for j in range(1, q)]
            verify("sparse_bayes", bayes <= sum(affinities)/2 <=
                   (q-1)*max(affinities)/2)
    # Half-turn. The two scales reflect the cost of the dual traced remainder.
    for j in (1, 4, 128, 256, 4096):
        for a in (1, 2, 3, 10):
            if 2**(13*j) >= 2*(a+1)*(1+j)**2:
                delta = 2**(128*j) - a*(1+j)**2*2**(115*j) - (1+j)
                verify("sparse_dual", delta >= 2**(128*j-1))


def microscopic_shift():
    # Exact finite ratios for angle folding and the sharp finite-band constant.
    for level in range(3, 13):
        m = (level+3) * factorial(level)
        n = (level**2+1) * factorial(level)
        for a in range(1, level+1):
            for b in range(1, level+1):
                q = m*b // a
                verify("folded_labels", q*a == m*b and m*n == q*(n*a//b))
                for x in (m*n + 3, -(m*n)**2 + 5, (m*n)**4 + 17):
                    representative = (x + m*n//2) % (m*n) - m*n//2
                    verify("folded_labels", x % q == representative % q)
    for k in (1, 2, 3, 7, 26, 64, 128):
        f = [sin((j + 1)*pi/(k + 1)) for j in range(k)]
        rho = sum(a*b for a, b in zip(f, f[1:])) / sum(x*x for x in f)
        verify("short_shift", close(rho, cos(pi/(k+1))))
        verify("short_shift", abs((1-rho)*k**2 - pi**2/2) <= 12/k)

    # EX13h on one orbit.  Clip amplitudes before reading their Fourier modes.
    for length in (8, 16, 32, 64, 128):
        raw = [
            [1 + cos(2*pi*j/length) for j in range(length)],
            [abs(sin(2*pi*j/length)) for j in range(length)],
            [float((7*j**2+2*j) % 13) for j in range(length)],
            [float(j == 0) for j in range(length)],
        ]
        for h, u in enumerate(raw):
            normalization = sqrt(fsum(v*v for v in u)/length)
            u = [v/normalization for v in u]
            gain = energy = 0.0
            for j, a in enumerate(u):
                b = u[j-1]
                gain += (a*a-b*b)**2/(a*a+b*b) if a or b else 0
                energy += (a-b)**2
            gain *= length/2
            energy *= length
            verify("step_brier", energy/2 - 1e-10 <= gain <= energy + 1e-10)
            if h == 0:
                # For u=1+cos, put t at an edge midpoint and a=pi/N.
                # 1+cos(a)cos(t) >= cos(a)(1+cos(t)), so the relative
                # loss is at most tan(a)**2 * E(1-cos(t))**2/E sin(t)**2.
                a = pi/length
                verify("step_brier", abs(gain/energy - 1) <= 3*(sin(a)/cos(a))**2)
            jumps = max(abs(a-u[j-1]) for j, a in enumerate(u))
            for eta in (0.15, 0.7):
                v = [max(0, a-eta) for a in u]
                eng = length*sum((a-v[j-1])**2 for j, a in enumerate(v))
                verify("step_clip", gain + 1e-10 >= (1 - jumps**2/(2*eta**2))*eng)
                spec = [abs(sum(t*cmath.exp(-2j*pi*j*m/length) for j, t in enumerate(v)) /
                            length)**2 for m in range(length)]
                verify("step_clip", close(eng, sum(4*length**2*sin(pi*m/length)**2*p
                                                   for m, p in enumerate(spec))))
                for q in (2, 4, 8):
                    folded = sum(4*length**2*sin(pi*min(m%q, -m%q)/length)**2*p
                                 for m, p in enumerate(spec))
                    verify("step_clip", folded <= eng + 1e-8)


def window_certificate():
    """Rational enclosure of the exact continuum threshold EX13l."""
    def atan_partial(denominator, last):
        return sum(F((-1)**i, (2*i+1)*denominator**(2*i+1)) for i in range(last+1))

    # Machin identity, verified by tangent addition. The angles 2 atan(1/5)
    # and 4 atan(1/5) are positive and less than pi/2.
    angle = F(1, 5)
    for _ in range(2):
        verify("window_pi", 0 < angle < 1)
        angle = 2*angle/(1-angle**2)
    verify("window_pi", (angle-F(1,239))/(1+angle/239) == 1)
    lo_pi = 16*atan_partial(5, 19) - 4*atan_partial(239, 8)
    hi_pi = 16*atan_partial(5, 20) - 4*atan_partial(239, 7)
    verify("window_pi", 3 < lo_pi < hi_pi < 4 and hi_pi-lo_pi < F(1,10**26))

    def kernel_coefficient(r):
        return F((-4)**r, factorial(2*r)*(2*r+1)*(2*r+3))

    # k = 2. Both matrix entries are positive. Upper Taylor sum for H_2(2).
    theta = F(4, 3)/lo_pi + 4*sum(kernel_coefficient(r) for r in range(15))/lo_pi
    verify("window_two", 1-theta > F(298,1000))

    trial = [10**18, -345181267340406067, 45167125857960277, -3156922921545735,
             137704501387051, -4108903836514, 89164723052, -1470473200,
             19052208, -199045, 1712, -12]
    minimum = trial[0] - sum(map(abs, trial[1:]))
    verify("window_positive", minimum > 0)
    for r in range(1, 18):
        verify("window_series", 4*abs(kernel_coefficient(r+1)/kernel_coefficient(r)) ==
               F(16, (2*r+2)*(2*r+5)) < 1)

    def comparison(last, denominator, sign):
        b = trial + [0]*(last+1-len(trial))
        moments = [sum(F(2*coeff, 2*r+2*j+1) for j, coeff in enumerate(b))
                   for r in range(last+1)]
        coeffs = []
        for j in range(last+1):
            c = sum(kernel_coefficient(r)*comb(2*r, 2*j)*moments[r-j]
                    for r in range(j, last+1))
            coeffs.append(4*c/denominator)
        lam = coeffs[0]/b[0]
        radius = sum(abs(c-lam*weight) for c, weight in zip(coeffs,b))/minimum
        verify("window_residual", 0 <= radius < F(4,10**18))
        return lam + sign*radius

    lower = 1 - comparison(14, lo_pi, 1)
    upper = 1 - comparison(15, hi_pi, -1)
    verify("window_constant", F(32619217904959758,10**17) < lower < upper <
           F(32619217904959759,10**17))
    print("EX13l outward rounded at 1e-17", floor(lower*10**17), ceil(upper*10**17))

    # Take J=2*pi*radius.  The cutoff, the half-turn and all frequencies are exact.
    for radius in (2, 7, 19, 90):
        for h in (1, 10**120):
            weights = {m: F(2*m*m + 3, 1+m**4)
                       for m in range(-2*radius, 2*radius+1)}
            weights[0] += h
            z = sum(weights.values())
            odd = sum(w for m,w in weights.items() if m%2)
            shift = sum(w*(-1 if m%2 else 1) for m,w in weights.items())/z
            low = sum(w*(1-F(m*m, radius**2)) for m,w in weights.items()
                      if m%2 and abs(m) <= radius)/z
            direct = sum(w*min(1,F(m*m,radius**2)) for m,w in weights.items() if m%2)/odd
            verify("window_odd", 2*odd == z*(1-shift) and 1-2*low/(1-shift) == direct)


def coefficients(n, first):
    terms = [0] * (n + 1)
    for j in range(first, n + 1):
        for k in range(j, n + 1):
            terms[k] += comb(n, j) * comb(n - j, k - j) * (-1) ** (k - j)
    return terms


def value(terms, v):
    total = 0
    for c in reversed(terms):
        total = total * v + c
    return total


def bernstein_tail(n, first, v):
    return sum(comb(n, j) * v**j * (1 - v) ** (n - j) for j in range(first, n + 1))


def exp_upper(t):
    """A rational upper bound for exp(-t), for t > 0."""
    return (1 + t / 64) ** (-64)


def finite_differences():
    extreme = False
    for n in (8, 17, 36, 72, 99, 128):
        for level in (F(1, 2), F(1, 4), F(1, 8)):
            r = level / 256
            start = ceil(n * level / 2)
            terms = coefficients(n, start)
            for k in range(start, n + 1):
                expected = comb(n, k) * comb(k - 1, start - 1) * (-1) ** (k - start)
                verify("rational_filter", terms[k] == expected)
            cost = value([abs(c) for c in terms], r)
            unsigned_expansion = sum(
                comb(n, j) * r**j * (1 + r) ** (n - j) for j in range(start, n + 1)
            )
            verify("rational_filter", cost <= unsigned_expansion <= exp_upper(n * level / 4))
            verify("wrong_weight", sum(map(abs, terms)) > 1)
            for v in [F(0), r, level / 16, level, (1 + level) / 2, F(1), F(5, 4), F(2)]:
                y = value(terms, v)
                verify("rational_filter", y == bernstein_tail(n, start, v))
                if 0 <= v <= level / 16:
                    verify("rational_filter", 0 <= y <= exp_upper(n * level / 4))
                if level <= v <= 1:
                    verify("rational_filter", 0 <= 1 - y <= exp_upper(n * level / 8))
                if v > 1:
                    verify("rational_filter", abs(y) <= (2 * v) ** n)
                    extreme |= y < 0 or y > 1
    verify("wrong_weight", extreme)

    # At a = log 2, d = 8, D = 10, a root mu = -u*T is filtered at v=2**(u-10).
    # The weights at x are rational. Work per residue instead of rounding roots of unity.
    for n in (16, 32, 64, 96):
        terms = coefficients(n, ceil(F(n, 8)))
        r = F(1, 1024)
        weights = [(u, F(1) if u in (-1, 0, 4, 8, 9, 10) else F(1, 2 ** (8 * n)))
                   for u in (-1, 0, 4, 5, 6, 7, 8, 9, 10, 11, 12)]
        for residue in range(4):
            cells = [(u, w) for u, w in weights if u % 4 == residue]
            shifted = [sum(w * F(2) ** (u * k) for u, w in cells) for k in range(n + 1)]
            observed = sum(c * r**k * shifted[k] for k, c in enumerate(terms))
            target = sum(w * value(terms, r * F(2) ** u) for u, w in cells)
            verify("exact_thermal_stencil", observed == target)
            actual_band = sum(w for u, w in cells if 8 <= u <= 10)
            bound = (6 * exp_upper(F(n, 32)) + F(5, 2 ** (5 * n)))
            verify("exact_thermal_stencil", abs(observed - actual_band) <= bound)
        # A large common plateau is removed exactly by differencing first.
        h = 2**(12 * n)
        readings = {k: h + sum(w * F(2) ** (u * k) for u, w in weights)
                    for k in range(-2, n + 1)}
        differenced = sum(c * r**k * (readings[k] - 2 * readings[k - 1] + readings[k - 2])
                          for k, c in enumerate(terms))
        filtered = sum(w * (1 - F(2)**(-u))**2 * value(terms, r * F(2)**u)
                       for u, w in weights)
        verify("differenced_filter", differenced == filtered)
        leak = h * value(terms, r)
        verify("differenced_filter", leak > 2**n)


def characteristic_resolution():
    """Binomial example EX12a, with a finite exact histogram."""
    for t in (4, 6, 8, 10, 12, 14, 16, 18):
        n = t**3
        weights = {}
        w = comb(n, n // 2)
        for k in range(t * t + 1):
            if k:
                w = w * (n // 2 - k + 1) // (n // 2 + k)
            weights[k] = weights[-k] = w
        total = sum(weights.values())
        missing = F(2**n - total, 2**n)
        verify("binomial_resolution", 0 < missing <= 2 * exp_upper(F(2 * t)))
        for k in range(0, t * t + 1, t):
            verify("binomial_resolution", weights[k] == comb(n, n // 2 + k))

        # Resolve mu at multiple widths. A fair sign makes the two candidate labels exact.
        for q in sorted({t, max(2, t // 2), max(2, t // 3)}):
            for width in (F(1, t), F(2, t), F(1, 2), F(1)):
                joint = {}
                for k, w in weights.items():
                    cell = floor((F(k, t) - 2 * t) / width + F(1, 2))
                    row = joint.setdefault(cell, Counter())
                    row[k % q] += w
                    row[-k % q] += w
                best = F(sum(max(row.values()) for row in joint.values()), 2 * total)
                verify("energy_lists", best <= min(1, F(6, q) / width))
                if width == 1 / F(t):
                    verify("energy_lists", all(len(row) <= 2 for row in joint.values()))
            # Check the exact untruncated complex formula, and direct truncated transform.
            for l in range(1, q):
                theta = 2 * pi * l / q
                for z in (0j, 0.125j, -0.125 + 0j, 0.06 - 0.08j):
                    for sign in (-1, 1):
                        zz = (z / t + 1j * sign * theta) / 2
                        verify("complex_bound", abs(cmath.cosh(zz)) ** 2 <= 1 - 3 / (t * t))
                        full = cmath.exp(-2 * t * z) * cmath.cosh(zz) ** n
                        raw = sum((w / total) * cmath.exp(z * (k / t - 2 * t) + sign * 1j * theta * k)
                                  for k, w in weights.items())
                        bound = (sqrt(2) * exp(-t + t / 4 + t / 256))
                        verify("complex_bound", abs(raw * (1 - float(missing)) - full) <= bound + 2e-12)
                        verify("complex_bound", abs(raw) <= exp(-0.5 * t))

        # Finite, sampled version of the positive functions in EX12b.
        def sinc(v):
            return sin(v) / v if v else 1

        def kernel(v):
            u = v / 40
            return (sinc(u)**2 + sinc(u + pi / 2)**2) / 2

        for offset in (-1, 0, 2, 5):
            for power in (1, 2):
                vals = [0.0] * t
                for k, w in weights.items():
                    coef = (w / total) * kernel(k / t - offset)**power / 2
                    vals[k % t] += coef
                    vals[-k % t] += coef
                err = max(abs(x - fsum(vals) / t) for x in vals)
                verify("kernel_residues", err <= 4 * exp(-t) + 1e-13)


def finite_zero_count():
    # A family g with real roots in [1,2] and a known derivative majorant.
    for n in (4, 8, 12, 20, 32):
        roots = [F(n + 1 + i, n + 1) for i in range(1, n + 1)]
        terms = [F(1)]
        for r in roots:
            tt = [F(0)] * (len(terms) + 1)
            for j, c in enumerate(terms):
                tt[j] += c
                tt[j + 1] -= c / r
            terms = tt
        verify("exact_rolle", all(value(terms, z) == 0 for z in roots))
        # The first and last zeros of each derivative have opposite or equal endpoint signs.
        derivative = terms
        for j in range(n + 1):
            endpoint = value(derivative, F(0))
            verify("exact_rolle", ((-1) ** (n - j)) * endpoint == value(derivative, F(3)))
            verify("exact_rolle", abs(endpoint) <= n**j)
            derivative = [(k + 1) * c for k, c in enumerate(derivative[1:])]
        moments = [n**j + factorial(j) for j in range(n + 1)]
        check_moment_inequality(moments)
        # Check the interpolation subtraction with nonzero signed input errors.
        points = [(-1) ** k * F(1, 3 ** (8 * n)) for k in range(n)]
        interp = [F(0)] * n
        for idx, x in enumerate(roots):
            # Q(z)=g(z)/(z-x), computed by synthetic division.
            poly = [F(0)] * n
            poly[-1] = terms[-1]
            for k in range(n - 2, -1, -1):
                poly[k] = terms[k + 1] + x * poly[k + 1]
            factor = points[idx] / value(poly, x)
            for k in range(n):
                interp[k] += factor * poly[k]
        verify("exact_rolle", [value(interp, x) for x in roots] == points)
        verify("exact_rolle", sum(abs(c) * 3**k for k, c in enumerate(interp)) < 1 / F(4)**n)


def check_moment_inequality(moments):
    for j in range(1, len(moments) - 1):
        verify("carleman", moments[j]**2 <= moments[j - 1] * moments[j + 1])
    left = sum(exp(-log(v) / j) for j, v in enumerate(moments) if j)
    right = 2 * e * sum(x / y for x, y in zip(moments, moments[1:]))
    verify("carleman", left <= right)



def rectangular_filter(values, length):
    """Exact integer convolution with the indicator of [0,length)."""
    out = []
    tmp = 0
    for i in range(len(values) + length - 1):
        if i < len(values):
            tmp += values[i]
        if i >= length:
            tmp -= values[i - length]
        out.append(tmp)
    return out


def tilted_law(base, t, bias):
    # base contains (absolute clipped momentum, probability).
    relative = [(p * bias * sign, sign * p / t, w / 2)
                for p, w in base for sign in (1, -1)]
    top = max(s for s, _, _ in relative)
    shifted = [w * exp(s - top) for s, _, w in relative]
    total = fsum(shifted)
    log_sum = log(total) + top
    mean = fsum(x * m for x, (_, m, _) in zip(shifted, relative)) / total
    entropy = fsum(x * log((x / total) / w)
                   for x, (_, _, w) in zip(shifted, relative) if x > 0) / total
    verify("entropy_duality", close(log_sum / t, bias * mean - entropy / t))
    return log_sum, mean, entropy / t


def moment_pressure():
    results = []
    for t in (32, 64, 96, 128):
        coeffs = [1]
        for q in range(2, t // 4 + 1):
            coeffs = rectangular_filter(rectangular_filter(coeffs, q), q)
        middle = len(coeffs) // 2
        total = sum(coeffs)
        for q in range(2, t // 4 + 1):
            verify("node_zeros", all(sum(coeffs[j::q]) * q == total for j in range(q)))
        for r in range(2, t // 8 + 1):
            for b in range(1, r):
                subtotal = sum(coeffs[(middle + b) % r::r])
                for q in range(2, t // (4 * r) + 1):
                    for label in range(q):
                        start = (middle + b + r * label) % (r * q)
                        verify("conditional_labels", sum(coeffs[start::r * q]) * q == subtotal)
        for div in (64, 128):
            # min(|P|, VT) = 2*pi/t * min(|m|, t*t/div).
            cap = t * t // div
            clipped = Counter()
            for j, w in enumerate(coeffs):
                clipped[min(abs(j - middle), cap)] += w
            verify("tail_switch", 0 < clipped[cap] < total)
            moments = [sum(w * m**k for m, w in clipped.items()) for k in range(t + 1)]
            check_moment_inequality(moments)
            roots = [exp((log(x) - log(total)) / k) * 2 * pi / t
                     for k, x in enumerate(moments) if k]
            for x, y in zip(roots, roots[1:]):
                verify("moment_roots", x <= y * (1 + 1e-12))
            cost = fsum(1 / m for m in roots)
            base = [(2 * pi * m / t, w / total) for m, w in clipped.items()]
            # Deleting the far tail gives an incorrect zero set at a reciprocal node.
            q = t // 4
            truncated = fsum(w * cos(t * p / q) for p, w in base if p < 2 * pi * cap / t)
            verify("tail_switch", abs(truncated) > 1e-13)
            grid = [0.0] + [i / 20 for i in range(1, 61)]
            logvals = []
            slopes = []
            for gamma in grid:
                lmgf, mean, kl = tilted_law(base, t, gamma)
                logvals.append(max(0, lmgf))
                if mean > 1e-10:
                    slopes.append((mean, kl / mean))
                for k, m in enumerate(roots, start=1):
                    if gamma and lmgf <= k:
                        verify("mgf_envelope", m <= 2 * k / gamma + 1e-12)
                harmonic = fsum(1 / k for k in range(1, t + 1) if k >= max(0, lmgf))
                verify("mgf_envelope", max(0, log(t / (1 + max(0, lmgf)))) <= harmonic + 1e-11)
            for (x, p), (y, q) in zip(slopes, slopes[1:]):
                verify("entropy_slopes", x <= y + 1e-12 and p <= q + 1e-12)
            for lmgf, gamma in zip(logvals, grid):
                for u, price in slopes:
                    if gamma <= price:
                        verify("entropy_slopes", lmgf / t <= gamma * u + 1e-11)
            integral = fsum((b - a) * max(0.0, log(t / (1 + f)))
                            for a, b, f in zip(grid, grid[1:], logvals[1:]))
            verify("mgf_envelope", integral <= 2 * cost)
            results.append((t, div, round(cost, 6), round(integral, 6)))
    return results


def physical_circle():
    """A finite circle with nonnegative amplitude, including a negative control."""
    size = 2520
    t = 20
    scales = []
    for n, power in ((12, 1.5), (24, 2.0), (48, 3.0)):
        delta = t / size
        lens = [max(1, round(0.45 / delta))]
        for j in range(1, n + 1):
            for L in (log(j), log(n / j)):
                lens.append(max(1, round(0.24 / (j * (1 + L)**power * delta))))
        coeffs = [1]
        for k in lens:
            coeffs = rectangular_filter(coeffs, k)
        norm = sum(c * c for c in coeffs)
        first_moment = sum(coeffs)
        # Translating the wall in real space is a cyclic permutation.
        padded = coeffs + [0] * (size - len(coeffs))
        verify("positive_circle", 1 < len(coeffs) < size // 10)
        for q in range(2, 11):
            for l in range(1, q):
                shift = l * size // q
                verify("positive_circle", sum(c * padded[(j + shift) % size]
                                              for j, c in enumerate(coeffs)) == 0)
        verify("positive_circle", sum(c * padded[j + 1] for j, c in enumerate(coeffs)) > 0)
        marked = []
        for j in range(size):
            m = j if 2 * j <= size else j - size
            x = pi * m / size
            amp = 1.0
            if j:
                for k in lens:
                    if k > 1:
                        amp *= sin(x * k) / (k * sin(x))
            marked.append(amp**2 * first_moment**2 / (size * norm))
        verify("positive_circle", close(fsum(marked), 1))
        for q in range(2, 11):
            for l in range(q):
                verify("positive_circle", close(fsum(marked[l::q]), 1 / q))
        scales.append((n, len(coeffs), round(norm / first_moment**2, 7)))
    return scales


def width_count():
    # Lower bound for both families of resolving factors in EX19.
    for power in (1.25, 1.5, 2, 3):
        c = 1 / 8
        scale = 0.1
        while scale * (1 + log(2 / scale) + power)**power > c / 4:
            scale /= 2
        for n in (2, 40, 64, 150, 400, 1000):
            lengths = [
                [c / (j * (1 + log(j))**power) for j in range(1, n + 1)],
                [c / (j * (1 + log(n / j))**power) for j in range(1, n + 1)],
            ]
            for part in lengths:
                verify("log_widths", 0 < fsum(part) <= c * (3 + 2 / (power - 1)))
        for n in (10**6, 10**12, 10**19):
            for f in (0.00001, 0.001, 0.01, 0.1, 0.5, 1.0):
                p = n * f
                large = int(scale * p / (1 + log1p(p))**power)
                if large >= 1:
                    verify("log_widths", p * c / (large * (1 + log(large))**power) >= 4)
                s = scale * p / (1 + log(n / p))**power
                for j in (ceil(s / 2), floor(3 * s / 4), floor(s)):
                    if 1 <= j <= s and j >= s / 2:
                        verify("log_widths", p * c / (j * (1 + log(n / j))**power) >= 4)
        # A family of finite transform bounds for the entropy price construction.
        for gamma in (0.001, 0.02, 0.1, 0.5):
            for i in range(161):
                v = exp(-i / 4)
                b = (1 + log(2 / v))**power
                lhs = gamma * v - v / b
                rhs = 2 * gamma * exp(1 - (1 / gamma)**(1 / power))
                verify("flat_bias", lhs <= rhs + 1e-14)


def local_references():
    path = Path(__file__).resolve().with_name("README.md")
    source = path.read_text(encoding="utf-8")
    verify("document", "0.32619217904959758 < 1-L_2(4,1) < 0.32619217904959759" in source)
    tags = re.findall(r"\\tag\{(EX[0-9]+[a-z]?)\}", source)
    expected = {"EX" + str(i) for i in range(1, 22)} | {"EX12" + c for c in "abcd"}
    expected |= {"EX11" + c for c in "abcdefg"} | {"EX13" + c for c in "abcdefghijklm"}
    verify("document", set(tags) == expected and len(tags) == len(expected))
    for left, right in ((r"\[", r"\]"), (r"\(", r"\)")):
        verify("document", source.count(left) == source.count(right))
    # A standalone handoff can be replayed without the sibling source directory.
    if len(path.parents) >= 4 and (path.parents[3] / "RESEARCH_CYCLE.md").is_file():
        for link in re.findall(r"\]\((\.\./[^)]+)\)", source):
            verify("relative_links", (path.parent / link).is_file())


def main():
    integer_lattice()
    wall_observables()
    binary_wall_games()
    sparse_tests()
    microscopic_shift()
    window_certificate()
    finite_differences()
    characteristic_resolution()
    finite_zero_count()
    print("T, cap denominator, sum of inverse moments, bias integral (lower sums)")
    for result in moment_pressure():
        print(*result)
    print("circle factors, support cells, squared norm", physical_circle())
    width_count()
    local_references()
    for group, count in sorted(counts.items()):
        print(group, count)
    print("finite checks passed", sum(counts.values()))


if __name__ == "__main__":
    main()

