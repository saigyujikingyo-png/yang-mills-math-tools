"""Offline algebra, geometry and quadrature checks for the Z22--Z44 audit and ZE1--ZE42."""
from __future__ import annotations

import cmath
from fractions import Fraction as F
from functools import lru_cache
import math as M
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
counts: dict[str, int] = {}
errors: dict[str, float] = {}


def verify(name, condition, *data):
    if not condition:
        raise AssertionError((name, *data))
    counts[name] = counts.get(name, 0) + 1


def close(name, value, target, tol=4e-12):
    error = abs(value - target) / max(1.0, abs(target))
    errors[name] = max(errors.get(name, 0), error)
    verify(name, error <= tol, value, target, error)


def check_page():
    body = (HERE / "README.md").read_text(encoding="utf8")
    tags = list(map(int, re.findall(r"\\tag\{ZE(\d+)\}", body)))
    verify("page", tags == list(range(1, 43)), tags)
    for url in re.findall(r"\]\(([^)\s]+\.md)\)", body):
        verify("page", (HERE / url).is_file(), url)
    for start, end in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        verify("page", body.count(start) == body.count(end), start)
    verify("page", not any(c in body for c in ["無", "窮", "；"]))


@lru_cache(None)
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@lru_cache(None)
def mu(n):
    return 1 if n == 1 else -sum(mu(d) for d in divisors(n) if d < n)


@lru_cache(None)
def ram(d, m):
    return sum(k * mu(d // k) for k in divisors(d) if m % k == 0)


def winding():
    for d in range(1, 42):
        for m in range(-8, 42):
            raw = sum(cmath.exp(-2j * M.pi * (m * b % d) / d)
                      for b in range(d) if M.gcd(b, d) == 1)
            close("Ramanujan", raw, ram(d, m), tol=8e-14)
    # T(qt) is represented by the formal dilation symbol q for a unit input T.
    for k in range(1, 60):
        restore = sum(F(mu(d), d) * F(ram(k // d, 0), (k // d)**2)
                      for d in divisors(k))
        verify("dilation inverse", restore == F(mu(k), k**2), k)
        back = sum(F(mu(d), d**2) * F(1, (k // d)**2) for d in divisors(k))
        verify("dilation inverse", back == int(k == 1), k)
        for m in range(-3, 37):
            right = sum(F(mu(k // d), d * (k // d)**2)
                        for d in divisors(k) if m % d == 0)
            verify("dilation inverse", right == F(ram(k, m), k**2), m, k)
    for end in range(2, 30):
        primitive = {j: M.lcm(*range(1, (end - 1) // j + 1)) * (j % 3)
                     for j in range(1, end)}

        @lru_cache(None)
        def multiplicity(m, eta):
            return sum((F(primitive[eta // d], d) for d in divisors(eta)
                        if m % d == 0), F(0))
        for eta in range(1, end):
            for m in range(15):
                value = multiplicity(m, eta)
                verify("multiplicity", value >= 0 and value.denominator == 1)
            recovered = sum(F(mu(d), d) * multiplicity(0, eta // d)
                            for d in divisors(eta))
            verify("multiplicity", recovered == primitive[eta])
            for k in range(1, (end - 1) // eta + 1):
                recovered = sum(mu(k // d) * multiplicity(d, k * eta)
                                for d in divisors(k))
                verify("multiplicity", recovered == F(primitive[eta], k))
    for n, expected in [(5, False), (6, True)]:
        verify("obstruction", all(F(n, k).denominator == 1
                                  for k in [1, 2, 3]) == expected)
    verify("obstruction", all(F(1, k).denominator == 1 for k in range(1, 2)))


def geometry():
    # All dot products in the complex continuation are bilinear.
    for d in range(1, 17):
        for b in range(-d, d + 1):
            if M.gcd(d, b) != 1:
                continue
            a = pow(b, -1, d) if d > 1 else 0
            c = (1 - a * b) // d
            verify("basis", d * c + a * b == 1)
            for L, t in [(11, 3), (47, 2), (5, 5)]:
                for lam, root in [(F(0), F(1)), (F(4, 5), F(3, 5)),
                                  (F(-5, 13), F(12, 13)), (F(20, 29), F(21, 29))]:
                    y0 = F(L * b, d)
                    yr = lam * t
                    vx, vy = d * t, d * yr
                    wx, wy0, wyi = a * t, a * y0 + c * L, a * yr
                    r, U = d * t * root, F(L, d) / root
                    verify("complex basis", vx**2 - vy**2 == r**2, b, d)
                    verify("complex basis", (vx * wx - vy * wyi) / r**2 == F(a, d))
                    verify("complex basis", vy * wy0 / r**2 == lam * U / r)
                    verify("complex basis", vx * wy0 == t * L and vx * wyi == wx * vy)
                    verify("complex basis", U * r == L * t)
                    for k in range(1, d + 3):
                        j = round(F(k * b, d))
                        if k * b - d * j:
                            verify("other period", abs(F(k * b, d) - j) >= F(1, d))
            for shift in (F(1, 13), F(3, 7), F(-2, 5)):
                alpha = F(b, d) + shift
                L, t = F(7), F(2)
                vx, vy, wx, wy = d * t, L * (d * alpha - b), a * t, L * (a * alpha + c)
                r2 = vx * vx + vy * vy
                beta = (vx * wx + vy * wy) / r2
                verify("real seam", beta == F(a, d) + L * L * shift / r2)
                verify("real seam", (wx * wx + wy * wy) - r2 * beta**2 == (t * L)**2 / r2)
    for num in range(1, 52):
        Y = F(num, 13)
        for den in range(1, 12):
            E, mom = (Y + 1 / Y) / 2, abs(Y - 1 / Y) / 2
            lam = F(den - 1, den)
            verify("boost", (E - lam * mom)**2 >= 1 - lam**2)
    for T in (F(1), F(1, 4), F(1, 16), F(1, 64)):
        for factor in (8, 11, 16):
            P = factor * M.isqrt(T.denominator)
            H = factor * T.denominator
            delta = T / P**2
            verify("strip", delta == F(1, H**2))
            for j in range(0, 400):
                x = F(j * 199 % 4051, 4051)
                # Construct the approximation from neighbouring fractional parts.
                vals = sorted((d * x.numerator % x.denominator, d) for d in range(H + 1))
                y, u, v = min((h[0] - l[0], h[1], l[1]) for l, h in zip(vals, vals[1:]))
                d = abs(u - v)
                b = round(d * x)
                q = F(b, d)
                d = q.denominator
                w = abs(x - q)
                verify("strip", y * H <= x.denominator and w <= F(1, H * d) and w <= T / 8)
                val = 2 / M.pi * M.atan2(float(delta / 2), float(w)) - float(delta / (2 * T))
                verify("harmonic", val >= 0.15 * min(1.0, float(delta / w) if w else 1))
                verify("harmonic", val / d >= 0.15 / H)
    for i in range(1, 100):
        val = i / 100.0
        verify("harmonic", 2 / M.pi * M.atan(val) - val < 0)
        verify("harmonic", 2 / M.pi * M.atan2(1, val) - 1 < 0)


def positive_windows():
    def bernstein(n, threshold):
        coeffs = [0] * (n + 1)
        for j in range(threshold, n + 1):
            for k in range(n - j + 1):
                coeffs[j + k] += M.comb(n, j) * M.comb(n - j, k) * (-1)**k
        return coeffs

    for n in range(4, 49, 2):
        for threshold in (n // 4, n // 2, n - 1):
            coeffs = bernstein(n, threshold)
            verify("Bernstein", sum(map(abs, coeffs)) <= 3**n)
            verify("Bernstein", all(a == 0 for a in coeffs[:threshold]))
            for j in range(0, 11):
                x = F(j, 10)
                val = sum(a * x**i for i, a in enumerate(coeffs))
                verify("Bernstein", 0 <= val <= 1)
                if x > F(threshold, n):
                    err = M.exp(-2 * n * float(x - F(threshold, n))**2)
                    verify("Bernstein", float(1 - val) <= err + 1e-14)
                if x < F(threshold - 1, n - 1):
                    err = n * float(x) * M.exp(-2 * (n - 1) * float(x - F(threshold - 1, n - 1))**2)
                    verify("Bernstein", float(val) <= err + 1e-14)

    for s in range(2, 17):
        y0 = F(1, 4)
        cap = 4 * s // y0
        for j in range(1, 13):
            y = F(j, 12)
            value = y**s * sum(M.comb(s + k - 2, k) * (1 - y)**k for k in range(cap + 1))
            verify("negative binomial", 0 <= value <= y)
            if y >= y0:
                verify("negative binomial", value >= 3 * y / 4)

    def theta(z):
        return 2 * M.asin(M.sqrt(-M.expm1(-z)))

    def kernel(x, n):
        return (M.sin(n * x / 2) / (n * M.sin(x / 2)))**2 if x else 1.0

    for j in range(11, 50):
        r = 2.0**-j
        for den in (1000, 3096, 10000, 10**5, 10**7):
            h = r / den
            th1, th2 = theta(2 * r), theta(2 * r + h)
            w, mid = th2 - th1, (th2 + th1) / 2
            verify("narrow window", 0.6 < w * M.sqrt(r) / h < 0.8 and mid / w > 1000)
            lo, hi = M.ceil(1 / (8 * w)), M.floor(1 / (4 * w))
            phase = M.ceil((lo * mid - M.pi / 2) / M.pi) * M.pi + M.pi / 2
            m = M.ceil(phase / mid)
            verify("narrow window", lo <= m <= hi and M.pi / 3 <= m * mid % M.pi <= 2 * M.pi / 3)
            n = M.ceil(32 / w)
            for th in (0, th1, th2, M.pi / 2, M.pi):
                val = 0.5 * (kernel(th - mid, n) + kernel(th + mid, n))
                verify("narrow window", val < 1 / 16)
            for th in (mid - 1 / n, mid + 1 / n):
                verify("narrow window", 0.5 * kernel(th - mid, n) >= 1 / 4)
            for q in range(5):
                u = 2 * r + h * q / 4
                deriv = m * abs(M.sin(m * theta(u))) / M.sqrt(M.expm1(u))
                verify("narrow window", deriv * h > 0.08)


def simpson(function, a, b, n):
    if n % 2:
        raise ValueError("Simpson partition must have even size")
    dx = (b - a) / n
    return dx / 3 * M.fsum((1 if j in (0, n) else 4 if j % 2 else 2)
                            * function(a + j * dx) for j in range(n + 1))


def radial():
    def j1(z):
        term = z / 2
        terms = [term]
        for k in range(1, 70):
            term *= -(z * z) / (4 * k * (k + 1))
            terms.append(term)
            if abs(term) < 1e-23:
                break
        return M.fsum(terms)

    for t in (0.7, 1.3, 2.8):
        for eta in (0.8, 1.9):
            def integrand(y):
                radius = M.hypot(t, y)
                value = simpson(lambda u: M.cosh(u) * M.exp(-eta * radius * M.cosh(u)),
                                0, 6.0, 156)
                return t * eta * value / (M.pi * radius)
            dx = 0.04
            data = [integrand(dx * k) for k in range(1101)]
            for p in (0, 0.23, -1, 2.2, 5.1):
                val = dx * (data[0] + 2 * M.fsum(q * M.cos(p * dx * k)
                                                    for k, q in enumerate(data) if k))
                close("ZE17", val, M.exp(-t * M.hypot(p, eta)), tol=8e-13)
    for r in (0.6, 0.99, 1.7, 3.2):
        # q(r) = r exp(-r^2) and T(t) = sqrt(pi) t exp(-t^2).
        def transform(t):
            return M.sqrt(M.pi) * t * M.exp(-t * t)
        val = simpson(lambda v: -2 * M.sqrt(M.pi) * M.exp(-r * r - v * v), 0, 8, 300)
        close("ZE18", -r * val / M.pi, r * M.exp(-r * r))
        for p in (-1.8, -0.2, 0, 0.3, 1.2):
            def part(v):
                return j1(p * v) * M.sqrt(M.pi) * M.exp(-r * r - v * v)
            # Extrapolate two nested Simpson grids, cancelling the fourth-order term.
            integ = (16 * simpson(part, 0, 8, 1600) - simpson(part, 0, 8, 800)) / 15
            diff = -p * r * integ
            close("ZE33", diff, transform(r) * M.expm1(-p * p / 4), tol=3e-11)
            verify("ZE33", abs(diff) <= 0.5 * p**2 * r * M.sqrt(M.pi) * M.exp(-r * r) / 2 + 1e-12)
    for t in (1.0, 2.0, 7.5):
        for p in (0.0, 0.1, 1.3, 5.0, 66.0):
            for b in (0.5, 1.2, 2.0):
                energy = M.hypot(p, b)
                v = b * t / energy
                close("shift", b * v + t * p * p / energy, t * energy)
                for y in range(-30, 31):
                    rad = cmath.sqrt(t**2 + (y - 1j * t * p / energy)**2)
                    verify("shift", rad.real + 4e-12 >= M.hypot(y, v))
    for p in (0.0, 0.3, 1.0, 100.0, 10**5, 10**11):
        P = 1 + p
        masses = (0.7, 1.0, 1.3, 1.5, 1.9, 2.1)
        values = [M.exp(-(P * s * s) / (M.hypot(s, p) + p)) for s in masses]
        verify("scaled root test", min(values) > 0.005)
        verify("scaled root test", min(x - y for x, y in zip(values, values[1:])) > 0.012)
        for k, s in enumerate(masses):
            d = -M.log(values[k]) / P
            close("scaled root test", d * (2 * p + d), s * s)


def wrapped_sum():
    eta = 1.45

    @lru_cache(None)
    def f(radius):
        def integrand(u):
            return M.cosh(u) * M.exp(-eta * radius * M.cosh(u))
        return eta * simpson(integrand, 0.0, 6.0, 128) / M.pi

    for L, t, alpha in ((2.7, 1.2, 0.), (2.3, 1.7, 0.2), (1.5, 2.6, -2 / 7),
                         (1.7, 1.4, M.sqrt(2) - 1)):
        def term(j, k):
            r = M.hypot(j * t, L * (j * alpha + k))
            return t * L * f(r) / r
        spatial = t * M.fsum(f(k * L) / k for k in range(1, 36))
        lattice = spatial + M.fsum(term(j, k) for j in range(1, 28) for k in range(-36, 37))
        thermal = spatial + M.fsum(M.exp(-j * t * M.hypot(eta, 2 * M.pi * h / L))
                                    * M.cos(2 * M.pi * j * h * alpha) / j
                                    for j in range(1, 31) for h in range(-26, 27))
        close("ZE41", lattice, thermal, tol=2e-13)
        close("ZE41", lattice, 0.5 * M.fsum(term(j, k)
              for j in range(-26, 27) for k in range(-38, 39) if (j, k) != (0, 0)),
              tol=2e-13)
    for radius in (10, 20, 40, 80):
        ratio = f(radius) * M.sqrt(2 * M.pi * radius / eta) * M.exp(eta * radius)
        verify("ZE40", 1 < ratio < 1 + 0.5 / (eta * radius))


def boosted_distribution():
    for p in (0, 0.1, 1.2, 7, 230, 1e7):
        P = 1 + p
        for mass in (0.4, 0.6, 1.0, 2.6, 4.7):
            rho = M.hypot(p, mass)
            z = P * mass**2 / (rho + p)
            close("ZE36", 2 * (p / P) * z + (z / P)**2, mass**2)
            for s in (1.0, 2.5, 7.0):
                t = s * P
                left = (rho + 1 / t) / P * M.exp(-s * z)
                right = (rho / P + 1 / (P**2 * s)) * M.exp(-s * z)
                close("ZE34", right, left)
                v = t * mass / rho
                # Exact expression after rationalizing 1 - p/rho.
                penalty = t * p * mass**2 / (rho * (rho + p))
                verify("ZE37", penalty <= mass * v / 2 + 1e-13)
                for w in (-40, -1, 0, 2.3, 60):
                    radius = cmath.sqrt(v * v + (w / P)**2 - 2j * s * (p / rho) * w)
                    verify("ZE37", radius.real + 1e-13 >= max(v, M.sqrt(s * p / rho * abs(w))))
    for power in range(12, 26):
        for n in range(11):
            L = 2**power
            P = L**(n / 12)
            s = M.log(L)
            T = s * P / L
            eps, a = 1 / 16, 1 / 1024
            if P**2 * T <= eps:
                verify("ZE37", s * P * (P - 1) <= M.sqrt(eps * s * P * L))
            else:
                delta = a * T / P**2
                verify("ZE37", M.sqrt(delta) <= T / 8)
                close("ZE37", L * M.sqrt(delta), M.sqrt(a * s * L / P))


if __name__ == "__main__":
    winding()
    geometry()
    positive_windows()
    radial()
    boosted_distribution()
    wrapped_sum()
    check_page()
    print("Verified", sum(counts.values()), "finite checks")
    for name, count in sorted(counts.items()):
        print(f"{name:26s} {count:6d}", f"max normalized error {errors[name]:.3g}" if name in errors else "")
