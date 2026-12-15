"""Read-only algebra and quadrature checks for X1–X36. Uses the standard library."""

from fractions import Fraction as F
from itertools import product
from math import cosh, exp, fsum, gamma, gcd, log, pi, sqrt
from pathlib import Path
import re


def chords():
    count = 0
    for d, n in ((1, 2), (2, 3), (4, 5), (16, 17), (5, 11)):
        sigma = F(n, d)
        for j in range(1, 20):
            for k in range(j + 1):
                # u^d = exp(-w), v^d = exp(-B) and B >= w.
                u, v = F(j, 20), F(k, 20)
                u1, v1 = u**d, v**d
                integrated = sigma * ((u1 - v1) - (u**n - v**n) / sigma)
                fu, fv = sigma * u1 - u**n, sigma * v1 - v**n
                assert integrated == fu - fv >= 0
                assert (sigma - 1) * u1 <= fu <= sigma * u1
                if sigma == 2:
                    assert integrated >= u1 - 2 * v1
                if (n, d) == (17, 16) and k < j:
                    assert integrated / (sigma - 1) == 16 * integrated > integrated
                count += 1
    for w in (F(1, 8), F(1, 4), F(1, 2), F(3, 4)):
        # Replacing a unit copy by w breaks the direction used in X5.
        for p in range(2, 6):
            assert w**p < w
            count += 1
    return count


def propagation():
    count = 0
    for a in (F(11, 10), F(9, 8), F(6, 5), F(5, 4), F(4, 3), F(7, 5)):
        for n in range(2, 30):
            A = a ** (2 * n)
            if A < 2:
                continue
            rho = 1 / a**2
            assert F(1, 2) <= rho < 1 and a - 1 >= (1 - rho) / 4
            assert 1 - a**-4 >= 1 - rho
            z, length, total = F(1), A, F(0)
            for j in range(n):
                assert z * length == A and length >= a * a * z
                c = length * (length - a * z) / (a**2 * z * (a**2 * z - a * z))
                assert c <= A**2 * a ** (-4 * j) / (a**3 * (a - 1))
                total += 2 * c
                z, length = a * z, length / a
                count += 1
            assert z == length
            assert total <= 8 * A**2 / (1 - rho) ** 2
            assert 2 + total <= 34 * (A / 2) ** 2 / (1 - rho) ** 2
    assert 4 * 34**2 * 3**4 < 2**19
    # The C16 sum for V41 is evaluated as (a + b sqrt(2)).
    # 2 + 2(340 - 30 sqrt(2))/(4 - 2 sqrt(2)) < 512.
    a = 510 * 4 - 2 * sum(r * r for r in (16, 8, 4, 2))
    b = 510 * 2 - 2 * sum((16, 8, 4, 2))
    assert a > 0 and a * a > 2 * b * b
    # X23 uses an entirely rational sequence of lengths.
    a = F(11, 10)
    s = a**2
    ratios = [8 * s ** (1 - j) for j in range(12)]
    assert min(ratios[:-1]) >= s and 1 <= ratios[-1] < s
    c = 4 + 2 * sum(r * (r - a) for r in ratios[:-1]) / (s * (s - a))
    assert c < 3600
    # log(3600) < 33/4 certified with a partial series for exp(33/4).
    x = F(33, 4)
    u = lower = F(1)
    for i in range(1, 24):
        u *= x / i
        lower += u
    assert lower > 3600 and 8 * s * x / 3 < 27
    for d in (1, 2, 3, 7, 13, 25):
        L, prefactor = F(256 + 32 * d), F(1)
        for j in range(40):
            c = 23 + 4 * d + 4 * j
            assert L >= (74 + 8 * d) * 2**j
            assert L - c >= 32 * 2**j
            r = 1 - F(1, 2 ** (j + 1 + d))
            L = 2 * r * (L - c)
            prefactor *= 2 * r
            assert 2**j <= prefactor <= 2 ** (j + 1)
            count += 1
    for d in (4, 8, 16, 32, 64):
        q, rho = 1 + F(1, d), 1 - F(1, d**2)
        assert rho > 1 / q
        n = 10 * d
        c = (rho - 1 / q) * (1 - q**-n) / (q - 1)
        assert c > 1 - F(3, d)
        count += 1
    factor = F(1)
    for j in range(32):
        u, v = F(1, 4), F(2**j, 2)
        kappa = (2 * v - u) / (v - u)
        assert 2 < kappa <= 3
        factor *= kappa
        assert factor == 2 ** (j + 2) - 1
        count += 1
    return count


def gauss_reduce(a, b, c):
    """Reduce the exact positive Gram matrix [[a,b],[b,c]]."""
    a, b, c = map(F, (a, b, c))
    det = a * c - b**2
    assert det > 0 and a > 0
    u, v = (1, 0), (0, 1)
    for _ in range(64):
        if c < a:
            a, c = c, a
            u, v = v, u
        if 2 * abs(b) <= a:
            assert a * c - b**2 == det >= 3 * a**2 / 4
            assert abs(u[0] * v[1] - u[1] * v[0]) == 1
            return a, u
        n = round(b / a)
        b, c = b - n * a, c - 2 * n * b + n**2 * a
        v = (v[0] - n * u[0], v[1] - n * u[1])
    raise AssertionError("Gram reduction did not terminate")


def shortest_vectors():
    count = 0
    for x, den in product((2, 3, 5, 7, 19, 41, 89), (11, 17, 29)):
        for j in range(den):
            alpha = F(j, den)
            r2, (d, b) = gauss_reduce(1 + (x * alpha) ** 2, x**2 * alpha, x**2)
            assert d and r2 == d**2 + (x * (d * alpha + b)) ** 2
            assert 1 <= r2 and 3 * r2**2 <= 4 * x**2
            for y in (1, x // 2, x):
                for l in range(0, 13, 2):
                    shift = F(l * d, 13)
                    h2, (m, k) = gauss_reduce(r2 + (y * shift) ** 2, y**2 * shift, y**2)
                    assert h2 == m**2 * r2 + y**2 * (shift * m + k) ** 2
                    assert min(r2, y**2) <= h2 <= y**2
                    assert 3 * h2**2 <= 4 * r2 * y**2
                    if y**2 > r2:
                        assert h2 >= r2
                    count += 1
    return count


def deformations():
    count = 0
    for x, y, m, k, r in product((1, 2, 5, 9), (1, 3, 7), range(0, 9), range(-5, 6),
                                (1, 2, 7, 23)):
        if m == k == 0:
            continue
        g = gcd(m, k)
        q2 = F(m, x) ** 2 + F(k, y) ** 2
        # Units with 2*pi=1.  Gram matrix of (I+(r-1)ee^t) diag(x,y).
        delta = (r * r - 1) / q2
        a, b, c = x**2 + delta * m**2, delta * m * k, y**2 + delta * k**2
        det = a * c - b**2
        assert det == (r * x * y) ** 2
        assert (c * m**2 - 2 * b * m * k + a * k**2) / det == q2 / r**2
        h2, _ = gauss_reduce(a, b, c)
        i, j = -k // g, m // g
        perp = (x * i) ** 2 + (y * j) ** 2
        assert perp == i * i * a + 2 * i * j * b + j * j * c >= h2
        assert g**2 * perp == q2 * (x * y) ** 2
        count += 1
    # The T1 shear distance d satisfies cosh d <= 7/6 < cosh(log(8/3)).
    assert 1 + F(1, 6) < (F(8, 3) + F(3, 8)) / 2
    for a, b, e in product(range(1, 10), range(-7, 8), range(1, 10)):
        z = F(b, a)
        v, w = (1 - z**2) / (1 + z**2), 2 * z / (1 + z**2)
        assert v**2 + w**2 == 1
        # v=(v,w), n=(v,-w), P=(q,0). Take E^2-q^2=1 exactly.
        q = (F(e + 1) - F(1, e + 1)) / 2
        E = (F(e + 1) + F(1, e + 1)) / 2
        qdot, edot = q * v**2, 2 * v * q - E
        assert 2 * E * edot - 2 * q * qdot == -2 * (E - q * v) ** 2
        assert v * v - w * w == 1 - 2 * w**2
        count += 1
    return count


def exponents():
    count = 0
    for j, k in product(range(12, 25), range(0, 21)):
        ell, eta = 1 + F(j, 24), F(k, 40)
        p = ell - 1 - 2 * eta
        s = (3 * ell - p) / 2
        a = s - F(3, 2)
        assert s - ell - F(1, 2) == eta and a == ell + eta - 1
        c = (a * (a + 1) / (1 + eta) - eta) / 4
        assert c == (ell - 1) * (ell + 2 * eta) / (4 * (1 + eta))
        assert 2 * c <= ell - 1 and (2 * c == ell - 1) == (ell == 2)
        if 3 * (ell - 1) - 2 * c <= 8 * eta:
            assert p <= (ell - 1) / 2 <= F(1, 2)
            if p == F(1, 2):
                assert ell == 2 and eta == F(1, 4)
        count += 1
    return count


def moving_rows():
    count = 0
    for d in range(2, 21):
        for k in range(1, 17):
            v = F(k, 17)
            # The endpoint kernel used in X32 has no 1/(d-1) prefactor.
            assert (d - 1) * v <= d * v - v**d <= d * v
            count += 1
        for m in range(40):
            # Group primitive numerators of all divisor orders.
            numerators = {a * (d // q) for q in range(1, d + 1) if d % q == 0
                          for a in range(q) if gcd(a, q) == 1}
            assert sorted(numerators) == list(range(d))
            assert sorted((a * m) % d for a in numerators) == [
                j * gcd(d, m) for j in range(d // gcd(d, m)) for _ in range(gcd(d, m))]
            count += 1
    # Choose exp(-c_* B_0) <= 1/16. Then the infinite geometric tail is
    # bounded by 4/15, independently of the Ramanujan signs.
    assert 4 * F(1, 16) / (1 - F(1, 16)) < F(1, 2)
    for j, b, v in product(range(2, 50), (2, 5, 10, 100), range(5)):
        eps = F(1, j)
        # Upper estimate sqrt(b^2+eta^2) <= b+eta^2/(2b).
        rho, tau, theta, eta = 1 - eps / 8, eps / 8, 1 - eps / 2, eps / 4
        a = (b + eta**2 / (2 * b) - rho) / (rho - tau)
        r = F(b - tau) * theta / (rho - tau)
        assert (1 + a) / (b - tau) < 1 + eps
        assert r / (b - tau) >= 1 - eps
        s = F(b) + v
        frac = (rho - tau) / (s - tau)
        assert 0 < frac < 1 and frac * s + (1 - frac) * tau == rho
        assert (1 - frac) / frac == (s - rho) / (rho - tau)
        count += 1
    return count


def unit_label():
    count = 0
    for k in range(-100, 101):
        # Reversing a whole shear subtracts k times the first label from the second.
        first, second = 1, k
        assert (first, second - k * first) == (1, 0)
        assert 4 * k**2 + k**4 < (2 + k**2)**2
        if k:
            assert second + k * first != 0
        count += 1
    for a, b in product(range(-16, 17), repeat=2):
        if gcd(a, b) != 1:
            continue
        if b:
            d = pow(a, -1, abs(b))
            c = (a * d - 1) // b
        else:
            c, d = 0, a
        u = a * a + b * b
        n = round(F(c * a + d * b, u))
        c, d = c - n * a, d - n * b
        assert a * d - b * c == 1
        assert u * (c * c + d * d) == (a * c + b * d) ** 2 + 1
        assert 4 * (c * c + d * d) <= 5 * u
        count += 1
    assert 2**19 * 2**4 * (4 * 4)**2 == 2**31
    for seq in ([4, 2, 7, 3, 5], [-2, 0, 0, 1, -5, 3], [0, 31, 62, 0, 10]):
        left = sum(max(0, a - b) for a, b in zip(seq, seq[1:]))
        assert left <= 31 * (len(seq) - 1) + seq[0] - seq[-1]
        count += 1
    return count


def simpson(func, lo, hi, n=4096):
    h = (hi - lo) / n
    return h / 3 * fsum((1 if j in (0, n) else 4 if j % 2 else 2) * func(lo + h * j)
                        for j in range(n + 1))


def integrals():
    errors = []
    for ell, eta in ((1.5, 0.0), (1.625, 0.125), (1.75, 0.25), (2.0, 0.25),
                     (2.0, 0.5)):
        for q, t in product((0.5, 1.25, 3.0), (0.5, 1.0, 2.0)):
            s = ell + eta + 0.5
            a = s - 1.5
            # X13 with z=(q/(2t))*exp(w).  Independent energy integral E=q+u^4.
            spatial = (q / (2 * t)) ** (s - 1) * simpson(
                lambda w: exp((s - 1) * w - t * q * cosh(w)), -9.0, 9.0)
            energy = simpson(
                lambda u: 4 * u**3 * (u**4 * (2 * q + u**4)) ** a * exp(-t * (q + u**4)),
                0.0, 4.0)
            ratio = energy * sqrt(pi) / (4**a * gamma(a + 1) * spatial)
            errors.append(abs(ratio - 1))
    assert max(errors) < 2e-10
    return len(errors), max(errors)


def references():
    source = Path(__file__).with_name("README.md")
    doc = source.read_text(encoding="utf-8")
    tags = [int(x) for x in re.findall(r"\\tag\{X(\d+)\}", doc)]
    assert sorted(tags) == list(range(1, 37))
    links = set(re.findall(r"\]\((\.\./[^)#]+)", doc))
    for link in links:
        assert (source.parent / link).is_file(), link
    return len(tags) + len(links)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are enabled")
    counts = {func.__name__: func() for func in
              (chords, propagation, shortest_vectors, deformations, exponents, moving_rows,
               unit_label, references)}
    counts["integrals"], max_error = integrals()
    print(" ".join(f"{key}={value}" for key, value in counts.items()))
    print(f"total={sum(counts.values())} max_relative_error={max_error:.3g}")
