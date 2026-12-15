"""Finite checks for the two-length estimate. Standard library, read-only."""

from fractions import Fraction as F
from itertools import product
from math import cosh, exp, isclose, pi, sqrt
from pathlib import Path
import re


def check_geometry():
    # t, w are fixed while z/w and the imaginary displacement/w
    # range over rational points of the unit circle.
    count = 0
    for t, w, S in product((F(1, 5), F(3, 8)), (F(11), F(29)), (500, 3200)):
        Q = t * w
        r = 2 * Q / S
        A = t**2 / r
        prior = None
        for n in range(32, 3, -1):
            z = w * F(2 * n, n**2 + 1)
            shift = w * F(n**2 - 1, n**2 + 1)
            gamma, ell = w / z, shift / z
            s = gamma + ell
            assert 2 * z <= w and gamma**2 - ell**2 == 1
            assert gamma * t * z == Q and ell * z == shift
            assert (gamma * t) ** 2 - (ell * t) ** 2 == t**2
            assert gamma - ell == 1 / s
            Az = t * S / (w + shift)
            assert Az == 2 * A / (1 + shift / w)
            assert 0 <= Az - A <= A * (z / w) ** 2
            if prior is not None:
                old_z, old_shift, old_a = prior
                assert old_z < z and old_shift > shift and old_a < Az
                assert cosh(old_shift / w) > cosh(shift / w)
            prior = z, shift, Az
            # k denotes 2*pi*m as a formal positive variable.
            for k, D in product((F(1, 2), F(5)), (F(0), F(7, 11))):
                P, u, v = k / z, k / S, S * D / (2 * z)
                assert t * (gamma * D + P / s) == r * v + Az * u
                assert gamma * t * (D + P) - ell * t * P == r * v + Az * u
                count += 1
    return count


def check_angle():
    # DFT on Z/4, f(theta) = 1-cos(2*pi*theta). The first
    # Fourier coefficient is negative despite pointwise positivity.
    values = (0, 1, 2, 1)
    roots = ((1, 0), (0, -1), (-1, 0), (0, 1))
    parts = [tuple(sum(values[j] * roots[(j * k) % 4][a] for j in range(4))
                   for a in range(2)) for k in range(4)]
    assert min(values) == 0 and parts[0] == (4, 0) and parts[1] == (-2, 0)
    assert all(re**2 + im**2 <= parts[0][0] ** 2 for re, im in parts)
    return len(parts)


def check_costs():
    # All S and left endpoints are integer powers of four. Thus
    # sqrt(S), p**(3/2), r and every term in (RA5)-(RA8) are rational.
    count = 0
    r0 = F(1, 4)
    for k in range(5, 27):
        S = F(4**k)
        root_s = F(2**k)
        for j in range(0, k - 2):
            p = F(4**j)
            root_p = F(2**j)
            for q in (p, F(5, 4) * p, 2 * p):
                r = min(r0, p * root_p / root_s)
                Q = S * r / 2
                # A = 1, beta = 1, epsilon = 1/32.
                assert q <= S / 32
                assert S**2 * r >= 16 * q**2 and Q >= q
                ordinary = (1 + (Q / p**2) ** 2 + (q**2 / Q) ** 2) / S**2
                change = q**2 / (S**2 * r**2)
                assert ordinary <= r**2 / p**4 + 5 * change
                cost = r / p**4 + p**2 / (S**2 * r**3)
                assert (ordinary + change) / r <= 24 * cost
                if p**3 <= S * r0**2:
                    assert r**4 == p**6 / S**2
                    assert cost == 2 / (root_s * p**2 * root_p)
                else:
                    assert cost <= 2 * (p / S) ** 2 / r0**3
                count += 1
    # For a factor of two, 2**(-5/2) <= 1/4 and 2**(-2) = 1/4.
    assert F(1, 2**5) < F(1, 4)**2
    for n in range(1, 75):
        assert sum(F(1, 4**j) for j in range(n)) <= F(4, 3)
    return count


def check_spectator_and_count():
    A, B, c = F(1), F(2), F(1, 7)
    assert 3 * c <= A / 2 and 7 * c <= B / 2
    count = 0
    for u, v, scale, extra in product(
        (F(1, 10), F(1, 2), F(4)), (F(0), F(1, 3), F(23)),
        (F(0), F(3, 10), F(1)), (F(0), F(1, 7), F(10))
    ):
        y = v + extra
        kmax = u + 3 * v
        assert 4 * u * v + 4 * scale**2 * v**2 <= kmax**2
        lhs = c * (kmax + u + v) - A * u - B * y
        assert lhs <= -c * kmax - (A * u + B * y) / 2
        a_x = 4 * u * y + 4 * (scale / 2) ** 2 * y**2
        a_X = 4 * u * v + 4 * scale**2 * v**2
        assert abs(a_X - a_x) <= 4 * u * extra + 4 * scale**2 * y**2
        count += 1
    # Exact weights e^(-B*v_X) = 2^-j, e^(-B*(v_x-v_X)) = 2^-k.
    # e^(-A*u) = 2^-l. Every qualifying root contributes >= threshold.
    rows = {m: [(j, k, l) for j in range(7) for k in range(m + 1)
                for l in range(5)] for m in range(1, 9)}
    def delta(j, k, l):
        return F(1, 2 ** (j + l)) * (1 - F(1, 2**k))

    threshold = delta(3, 2, 3)
    total = sum(delta(*entry) for row in rows.values() for entry in row)
    counts = [sum(j <= 3 and k >= 2 and l <= 3 for j, k, l in row)
              for row in rows.values()]
    assert sum(counts) * threshold <= total
    for n in (1, 16, 32, 61, 95):
        assert n * sum(a >= n for a in counts) * threshold <= total
    return count


def check_square_term():
    # The a=0 ordinary limiting kernel gives an exact nonzero difference.
    # Its contribution is available even at a zero-mass atom.
    count = 0
    for b, A, B in product((2, 7, 29, 53), (F(1, 2), F(4)), (F(2), F(7, 2))):
        first = 2 * (1 / A**2 + 2 / (B * b**2 * A))
        second = 2 / A**2
        assert first - second == 4 / (A * B * b**2)
        for u, a in product((0.25, 1.0, pi), (0.0, 1.0, 5.0)):
            w = sqrt(u * u + a / b**2)
            g = exp(-float(B) * a / (2 * (w + u)))
            h = exp(-float(B) * a / (4 * u))
            difference = 2 * ((w + 2 / (B * b**2)) * g - u * h)
            lower = 4 * h / (B * b**2)
            assert difference >= lower or isclose(difference, lower, rel_tol=1e-10)
            count += 1
    return count


def check_close_lengths():
    count = 0
    # Keep both square roots beta rational by the same circle parametrization.
    for j in range(4, 42):
        for k in range(j + 1, 2 * j + 1):
            p, q = F(2 * k, k**2 + 1), F(2 * j, j**2 + 1)
            bp, bq = F(k**2 - 1, k**2 + 1), F(j**2 - 1, j**2 + 1)
            ratio = q / p
            assert 1 <= ratio <= 2 and 2 * q <= 1
            assert bp**2 + p**2 == bq**2 + q**2 == 1
            assert bp / ratio <= bq <= bp
            Q = F(19, 5)
            shear2 = q**2 - p**2
            final_shear2 = (Q / p) ** 2 * shear2 / q**2
            assert shear2 / p**2 == final_shear2 / (Q / q)**2 == ratio**2 - 1
            # The new coefficients for A=1 with base A/2 have w=1.
            Ap, Aq = 1 / (1 + bp), 1 / (1 + bq)
            assert F(1, 2) <= Ap <= Aq <= 1
            assert Aq - Ap <= q**2 - p**2 <= 2 * (ratio - 1) * q**2
            for l, E_ratio in product((F(0), F(1)), (1 / ratio, F(1), ratio)):
                Yp = Q / p * (3 + l * bp / p)
                Yq = Q / q * (3 * E_ratio + l * bq / q)
                assert Yp / ratio**3 <= Yq <= Yp
                count += 1
    # Exact endpoint telescoping using square lengths.
    for n in range(3, 30):
        scales = [F(j) for j in range(n, 2 * n + 1)]
        S = F(4 * n**2)
        def potential(t):
            return t**4 / S**2 - 1 / (2 * n * t**5)
        assert sum(potential(t) - potential(s) for s, t in zip(scales, scales[1:])) == (
            potential(scales[-1]) - potential(scales[0]))
    return count


def check_growing_window():
    active = capped = direct = 0
    for n in range(4, 15):
        S, root_s = F(4**n), F(2**n)
        for m in range(0, n + 1):
            M = F(2**m)
            for j in range(n):
                p, q, root_p = F(4**j), F(2 * 4**j), F(2**j)
                if q > S / M:
                    continue
                if q > root_s / M:
                    assert M**2 * p**2 / S >= F(1, 4)
                    direct += 1
                    continue
                r = min(1 / M**2, p * root_p / root_s)
                assert S**2 * r >= 16 * q**2
                assert S * r / (2 * q) >= F(1, 2)
                cost = S / M**4 * (r / p**4 + p**2 / (S**2 * r**3))
                if p**3 * M**4 <= S:
                    assert cost == 2 * root_s / (M**4 * p**2 * root_p)
                    active += 1
                else:
                    assert cost <= 2 * M**2 * p**2 / S
                    capped += 1
    assert min(active, capped, direct) > 0
    for j in range(1, 12):
        S, M = F(16**j), F(2**j)
        assert F(4**j) / M**4 == M**2 / S == F(1, 4**j)
    return active, capped, direct


def check_links():
    root = Path(__file__).resolve().parent
    source = (root / "README.md").read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^)#]+\.md)(?:#[^)]*)?\)", source)
    assert links and all((root / url).is_file() for url in links)
    assert re.findall(r"\\tag\{RA(\d+)\}", source) == [str(i) for i in range(1, 15)]
    return len(links)


if __name__ == "__main__":
    for check in (check_geometry, check_angle, check_costs,
                  check_spectator_and_count, check_square_term, check_close_lengths,
                  check_growing_window, check_links):
        print(check.__name__, check())

