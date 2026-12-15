"""Read-only exact checks for N1--N49. No inference about limiting spectra."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
import re


def add(z, t):
    return z[0] + t[0], z[1] + t[1]


def mul(z, t):
    return z[0] * t[0] - z[1] * t[1], z[1] * t[0] + z[0] * t[1]


def scale(a, z):
    return a * z[0], a * z[1]


def rotations():
    basis, modes, omitted = 0, 0, 0
    for d in range(1, 20):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            b = pow(a, -1, d)
            ell = (1 - a * b) // d
            assert a * b + d * ell == 1
            for tau, r, t in ((3, 4, 5), (5, -12, 13), (8, 15, 17)):
                for x in [F(2, 3), F(7, 2), F(5)]:
                    e0 = (F(tau), a * x / d + r)
                    e1 = (F(0), x)
                    c_time = add(scale(b, e0), scale(ell, e1))
                    c_space = add(scale(d, e0), scale(-a, e1))

                    def rotate(col):
                        return ((-r * col[0] + tau * col[1]) / t,
                                (tau * col[0] + r * col[1]) / t)

                    assert rotate(c_space) == (0, d * t)
                    assert rotate(c_time) == (tau * x / (d * t), b * t + r * x / (d * t))
                    assert rotate(c_time)[0] * d * t == tau * x
                    basis += 1
            for k, h, beta in product(range(-3, 4), range(-2, 3),
                                      [F(1, 2), F(-3, 7), F(2, 9)]):
                freq = k - h * d * beta
                time_phase = freq * F(b, d) + h * b * beta
                assert time_phase == F(b * k, d)
                if freq == 0 and time_phase.denominator != 1:
                    omitted += 1
                modes += 1
    assert omitted and F(1, 2) * 2 == 1
    return basis, modes, omitted


def complex_rays():
    n = 0
    for i, j, hyp in ((3, 4, 5), (12, -5, 13), (8, 15, 17),
                      (7, -24, 25), (20, 21, 29)):
        L = F(hyp, i)
        y = F(j, i)
        unit = F(i, hyp), F(j, hyp)
        conj = unit[0], -unit[1]
        assert mul(unit, conj) == (1, 0)
        for d, x, s, R, M in product(range(1, 10), (F(1), F(5, 3)),
                                      (F(1), F(5, 2), F(7), F(17)),
                                      (F(1), F(3, 2), F(11)), (F(5), F(37))):
            T = M * R
            N = T**2 * M**2
            rho = (s**2 - 1) * L / (2 * R**2)
            Apr = F(1), -y
            Bpr = add((1 / (2 * R**2), y / (2 * R**2)), scale(rho, unit))
            zeta, inv = scale(s, unit), scale(1 / s, conj)
            gamma = scale(F(1, 2), add(zeta, inv))
            lam = scale(F(1, 2), add(zeta, scale(-1, inv)))
            assert add(mul(gamma, gamma), scale(-1, mul(lam, lam))) == (1, 0)
            t = s * L / T
            assert scale(t, gamma) == add(scale(1 / (2 * T), Apr), scale(T / M**2, Bpr))
            assert scale(t, lam) == add(scale(-1 / (2 * T), Apr), scale(T / M**2, Bpr))
            assert gamma[0] > abs(lam[0])
            assert gamma[0] == (s + 1 / s) / (2 * L)
            assert lam[0] == (s - 1 / s) / (2 * L)
            u, v, w = x / (d * L), d * t, d * L
            assert u * v / s == x / T
            assert v / u == s * w**2 / (x * T)
            assert s**2 / (u**2 * v**2 * N) == 1 / (x**2 * M**2)
            assert s**2 / (u**2 * v**2) * (v / u)**4 == s**2 * v**2 / u**6
            if rho:
                assert R**2 / (s**2 * d**6 * L**4) <= 1 / (2 * rho * d**6 * L**3)
            if v <= u / s:
                r2 = u / (s * v)
                assert v**-4 / r2**2 == s**2 / (u**2 * v**2)
            elif v <= u:
                sp = s * v / u
                assert sp >= 1 and u / s == v / sp
                assert u * (s + 1 / s) >= v * (sp + 1 / sp)
            n += 1
    return n


def nearest_fraction(z):
    return (2 * z.numerator + z.denominator) // (2 * z.denominator)


def opposite_rationals():
    count = 0
    reduced = 0
    seen = set()
    J = 30000
    for k, nx, q in product((5, 11, 17, 31, 47), (1, 3, 6), (61, 131, 263)):
        T = k * k
        x = F(nx, 2)
        for h in range(q):
            alpha = F(h, q)
            for d in range(1, k + 1):
                a = nearest_fraction(d * alpha)
                if abs(d * alpha - a) <= F(2, k):
                    break
            else:
                raise AssertionError("Dirichlet")
            assert gcd(a, d) == 1
            y = x * T * (alpha - F(a, d))
            if y == 0:
                continue
            sig = 1 if y > 0 else -1
            seen.add(sig)
            target = J * x * T / (d * (abs(y) + 30))
            res = (-sig * J * pow(a, -1, d)) % d
            den = res + d * nearest_fraction((target - res) / d)
            num = (a * den + sig * J) // d
            assert den > 0 and num * d - a * den == sig * J
            cross = gcd(num, den)
            assert J % cross == 0
            reduced += int(cross > 1)
            num //= cross
            den //= cross
            other = x * T * (alpha - F(num, den))
            assert other * y < 0 and 20 <= abs(other) <= 40
            ratio2 = den**2 * d**2 * (1 + y**2) / T**2
            # The scale of the denominator includes x and the reduction factor.
            scale2 = (x * J / cross)**2
            assert ratio2 == scale2 * (1 + y**2) / (abs(y) + abs(other))**2
            assert scale2 / (1 + 40**2) <= ratio2 <= scale2
            count += 1
    assert seen == {-1, 1} and reduced > 0
    return count, reduced


def arithmetic():
    grids, spectra, counter = 0, 0, 0
    for m in range(-24, 25):
        ramanujan = {}
        for l in range(1, 37):
            ds = [d for d in range(1, l + 1) if l % d == 0]
            phases = Counter(m * a * (l // d) % l
                             for d in ds for a in range(d) if gcd(a, d) == 1)
            assert phases == Counter(m * a % l for a in range(l))
            ramanujan[l] = l * int(m % l == 0) - sum(ramanujan[d] for d in ds[:-1])
            assert abs(ramanujan[l]) <= l
            if l == 2:
                assert ramanujan[l] == (-1 if m % 2 else 1)
            grids += 1
        for h1, h2 in product(range(-6, 7), (0, 2, 3, 6)):
            ds = [l for l in range(1, 37) if h1 % l == 0 and h2 % l == 0]
            got = sum(F(ramanujan[d], l**6) for d in range(1, 37)
                      for l in ds if l % d == 0)
            want = sum(F(1, l**5) for l in ds if m % l == 0)
            assert got == want
            counter += int(want != sum(F(1, l**6) for l in ds))
            spectra += 1
    assert counter
    for l in range(1, 80):
        assert sum(F(int(m % l == 0), l**5) for m in range(l)) / l == F(1, l**6)
    # Divide through by the powers of pi and the spatial volumes.
    assert F(2 * 2**3, 384) == F(1, 24)
    assert F(2 * 2**2, 384) == F(1, 48)
    return grids, spectra, counter


def powers():
    t = F(12, 25)
    # arctan(20) > pi/2 - 1/20 and pi > 3.
    assert (1 - F(1, 30)) / (2 - F(1, 30)) > t
    assert 3 * t > 1 and 1 - 6 * t < -1
    assert F(1, 2) - 2 * t + (F(3, 2) + 2 * t) / 6 == F(-1, 20)
    assert 2 - 8 * (1 - t) < 0 < 2 + 8 * (2 * t - 1)
    window = F(2, 3)
    exponents = (window - 2 * t, window * (1 + 8 * t) - 2 * t - F(6, 5) * 4 * t,
                 window * (1 + 6 * t) - 6 * t)
    assert exponents == (F(-22, 75), F(-14, 375), F(-22, 75))
    # The last annulus does not tend to zero if M = T^(5/6).
    for n in range(2, 21):
        T, M = n**6, n**5
        assert T**5 == M**6
        assert F(T, M)**6 / T == 1
    return tuple(map(str, exponents))


def long_axis():
    shapes = 0
    for tau, height, side in ((3, 4, 5), (5, 12, 13), (7, 24, 25)):
        for r, X0 in product((F(1, 9), F(1), F(20)), (F(1, 3), F(2), F(11))):
            small = tau * r
            large = F(side**2, tau) * r
            area = small * large
            shift = height * r
            target = side * r
            assert area == target**2 == small**2 + shift**2
            assert small * large / target == target
            assert (large / small)**2 == area**2 / small**4
            for factor in range(1, 20):
                time = X0 / (factor + 1)
                A = time * X0
                assert A / time**4 == X0 / time**3
                assert 1 / (A * time**2) == X0 / time**3 / X0**2
                shapes += 1
    pairs = 0
    for R, L, p, excess, transverse in product((3, 9, 21), range(1, 22),
               (F(1, 5), F(2), F(7, 3)), (F(0), F(1, 3), F(2)), (F(0), F(1, 5))):
        if L > R:
            continue
        # M = 1, T = R. The first comparison takes the extreme D(X) = (R/L) D(x).
        X_over_x = F(R, L)
        old_D = R * excess
        new_D = L * X_over_x * excess
        assert old_D == new_D
        q = 2 * p * old_D + (old_D / R)**2 - transverse
        assert q == (R * p + excess)**2 - (R * p)**2 - transverse
        if q >= 0:
            threshold = L * p + (q + transverse) / (2 * p * L)
            assert L * p + X_over_x * excess <= threshold
            assert threshold**2 - (L * p)**2 - transverse == q + ((q + transverse) / (2 * p * L))**2
        pairs += 1
    return shapes, pairs


def projection():
    filters, grid, errors = 0, 0, 0
    for d in range(1, 23):
        for b in range(d):
            if gcd(b, d) != 1:
                continue
            for k1, k2, h1, h2 in product(range(-1, 2), repeat=4):
                a1, a2 = b * k1 - h1, b * k2 - h2
                phases = Counter((a1 * i + a2 * j) % d for i in range(d) for j in range(d))
                step = gcd(d, a1, a2)
                assert phases == Counter({n: d * step for n in range(0, d, step)})
                assert (len(phases) == 1) == (a1 % d == 0 and a2 % d == 0)
                filters += 1
        for L in range(1, 10):
            for cutoff in range(1, 8):
                # u = 1/(dL).  Numerator of the distance to the nearest integer.
                near = {j for j in range(d) if any(
                    min((l * j) % d, (-l * j) % d) * L <= cutoff
                    for l in range(1, cutoff + 1))}
                assert len(near) <= sum(F(2 * cutoff, L) + gcd(l, d)
                                        for l in range(1, cutoff + 1))
                assert len(near)**2 <= 9 * cutoff**4
                grid += 1
    for d, L, R, M in product(range(1, 11), range(1, 15), range(1, 9), (19, 43)):
        w = F(d * L)
        T = M * R
        assert F(R**4, M**2 * L**2) * w**8 / (d**2 * T**4) == (w / M)**6
        assert F(M**2, 1) / w**8 == (T / w)**8 / (M**2 * T**4 * R**4)
        assert ((T / w) / M)**6 == (R / w)**6
        errors += 1
    theta, lam = F(12, 25), F(9, 10)
    a, b = (3 * theta + lam) / 4, 3 * (1 - theta) / 4
    assert (a, b) == (F(117, 200), F(39, 100))
    assert 6 * b > 2 and 8 * b > 2 and 2 * (a + b) > F(3, 2) and 2 * a > 1
    assert all(2 + 6 * theta - k * (1 - theta) > 0 for k in [0, 6, 8])
    for j in range(2, 100):
        eta = F(6, 7) - F(1, j)
        power = 1 - F(1, 2 * j)
        assert max(eta - 2 * power, eta * (1 + 8 * power) - 8 * power,
                   eta * (1 + 6 * power) - 6 * power) < 0
        assert (j**3)**4 == (j**2)**6
    return filters, grid, errors


def endpoints():
    count = 0
    for M, R, factor, w in product((7, 11, 61), (2, 5, 21), range(1, 7), range(1, 18)):
        b = F(1, factor**2)
        Mb = M * factor
        T = M * R
        assert F(1, Mb**2) / b == F(1, M**2)
        assert F(w, Mb)**6 / b == b**2 * F(w, M)**6
        assert F(T**4, Mb**6) / b == b**2 * F(T**4, M**6)
        assert F(w**7, Mb**6) / b == b**2 * F(w**7, M**6)
        assert F(T**2, M**3)**2 == F(R**6, T**2)
        count += 1
    j = F(6, 7)
    assert 7 * j - 6 == 0 and 9 * j - 2 - 4 * F(3, 2) == F(-2, 7)
    # A nonzero nonnegative cumulative deficit forces a first-order heat discrepancy.
    # With a sign change, two opposite adjacent equal-width gaps give second order.
    for k in range(2, 101):
        z = F(k - 1, k)
        assert (1 - z) / (1 - z)**2 == k
        assert 1 - 2 * z + z**2 == (1 - z)**2
    return count


def files():
    root = Path(__file__).resolve().parent
    tags = Counter()
    links = 0
    for name in ("README.md", "ROTATION.md", "INVERSION.md", "WINDOWS.md", "LONG.md",
                 "PROJECTION.md", "SMOOTH.md", "ENDPOINT.md"):
        body = (root / name).read_text(encoding="utf-8")
        tags.update(int(n) for n in re.findall(r"\\tag\{N(\d+)\}", body))
        assert body.count(r"\[") == body.count(r"\]")
        assert body.count(r"\(") == body.count(r"\)")
        for target in re.findall(r"\]\(([^)]+\.md)\)", body):
            assert (root / target).is_file(), target
            links += 1
    assert tags == Counter(range(1, 50))
    return len(tags), links


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("basis, tilted modes, nontrivial zero-mode witnesses", rotations())
    print("complex heat rays", complex_rays())
    print("opposite rationals, proper reductions", opposite_rationals())
    print("phase grids, joint tests, dropped-arc mismatches", arithmetic())
    print("window error exponents", powers())
    print("balanced areas, excess comparisons", long_axis())
    print("projector phases, short grid vectors, projected error identities", projection())
    print("critical scale identities", endpoints())
    print("formula tags, links", files())
