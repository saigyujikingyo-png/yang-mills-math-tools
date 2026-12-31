"""Finite, independent arithmetic and Gaussian checks for Dense374."""
from cmath import exp as cexp
from fractions import Fraction as F
from math import ceil, cos, exp, floor, fsum, pi, sqrt
from random import Random


def geometry():
    # Rational samples on the sides and translated horizontal segment.
    count = 0
    times = 0
    for T in (F(41, 2), F(59, 2), F(48), F(100)):
        q = ceil(T)
        t = T / q
        root = 2**(2 * ceil(T))
        K = root**2
        sigma = F(1, root)
        M = T**4 * root
        L = T**6 * root
        for kap in (F(1), F(1, 2)):
            other = 1 / (2 * kap)
            S = 2 * kap * T
            assert 2 * other * S == 2 * T
            assert (other * (kap * t)) == t / 2
            assert F(1, 2) <= S / ceil(S) <= 1
            assert 2 * S**4 * (2 * root) < L
            assert L - 2 * (T**2 * 3 * root) > 3 * root
            times += 1
        for sign in (-1, 1):
            k = sign * K
            for z in range(-3, 4):
                u = F(z, 3) / T**5
                center = 2 * k * (1 + u)**2
                assert abs(4 * k * (1 + u)) >= 3 * K
                for choice in (-1, 1):
                    for step in (M + 1, 17 * M, 8 * K):
                        ell = floor(center - step) if choice > 0 else ceil(center + step)
                        assert abs(ell - center) > M
                        for i in range(-4, 5):
                            for j in range(5):
                                a = T * sigma * F(i, 4)
                                b = choice * sigma * F(j, 4)
                                real = 1 + u + a
                                den = real**2 + b**2
                                # Compute complex inverse from two real components.
                                inv_imag = -b / den
                                phase_imag = k * b / q + F(ell, 2 * q) * inv_imag
                                exact = b * (2 * k * den - ell) / (2 * q * den)
                                assert phase_imag == exact
                                assert phase_imag >= 0
                                if j == 4:
                                    assert phase_imag >= M * sigma / (4 * q)
                                count += 1
    return count, times


def selected_bins():
    rng = Random(374)
    tests = 0
    for rho in range(1, 65):
        for _ in range(24):
            # Several disjoint windows with mildly unequal bin sizes.
            representatives = []
            H = 0
            for j in range(rng.randint(1, 8)):
                start = 1000 * j * rho
                width = rho * F(rng.randint(90, 110), 100)
                labels = [start + rng.randrange(250 * rho) for _ in range(128)]
                bins = {floor(label / width): label for label in labels}
                H += len(bins)
                groups = [[v for b, v in bins.items() if b % 3 == s] for s in range(3)]
                representatives.extend(max(groups, key=len))
            representatives.sort()
            assert all(y - x >= rho for x, y in zip(representatives, representatives[1:]))
            assert H <= 3 * len(representatives)
            tests += 1
    return tests


def products():
    # Abstract integer recursion N H >= R, sum H_next <= 3 P_next.
    rng = Random(20261230)
    tests = 0
    for R in range(1, 76, 2):
        for _ in range(64):
            H = rng.randint(1, R + 50)
            product = (H + 2) // 3
            for j in range(1, 16):
                N = ceil(F(R, H)) + rng.randint(0, 4)
                sizes = [rng.randint(1, R + 30) for _ in range(N)]
                P = (sum(sizes) + 2) // 3
                product *= P
                H = min(sizes)
                assert H * R**j <= 3**(j+1) * product
                tests += 1
    return tests


def mesh(n=800):
    dx = 22.0 / n
    return [(x, exp(-x*x/2) * dx / sqrt(2*pi))
            for x in (dx * (i + 0.5) - 11 for i in range(n))]


def gaussian():
    grid = mesh()
    first = second = 0
    worst = 0.0
    for i in range(-5, 6):
        for j in range(-9, 10):
            z, y = 0.047 * i, 0.44 * j
            direct = sum(w * cexp((-z+1j*y)*x) for x, w in grid)
            formula = exp((z*z-y*y)/2) * cexp(-1j*z*y)
            err = abs(direct-formula)
            assert err < 2e-13
            worst = max(worst, err)
            first += 1
    for i in range(-4, 5):
        for j in range(-7, 8):
            z1, y1, z2, y2 = 0.045*i, 0.19*j, 0.035*j, -0.17*i
            Z, Y = 0.8*(z1+z2), 0.8*(y1-y2)
            def amp(x, z, y):
                return cexp((-z+1j*y)*(0.8*x) - 1j*z*y)
            direct = fsum(w * (amp(x,z1,y1) * amp(x,z2,y2).conjugate()).real
                          for x,w in grid)
            formula = exp((Z*Z-Y*Y)/2) * cos(-z1*y1+z2*y2-Z*Y)
            err = abs(direct-formula)
            assert err < 2e-13
            worst = max(worst, err)
            second += 1
    return first, second, worst


def multiplicities():
    # Integrate the original inner Gaussian directly, then square and integrate.
    # Independent of the pairwise cosine formula, with concentrated multiplicity.
    t, q, r, sigma = 0.9, 19, 0.0015, 0.0005
    labels = [-12800, -12800, -5701, 0, 0, 3, 6122, 10330]
    d = [0.01, 0.03, 0.83, 0.71, 1.4, -0.01, 0.05, 0.9]
    H = len({label//100 for label in labels})
    grid = mesh(320)
    outer = mesh(440)
    tests = 0
    for n in (1, 1000, 10**9):
        mult = [1, n, 8, 13, 1, 11, 2, 6]
        terms = []
        W = 0.0
        for label, energy, m in zip(labels, d, mult):
            p = 2*pi*label/q
            z, y = t * sigma * energy, sigma * p
            weight = exp(-t*energy) * m
            W += weight * exp((z*z-y*y)/2)
            terms.append((weight, -t*energy + 1j*p))
        def inner(u):
            return sum(w * sum(a * cexp(b*(u+sigma*x)) for a,b in terms)
                       for x,w in grid)
        direct = fsum(w * abs(inner(r*x))**2 for x,w in outer)
        assert direct > (W*W)/(2*H)
        tests += 1
    return tests


if __name__ == '__main__':
    phase, times = geometry()
    print("rational phase checks", phase, "time/length checks", times)
    print("separated selections", selected_bins(), "product bounds", products())
    first, second, err = gaussian()
    print("Gaussian quadratures", first, second, "max absolute error", err)
    print("nested multiplicity checks", multiplicities())
    from pathlib import Path
    from runpy import run_path
    run_path(str(Path(__file__).with_name('dual_checks.py')), run_name='__main__')
    run_path(str(Path(__file__).with_name('stationary_checks.py')), run_name='__main__')
