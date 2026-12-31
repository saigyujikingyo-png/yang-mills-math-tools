"""Finite algebra and numerical checks for Band.md. Uses only the standard library."""

from collections import Counter
from fractions import Fraction as F
from math import cos, cosh, fsum, pi, sin, sqrt


def close(a, b, eps=5e-11):
    assert abs(a - b) <= eps * max(1, abs(a), abs(b)), (a, b)


def nodes(counts):
    # s=Y/q replaces a physical displacement in a compact exterior interval.
    for j in range(17, 122):
        s = F(j, 16)
        for k in range(21, 45):
            y = F(7 * (k*k + j) + 1, 7)
            q = int(y / s + F(1, 2))
            assert abs(q - y/s) <= F(1, 2)
            assert q >= 2 and y/q > 1
            assert abs(y/q - s) <= s*s/y
            for x in [F(7, 8), F(1), F(9, 8)]:
                assert (y/q)*(q*x) == y*x
                assert (y/q)*(q*x/k) == (y/k)*x
            counts["physical angle"] += 1


def scalar(v, w):
    return sum(a*b for a, b in zip(v, w))


def shift_average(poly, n, half):
    # Exact root-of-unity average. A half-step adds (-1)^(k/n) to surviving terms.
    return sum(v * (-1 if half and (k//n) % 2 else 1)
               for k, v in poly.items() if k % n == 0)


def check_grid(counts):
    for n in range(2, 49):
        h = pi/(n+1)
        u = [1/sqrt(n)]*n
        v = [sqrt(2/(n+1))*sin(j*h) for j in range(1, n+1)]
        lam1 = 4*n*n*sin(h/2)**2
        lam2 = 4*n*n*sin(h)**2
        close(scalar(v, v), 1)
        for j in range(1, n+1):
            w = [sin(j*k*h) for k in range(n+2)]
            lam = 4*n*n*sin(j*h/2)**2
            for k in range(1, n+1):
                close(n*n*(2*w[k]-w[k-1]-w[k+1]), lam*w[k], 1e-9)
            counts["sine eigenvector"] += 1

        for seed in range(9):
            z = [1 if not seed else (a*a + seed*a + seed**2) % 13 - 6
                 for a in range(n)]
            norm = scalar(z, z)
            assert norm
            auto = {k: scalar(z[:n-abs(k)], z[abs(k):]) for k in range(1-n, n)}
            twice_cos = {k: auto.get(k-1, 0)+auto.get(k+1, 0)
                         for k in range(-n, n+1)}
            assert shift_average(auto, n, False) == norm
            assert shift_average(auto, n+1, True) == norm
            assert shift_average(twice_cos, n+1, True) == 2*auto[1]
            assert sum(auto.values()) == sum(z)**2 <= n*norm
            e = n*n*(z[0]**2 + z[-1]**2
                     + sum((b-a)**2 for a, b in zip(z, z[1:])))
            assert e == 2*n*n*(norm-auto[1])
            counts["integer identities"] += 1
            assert auto[1] <= norm*cos(h) + 1e-10
            assert e + 1e-8 >= lam1*norm + (lam2-lam1)*(norm-scalar(z, v)**2)
            close(scalar(z, u)**2, sum(auto.values())/n)
            counts["spectral bounds"] += 1


def char2(s):
    t = abs(s)
    if t >= 1:
        return 0.0
    return (1-t)*cos(pi*t) + sin(pi*t)/pi


def f2(x):
    if abs(abs(x)-pi) < 1e-12:
        return 1/(4*pi)
    # Use the half-angle at the removable singularities.
    if abs(abs(x)-pi) < 0.3:
        d = abs(x)-pi
        return 4*pi*(sin(d/2)/d)**2/(abs(x)+pi)**2
    return 4*pi*cos(x/2)**2/((pi-x)*(pi+x))**2


def profiles(counts):
    # Autocorrelation on the exact overlap interval, including the two endpoints.
    for j in range(65):
        s = j / 64
        m = 512
        width = (1-s)/m
        val = width * fsum(2*sin(pi*(k+0.5)*width)*sin(pi*((k+0.5)*width+s))
                           for k in range(m))
        close(val, char2(s), 6e-6)
        counts["autocorrelation"] += 1
    for n in (2, 3, 7, 15, 26, 50, 96):
        step = 2*pi/n
        for j in range(-2*n, 2*n+1):
            p = step*j
            # The periodic folding of f2 is its sampled Fourier sum.
            a = fsum(char2(k/n)*cos(k*p/n) for k in range(1-n, n))/(2*pi*n)
            b = fsum(f2(p+2*pi*n*l) for l in range(-70, 71))
            close(a, b, 2e-9)
            counts["folded densities"] += 1
        d = 2*n*n*(1-char2(1/n))
        assert 4*n*n*sin(pi/(2*(n+1)))**2 <= d <= pi*pi

    for n in (8, 9, 24, 32):
        step = 2*pi/n
        for j in range(11):
            s = 0.25*j
            a = step * fsum(f2(k*step)*cos(k*step*s)
                            for k in range(-200*n, 200*n+1))
            close(a, char2(s), 4e-9)
            counts["lattice transform"] += 1


def clamped(counts):
    left, right = 1.5*pi, 2*pi
    for _ in range(55):
        x = (left+right)/2
        if cosh(x)*cos(x) <= 1:
            left = x
        else:
            right = x
    assert 4.73004074 < left <= right < 4.73004075
    # Rational sine-series tests. Coefficients cancel the endpoint derivatives.
    for n in range(3, 45):
        for seed in range(1, 9):
            coeff = [0, 0, 0]+[(k*seed + k*k + seed**2) % 11 - 5
                                for k in range(3, n+1)]
            coeff[1] = -sum(k*coeff[k] for k in range(3, n+1, 2))
            coeff[2] = -sum(k*coeff[k]//2 for k in range(4, n+1, 2))
            assert sum(k*c for k, c in enumerate(coeff)) == 0
            assert sum((-1)**k*k*c for k, c in enumerate(coeff)) == 0
            if not any(coeff):
                continue
            m0, m2, m4 = [sum((k**j)*c*c for k, c in enumerate(coeff))
                          for j in (0, 2, 4)]
            assert m4*pi**4 >= m0*left**4
            assert m2 - m0 >= 3*(m0-coeff[1]**2)
            assert 3*(m2-coeff[1]**2) <= 4*(m2-m0)
            counts["clamped series"] += 1
    for n in range(1, 65):
        coeff = [F(1)]+[F(-1, n*(2*k+1)) for k in range(1, n+1)]
        assert sum((2*k+1)*c for k, c in enumerate(coeff)) == 0
        m0, m2, m4 = [sum(((2*k+1)**j)*c*c for k, c in enumerate(coeff))
                      for j in (0, 2, 4)]
        d = m2-m0
        assert 0 < d <= F(1, n)
        # B12 after dividing by pi^4 and using pi^2 > 9.
        assert 3*d*m4 >= max(m0-d, 0)**2
        counts["near equality"] += 1


if __name__ == "__main__":
    totals = Counter()
    nodes(totals)
    check_grid(totals)
    profiles(totals)
    clamped(totals)
    print("Band checks passed", dict(totals), "total", sum(totals.values()))
