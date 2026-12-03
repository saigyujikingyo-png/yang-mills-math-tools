"""Single-link SU(2) test with all six staples aligned. Requires mpmath."""
from __future__ import annotations

import math
import mpmath as mp


def aligned(beta, extra):
    # Two independent choices of harmonic cutoff, precision and quadrature order.
    mp.mp.dps = 52 + math.ceil(6 * float(beta)) + extra
    b = mp.mpf(beta)
    m = 60 + math.ceil(13 * float(beta)) + extra
    n = m + 25 + extra
    z = 2 * mp.besseli(1, 6 * b) / (6 * b)
    c = [2 * (j + 1) * mp.besseli(j + 1, 5 * b) / (5 * b)
         for j in range(m + 2)]
    v = [mp.besseli(j + 1, b) for j in range(m + 2)]
    coeff = [(j / b + v[j + 1] / v[j]) * c[j]
             - ((c[j - 1] if j else 0) + c[j + 1]) / 2
             for j in range(m + 1)]
    moments = [mp.mpf(0) for _ in range(4)]
    for j in range(1, n + 1):
        theta = mp.pi * j / (n + 1)
        x = mp.cos(theta)
        w = 2 * mp.sin(theta) ** 2 / ((n + 1) * z)
        # Clenshaw summation in the U_l basis for L=(D_beta-x)exp(5 beta x).
        u = t = mp.mpf(0)
        for co in reversed(coeff):
            u, t = co + (2 * x) * u - t, u
        for i, k in enumerate((0, 1, 2, 4)):
            moments[i] += w * mp.exp((6 - 5 * k) * b * x) * u ** k
    mass, first, second, fourth = moments
    assert abs(mass - 1) < mp.mpf("1e-32")
    assert abs(first) < mp.mpf("1e-30")
    assert fourth > second ** 2 > 0
    return second * mp.exp(-4 * b), fourth * mp.exp(-20 * b), (
        fourth / second**2 - 1) * mp.exp(-12 * b)


def main():
    print("Exactly aligned staples. Columns are rescaled by exp(-rate * beta).")
    print("beta       E[R^2]/exp(4b)   E[R^4]/exp(20b)    relvar/exp(12b)    rerun error")
    for b in ("1", "2.299188", "2.510363", "4", "8", "12", "16"):
        a = aligned(b, 0)
        h = aligned(b, 23)
        err = max(abs(x / y - 1) for x, y in zip(a, h))
        assert err < mp.mpf("1e-24"), (b, err)
        print(f"{b:9}", *(f"{float(x):17.10g}" for x in h), f"{float(err):14.2g}")
    c = 11 / (3 * math.pi**2)
    print(f"bare slope {c:.12f}, 2 - 4*slope = {2 - 4*c:.12f}")
    assert 0 < 2 - 4 * c < 1


if __name__ == "__main__":
    main()
