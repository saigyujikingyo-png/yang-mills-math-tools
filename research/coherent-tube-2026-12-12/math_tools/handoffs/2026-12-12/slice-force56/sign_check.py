"""Certified sign of the first Hermite pairing in SIGN.md. Integer arithmetic."""

from fractions import Fraction as F
from functools import lru_cache

SCALE = 10**40
N = 200
INV_STEP = 16
GRID = tuple(range(-8 * INV_STEP, 8 * INV_STEP + 1))
POINTS = ((-1, 0), (1, 0), (0, -1), (0, 1))
WEIGHTS = (2, 8, 15, 15)  # divided by 40


@lru_cache(maxsize=None)
def scaled_exp(argument):
    """Approximate SCALE*exp(argument) within one integer unit."""
    p, q = abs(argument.numerator), argument.denominator
    assert p <= 33 * q
    summand = numerator = denominator = 1
    for k in range(1, N + 1):
        summand *= p
        denominator *= k * q
        numerator = numerator * k * q + summand
    # The subsequent Taylor terms decrease geometrically with ratio < 1/2.
    lo = F(numerator, denominator)
    hi = lo + F(2 * summand * p, denominator * (N + 1) * q)
    if argument < 0:
        lo, hi = 1 / hi, 1 / lo
    out = (lo + hi) * SCALE / 2 + F(1, 2)
    out = out.numerator // out.denominator
    assert lo * SCALE >= out - 1 and hi * SCALE <= out + 1
    assert lo * SCALE > 10**24
    return out


def certificate(tau, point):
    gaussian = {i: scaled_exp(-F(i * i, 2 * INV_STEP**2)) for i in GRID}

    def terms(axis):
        return [[WEIGHTS[2 * axis + j] *
                 scaled_exp(sign * tau * (F(i, INV_STEP) + tau * point[axis]))
                 for j, sign in enumerate((-1, 1))] for i in GRID]

    tx, ty = terms(0), terms(1)
    sx = sy = 0
    for i, (a, b) in zip(GRID, tx):
        for j, (c, d) in zip(GRID, ty):
            value = (5 * a + 2 * b) * SCALE // (2 * (a + b + c + d))
            weighted = gaussian[i] * gaussian[j] * value
            sx += i * weighted
            sy += j * weighted
    den = SCALE**3 * INV_STEP**3
    return F(sx, den), F(sy, den)


def check_sign():
    # The unnormalized coefficients are 2 pi times the probabilistic values.
    rho = F(scaled_exp(F(-32)) + 1, SCALE)
    bound_grid = 70 * 4 * rho / (1 - rho)**2
    bound_tail = F(5, 2) * 6 * (rho + rho / 8)
    bound_rounding = F(1, 10**21) * 8 * 17**2
    eps = F(1, 10**10)
    assert bound_grid + bound_tail + bound_rounding < eps
    left = [certificate(F(3), point) for point in POINTS]
    right = [certificate(F(3, 64), point) for point in POINTS]
    result = uncertainty = F(0)
    for w, u, v in zip(WEIGHTS, left, right):
        for a, b in zip(u, v):
            result += F(w, 40) * a * b
            uncertainty += F(w, 40) * (eps * (abs(a) + abs(b)) + eps**2)
    assert F(-208, 10**6) < result - uncertainty < result + uncertainty < F(-207, 10**6)
    print("Certified negative pairing after multiplying by (2 pi)^2")
    print(f"center {float(result):.13g}, radius {float(uncertainty):.4g}")


if __name__ == "__main__":
    check_sign()
