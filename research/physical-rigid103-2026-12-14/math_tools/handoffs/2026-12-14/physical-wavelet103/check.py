#!/usr/bin/env python3
"""Exact scalar checks for PAIR.md and USE.md. Python standard library only."""

from fractions import Fraction as Q
from math import comb, factorial


def polynomial_on_halfline(poly, a, b):
    """Coefficients of (1+y)^n P((a+by)/(1+y)) in ascending order."""
    n = max(poly)
    out = [Q(0)] * (n + 1)
    for j, c in poly.items():
        for k in range(j + 1):
            factor = c * comb(j, k) * a ** (j-k) * b**k
            for m in range(n-j+1):
                out[k+m] += factor * comb(n-j, m)
    return out


def log_bounds(x, count=12):
    y = (x - Q(1)) / (x + Q(1))
    assert 0 <= y < 1
    lo = 2 * sum(y**(2*j+1) / (2*j+1) for j in range(count))
    return lo, lo + 2 * y**(2*count+1) / ((2*count+1) * (1-y*y))


def atan_bounds(y, count):
    assert 0 < y < 1 and count % 2 == 0
    low = sum((-1)**j * y**(2*j+1)/(2*j+1) for j in range(count))
    return low, low + y**(2*count+1)/(2*count+1)


def main():
    p = Q(11, 6)
    r = 2 - p
    d = 4/(3*(4-p))
    assert d == Q(8, 13)
    # B = D w^(2/p) + A u w^(1/p) - N u^(2-p) w
    D, A, N = 32, 6, 18
    K = D + A - N
    t = N*r*(1-r)
    assert K == 20 and t == Q(5, 2)
    assert (2*D+A)/p-N > 0
    # Four times the determinant after the positive scaling in (W3).
    poly = {0: 4*(t-1)*2*r*D, 1: -4*(N*r*p)**2,
            6: 4*((t-1)*(1-p)*A + 2*A*N*r*p), 11: -4*A*A}
    assert poly == {0: 64, 1: -121, 6: 234, 11: -144}
    for a, b in ((Q(0), Q(5, 8)), (Q(5, 8), Q(1))):
        coeff = polynomial_on_halfline(poly, a, b)
        assert min(coeff) > Q(3, 2)
        print(f"W3  [{a}, {b}] minimum transformed coefficient = {min(coeff)}")

    # pi/4 = atan(1/2) + atan(1/3), by the tangent addition formula.
    pi_hi = 4*(atan_bounds(Q(1, 2), 8)[1]+atan_bounds(Q(1, 3), 8)[1])
    l2, u2 = log_bounds(2)
    assert pi_hi < Q(22, 7)
    assert Q(693, 1000) < l2 and u2 < Q(7, 10)
    assert 4*Q(693, 1000)-1-Q(11, 7) > Q(1, 5)
    J = 5/d * 4*Q(7, 10)*K
    assert J == 455
    assert (Q(16, 9)*J)**6 * 3**11 < 35000**5
    assert (53000-52500-1)**2 > 4*52500
    assert (35500-35000-1)**2 > 4*35000
    print("W1  weighted difference <= 455, support <= 35000, overlap <= 53000")
    print("W5  normalized squared norm = variance, overlap >= variance / 35500")

    W = Q(57, 10)
    inv = 35500
    assert log_bounds(3)[1] < Q(11, 10)
    assert Q(7, 4)**2 > 3
    assert 2+Q(9, 4)+Q(3, 4)*Q(7, 4)*Q(11, 10) < W
    assert sum(Q(16**j, factorial(j)) for j in range(30)) > Q(441*inv, 2)
    assert Q(440, 441)-Q(2, 21) > Q(9, 10)
    cube = 2 * 18 * W * inv * Q(10, 9)
    assert cube == 8094000 and 4*cube < 320**3
    print(f"W6  weak constant <= {W}, b(1) < {18*W}")
    print(f"W7  cubic coefficient = {cube}, cosine denominator < 320")

    assert 188**2 < inv < 189**2
    assert 4*(inv+189)**2 < 5100000000
    assert Q(400, 81)*(1+Q(1, 188))**2 < 5
    print("W8  untruncated Wilson coefficient < 5100000000")
    print("W9  low eigenvalue coefficient <= 5/c^2")

    # Numeric bounds used in the concentrated-interval obstruction.
    assert sum(Q(12**j, factorial(j)) for j in range(14)) > 1024
    assert 2*Q(4, 3)/1023 < Q(1, 64)
    assert (Q(3, 4)**2-Q(1, 4)-Q(1, 64))/(1+Q(1, 64)) > Q(1, 5)
    print("TEST  narrow pulses give a logarithmic obstruction at p = 2")

    # Single-frequency telescoping. The coefficient lists use x^2.
    num = [3, 15, 12]
    den = [5, 16, 20]
    assert [5*a - 3*b for a, b in zip(num, den)] == [0, 27, 0]
    assert [3*b - 4*a for a, b in zip(num, den)] == [3, -12, 12]
    Jd = Q(6, 5) * 5/d * 4*K
    assert Jd == 780 and (Q(16, 9)*Jd)**6 * Q(15, 8)**11 < 23500**5
    assert (47500-47000-1)**2 > 4*47000
    exp4_low = sum(Q(4**j, factorial(j)) for j in range(12))
    assert Q(3, 10) * (16/exp4_low + Q(3, 8)/l2) < Q(51, 100)**2
    assert 2 + Q(9, 4) + 3*Q(51, 100)*Q(11, 10) < 6
    print("W11  dyadic support <= 23500, overlap <= 47500, weak constant <= 6")


if __name__ == "__main__":
    main()
