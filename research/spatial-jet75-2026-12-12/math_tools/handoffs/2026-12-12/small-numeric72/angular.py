"""Exact lower comparison and index bound. Standard Python with assertions."""
from fractions import Fraction as F
from math import comb


RHO = F(32, 5)
LOSS = F(53, 2)


def product(x, y):
    out = [F(0)] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i + j] += a * b
    return out


def plus(*xs):
    return [sum(x[i] for x in xs if i < len(x)) for i in range(max(map(len, xs)))]


def power(z):
    # Angular Barta polynomial in f, fixed z = r^3.
    t = (z - F(13, 2)) / 2
    p = [t, F(3, 2) * t - F(21, 4), 4 * t - F(13, 2)]
    q = plus(product(p, p), [-p[1], -2*p[2]])
    assert min(q) > 0
    return plus([LOSS - 4*z, z*z], product([8, -44], p), product([0, -4, 12], q))


def bernstein(c, j, d):
    # Write f=(j+y)/(3d), 0 <= y <= 1. Return Bernstein coefficients.
    n = len(c) - 1
    a = [sum(c[k] * comb(k, i) * j**(k-i) / (3*d)**k for k in range(i, n+1))
         for i in range(n+1)]
    return [sum(a[i] * comb(k, i) / comb(n, i) for i in range(k+1))
            for k in range(n+1)]


def angular():
    low, mid, high = map(power, [F(35), F(99, 2), F(64)])
    middle = [2*b-(a+c)/2 for a, b, c in zip(low, mid, high)]
    d = 32
    floor = min(min(bernstein(c, j, d))
                for c in (low, middle, high) for j in range(d))
    assert floor > 0
    # Odd sector and exterior tails.
    assert 27 * F(74, 5) * F(24, 5)**2 > 4 * (2 * RHO)**3
    assert 4*5 - F(32, 5**2) > 2 * RHO
    assert F(12) / F(4, 5)**2 > 2 * RHO
    return floor


def lam(L, r):
    # Even-sector diagonal lower bound for angular energy, on each mesh cell.
    z = r ** 3
    if z <= 35:
        return L + (140 - LOSS - L) * z*z / 1225
    return 4*z - (LOSS if r < 4 else 44)


def elementary(L, r):
    z = r**3
    if z <= 24:
        return L + (F(800,13)-L)*z*z/576
    return (48*z-352)/13


def count(L, mesh, rho=RHO, profile=lam):
    assert mesh % 5 == 0
    h = F(1, mesh)
    D = 10**12
    left = 4 * mesh // 5
    previous = 0
    current = 1
    diagonal = 0
    offdiagonal = 0
    changes = 0
    for j in range(left, 5 * mesh + 1):
        if j == 5 * mesh:
            diag = off = 0
        else:
            w = (12 + profile(L, j*h)) / ((j+1) * h)**2 - 2*rho
            b = w*h*h
            assert 1 + b/4 > 0
            a = (D * b) // (6 * (1 + b/4))
            diag, off = D + 2*a, -D + a
        next_value = (diagonal + diag)*current - offdiagonal**2 * previous
        assert next_value != 0
        changes += (current < 0) != (next_value < 0)
        previous, current = current, next_value
        diagonal, offdiagonal = diag, off
    return changes


def main():
    assert __debug__
    elementary_counts = [count(L, 200, F(99,20), elementary) for L in (0,18)]
    assert elementary_counts == [1,0]
    assert F(48,13)*5-F(196,13)/25 > F(99,10)
    assert F(99,20)-F(9,4)*(F(5,4)+F(4,5)**2) == F("0.6975")
    print("elementary index comparison:", elementary_counts)
    floor = angular()
    results = [count(L, 500) for L in (0, 18, 44)]
    print("angular Bernstein minimum:", floor)
    print("radial negative indices at", RHO, ":", results)
    assert results == [2, 1, 0]
    assert results[0] + 5*results[1] == 7


if __name__ == "__main__":
    main()
