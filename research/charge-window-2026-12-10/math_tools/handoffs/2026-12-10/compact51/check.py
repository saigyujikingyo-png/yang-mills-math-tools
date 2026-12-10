"""Offline exact checks for the spatial obstruction. No file output."""
from fractions import Fraction as Q
from math import factorial as fac, prod


def exp_bound(b, m=16):
    assert b < m + 2
    return sum(b**i / fac(i) for i in range(m + 1)) + (
        b**(m + 1) / fac(m + 1) / (1 - b / (m + 2))
    )


def det(a):
    # Rational Gaussian elimination, including row swaps.
    a = [list(map(Q, row)) for row in a]
    d = Q(1)
    for i in range(len(a)):
        j = next(j for j in range(i, len(a)) if a[j][i])
        if i != j:
            a[i], a[j] = a[j], a[i]
            d = -d
        d *= a[i][i]
        for r in range(i + 1, len(a)):
            f = a[r][i] / a[i][i]
            a[r] = [x - f * y for x, y in zip(a[r], a[i])]
    return d


def certificate():
    # Simultaneous bounds for 2 <= beta <= 63/25. x = beta/2 >= 1.
    b, E = Q(63, 25), Q(13)
    assert exp_bound(b) < E
    x = b / 2
    k = 1
    while True:
        ratio = x * (k + 2) / (k + 1)**2
        if ratio < 1 and E**2 * (k + 1) * x**k / fac(k) < 1 - ratio:
            break
        k += 1
    J = k - 1
    N = k
    while True:
        m = N - J
        if x <= m + 1:
            minor = prod(Q(fac(i), fac(N + i)) for i in range(k))
            a = fac(k) * E**k * (x**m / fac(m))**(k - 1) / minor
            err = a * sum((n + 1) * ((2 * b)**n / fac(n + 1))**4
                          for n in range(N, N + k))
            if err <= Q(1, 2):
                break
        N += 1
    mat = [[Q(1, fac(N + r - i)) for r in range(k)] for i in range(k)]
    assert det(mat) == minor
    C = 1 + k * (N + k) * a
    L = 0
    while 4 * (1 + k * (k + 1) // 2) * E**2 * C * b**(L + 1) > fac(L + 1):
        L += 1
    h = N + J + L
    # c >= (E*hfact)^(-4) / (16 E^8 C^2).
    inv_c = 16 * E**12 * C**2 * fac(h + 1)**4
    d = 0
    while 10**d < inv_c:
        d += 1
    assert 10**(d - 1) < inv_c <= 10**d
    print(f"2 <= beta <= 63/25: J={J}, N={N}, L={L}, h={h}, c >= 10^(-{d})")
    return J, N, L, h, d


def controls():
    # X = |(2,1)/sqrt(5)><...|, Y = diag(1,1/2).
    a = Q(4, 5)
    for m in (1, 2, 10, 100):
        y = Q(1, 2)**m
        H = [[1, a * y], [a * y, a * y**2]]
        assert det(H) == a * (1 - a) * y**2
        assert 1 / H[1][1] >= 4**m
    # On the same interval the n=2 plaquette fits the total cutoff
    # at density 1/4 of the spatial sites. c_2 <= (63/50)^2/3!.
    rho = 9 * (Q(63, 50)**2 / fac(3))**4
    assert rho < Q(1, 22)
    # (1a) base inequalities: 3 < log(32) < 4, m/beta <= 1,
    # and (m+1)/sqrt(beta log beta) <= sqrt(6) for beta >= 32.
    assert exp_bound(Q(3)) < 32 < sum(Q(4)**i / fac(i) for i in range(6))
    assert (1 - Q(1, 32))**2 > Q(3 * 4, 32)
    assert Q(7, 4)**2 > 3 and Q(1, 4)**2 > Q(4, 32 * 3)
    assert (Q(7, 4) + Q(1, 4))**2 < 6
    # Test the lower-tail estimate via a rational moment expansion.
    from math import comb
    for m in range(1, 8):
        p, z = Q(2, 3), Q(1, 7)
        lhs = sum(comb(m, j) * p**j * (1 - p)**(m-j) * z**j for j in range(m+1))
        rhs = sum(comb(m, j) * (1-p)**j * (1-z)**j * z**(m-j) for j in range(m+1))
        assert lhs == rhs == (1 - p * (1-z))**m
    print(f"Gram and lower-tail controls passed. Loop ratio <= {rho} < 1/22.")


if __name__ == "__main__":
    certificate()
    controls()
