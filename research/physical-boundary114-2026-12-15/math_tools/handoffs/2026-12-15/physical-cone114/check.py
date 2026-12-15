"""Finite geometry and coefficient checks for V1--V19. Read only."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import cos, exp, fsum, gamma, gcd, isclose, pi, sqrt, tan


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(s):
    return (1 - s * s) / (1 + s * s), 2 * s / (1 + s * s)


def euclid(a, b):
    if b == 0:
        return (1 if a > 0 else -1), 0
    s, t = euclid(b, a % b)
    return t, s - (a // b) * t


def geometry():
    count = 0
    for a, b, eps in product(range(-5, 6), range(-4, 5), (F(1, 9), F(1, 4))):
        v, n = unit(F(a, 6)), unit(F(b, 5))
        assert dot(v, v) == dot(n, n) == 1
        col = [
            tuple(int(i == j) - eps * v[i] * n[j] for i in range(2))
            for j in range(2)
        ]
        det = col[0][0] * col[1][1] - col[1][0] * col[0][1]
        assert det == 1 - eps * dot(v, n) > 0
        f2 = dot(col[1], col[1])
        fj = dot(col[0], col[1])
        for q, p in product((F(4), F(15, 7)), (F(0), F(-2), F(5, 9))):
            P = (q, p)
            Pstar = tuple(P[i] + eps * n[i] * dot(P, v) / det for i in range(2))
            assert [dot(c, Pstar) for c in col] == list(P)
            # OP* has components (q-jp/f)/g, p/f. Work with f^2.
            qnew2 = (q - fj * p / f2) ** 2 * f2 / det**2
            assert qnew2 + p * p / f2 == dot(Pstar, Pstar)
            E = F(6)
            dE = -E + dot(v, P) + dot(n, P)
            dmass = 2 * E * dE - 2 * dot(n, P) * dot(v, P)
            assert dmass == -2 * (E - dot(n, P)) * (E - dot(v, P))
            assert -(dE / E - v[0] * n[0]) == 1 + v[0] * n[0] - (
                dot(v, P) + dot(n, P)
            ) / E
            # Coefficients of eps in f^2 and det^2/f^2.
            df2 = -2 * v[1] * n[1]
            assert -2 * dot(v, n) - df2 == -2 * v[0] * n[0]
            count += 1
    return count


def winding():
    count = 0
    for k, ell in product(range(-9, 10), repeat=2):
        g = gcd(k, ell)
        if g == 0:
            continue
        v = -ell // g, k // g
        u = euclid(k, ell)
        assert dot(v, (k, ell)) == 0 and dot(u, (k, ell)) == g
        assert abs(v[0] * u[1] - v[1] * u[0]) == 1
        Y, Z = F(7, 3), F(9, 2)
        L2 = (v[0] * Y) ** 2 + (v[1] * Z) ** 2
        b2 = (Y * Z) ** 2 / L2
        assert g**2 / b2 == (k / Y) ** 2 + (ell / Z) ** 2
        for a, m in product((-119, -1, 0, 3, 183), (-2, 0, 7, 120)):
            assert gcd(m - a * k, g) == gcd(m, g)
            count += 1
    return count


def trajectory():
    count = 0
    for k, y, w in product(range(-7, 8), range(1, 8), range(1, 7)):
        # Absorb 2*pi into k, use delta=w^2/3 to avoid radicals.
        Y = F(y, 3)
        p, delta = k / Y, F(w**2, 3)
        a, b = p + w, p - w
        dlogY = -a * b
        ddelta = -(delta + (a - p) ** 2) * (delta + (b - p) ** 2) / 2
        dlogF = p * p + delta - p * (a + b)
        assert dlogY == 3 * delta - p * p
        assert ddelta == -8 * delta**2
        assert dlogF == delta - p * p == dlogY + ddelta / (4 * delta)
        u, K = Y * Y * delta, k * k
        du = u * (2 * dlogY + ddelta / delta)
        assert du == -2 * delta * (u + K) < 0
        assert dlogY + 2 * du / (u + K) - du / (2 * u) == 0
        assert 4 * du / (u + K) == ddelta / delta
        count += 1
    # With k=0, s_+=-s_-=sqrt(lambda*delta) gives this necessary exponent.
    for j in range(1, 81):
        lam = F(j, 4)
        exponent = 2 * (lam - 1) / (1 + lam) ** 2
        assert F(1, 4) - exponent == (lam - 3) ** 2 / (4 * (1 + lam) ** 2)
        assert (exponent == F(1, 4)) == (lam == 3)
        count += 1
    # A measure with cumulative a^(1/5) violates V7 at a=1 and a=2^20.
    assert 2**4 < 2**5
    return count


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mu(n):
    if n == 1:
        return 1
    return -sum(mu(d) for d in divisors(n)[:-1])


def ramanujan(d, m):
    return sum(j * mu(d // j) for j in divisors(gcd(d, m)))


def arithmetic():
    count = 0
    for k, m in product(range(1, 44), range(-12, 16)):
        # Formal coefficient of n^(-9/2) in V11, so no irrational rounding.
        coeff = Counter()
        for d in divisors(k):
            for r in divisors(k // d):
                coeff[d * r] += ramanujan(d, m)
        assert all(coeff[n] == (n if m % n == 0 else 0) for n in divisors(k))
        assert sum(ramanujan(k, r) for r in range(k)) == int(k == 1)
        # k=0 has the same identity for each finite n.
        assert sum(ramanujan(d, m) for d in divisors(k)) == (
            k if m % k == 0 else 0
        )
        count += 1
    return count


def simpson(func, end, n):
    return (end / (3 * n)) * fsum(
        (1 if i in (0, n) else (4 if i % 2 else 2)) * func(end * i / n)
        for i in range(n + 1)
    )


def fourier():
    """Numerical cross-check only. Compare direct unwrapping to the mass integral."""
    count, max_error = 0, 0.0
    L = 21 * pi**1.5 / 2
    assert isclose(4 * pi * (gamma(3.5) + gamma(2.5)), L, rel_tol=1e-14)
    for t, p in product((0.5, 1.0, 1.75), (0, 0.25, 1.0, 2.0)):
        # v=t*tan(theta), b(T)=L*T^(-7/2), d=1.
        angular = simpson(
            lambda a: cos(a) ** 3.5 * cos(p * t * tan(a)), pi / 2, 65536
        )
        lhs = 2 * L * t**-2.5 * angular
        # Integrate g(t,p^2+a) against d(a^1/4) first in a, then z=r^4.
        def radial(r):
            if not r:
                return 0.0
            return 4 * r**8 * exp(-(r**4) - (t * p) ** 2 / (4 * r**4))

        rhs = (
            2 * pi * 8 / t**2 * gamma(1.25) * (4 / t**2) ** 0.25
            * simpson(radial, 4, 4096)
        )
        for d in (1, 2, 3, 7):
            left = lhs / d**5.5
            right = rhs / d**5 / sqrt(d)
            err = abs(left - right) / max(1, abs(right))
            max_error = max(err, max_error)
            assert err < 2e-9, (t, p, d, err)
            count += 1
    return count, max_error


def scales():
    count = 0
    for scale, j, u in product((F(3, 2), F(2), F(5)), range(1, 8), range(1, 10)):
        r = scale**4
        K = F(j * j)
        # Start with u=Y^2*delta, compare to b=r*delta.
        u2 = (u + K) * scale - K
        assert u2 > u and ((u2 + K) / (u + K)) ** 4 == r
        assert (u2 + K) ** 2 / scale**2 == (u + K) ** 2
        # V10 normalization of cumulative mass after two successive scalings.
        assert r**2 / scale**2 == scale**6
        count += 1
    # The weighted dyadic recursion in V18 has an absolute geometric ratio.
    for j in range(2, 40):
        eps = F(1, j * j)
        assert F(-5, 2) + eps <= F(-9, 4)
        assert 2 * j * eps == F(2, j)
        count += 1
    return count


def model():
    count = 0
    # V23 is affine in the hidden squared momentum variable z.
    for i, j, k in product(range(0, 8), range(-5, 6), range(-5, 6)):
        rho = F(i, 8)
        M = 1 - rho**2
        n, v = unit(F(j, 4)), unit(F(k, 3))
        A = (1 + M) * (1 - rho * n[0])
        B = n[0] - (1 + M) * rho, M * n[1]
        assert A > 0
        assert A * A - dot(B, B) == M * ((1 + M) * (1 - rho * n[0]) ** 2 + M**2)
        for z in (F(0), M / 3, M):
            value = (
                (M - z) * (1 + dot(n, v) - rho * (n[0] + v[0]))
                + (1 - rho * n[0]) * (1 - rho * v[0]) + z * n[1] * v[1]
            )
            assert value >= 0
            if z == 0:
                assert value == A + dot(v, B)
            count += 1
    # V22 support in k=0 is 1/Y^2, whereas the continuum model has no gap.
    for Y in range(1, 28):
        cutoff = F(1, Y * Y)
        for d in range(1, 8):
            assert cutoff / 2 - d * d * cutoff < 0
            assert cutoff / 2 > 0
            count += 1
    return count


def activation():
    from math import ceil, log

    count = 0
    for rnum, j in product(range(65, 129), range(1, 17)):
        r = rnum / 64
        u = j / 32
        lam = exp(-u)
        R = r / lam
        N = ceil(log(R) / u)
        assert R < 4 and N <= 2 / u
        a = R ** (1 / (2 * N))
        assert a * a <= 1 / lam + 1e-13
        scale = lam
        long_side = r
        cost = 0.0
        for _ in range(N):
            length = a * a * scale
            ratio = long_side / scale
            q = ratio * (ratio - a) / (a**3 * (a - 1))
            assert q <= 32 * N
            assert scale * min(length, 1 / length) >= lam**2 - 1e-13
            cost += 2 * q
            scale *= a
            long_side /= a
        assert isclose(scale, long_side, rel_tol=1e-12)
        assert 1 - exp(-pi * (1 - lam)) >= u / 2
        assert 1 + cost / (1 - exp(-pi * (1 - lam))) <= 2**10 / u**3
        count += 1
    for power in range(2, 12):
        # Sum of 2^-j * log2 C_j. Include the exact geometric tail.
        N = 20
        A = 17 + 6 * power
        total = sum(F(A + 12 * j, 2**j) for j in range(N))
        total += F(2 * (A + 12 * N) + 24, 2**N)
        assert total == 58 + 12 * power
        count += 1
    return count


def boosted():
    count, error = 0, 0.0
    for t, r in product((0.5, 1.0, 2.0), (0.0, 0.5, 1.0, 2.0)):
        # V34, the variable is u=z^2/t.
        def integrand(z):
            if not z:
                return 0.0
            return z**4 * exp(-z**2 - (r * t) ** 2 / (4 * z**2))

        lhs = 8 * sqrt(pi) / t**3 * simpson(integrand, 10, 4096)
        rhs = pi / t**3 * ((r * t) ** 2 + 3 * r * t + 3) * exp(-r * t)
        err = abs(lhs - rhs) / max(1, rhs)
        assert err < 1e-10
        error = max(error, err)
        count += 1
    for n, k, m in product(range(1, 33), range(1, 17), range(-7, 9)):
        # V35, exact two-dimensional Ramanujan identity.
        lhs = sum(
            d * ramanujan(d, m) * ramanujan(n // d, k // d)
            for d in divisors(gcd(n, k))
        )
        rhs = sum(j * j * mu(n // j) for j in divisors(gcd(n, k, m)))
        assert lhs == rhs
        count += 1
    return count, error


def prefix():
    from math import log

    count = 0
    assert 4 * 34**2 * 3**4 < 2**19
    assert 3 * 34**3 * 6**6 * 2**6 * 2 < 2**41
    assert log(2) / 4 > 1 / 8 and log(2) / 8 > 1 / 16
    assert 58 + 12 * 3 + 24 == 118
    assert 96 + 18 * 4 + 41 == 209
    for power in range(3, 13):
        N = 21
        A = 21 + 9 * power
        total = sum(F(A + 27 * j, 2**j) for j in range(N))
        total += F(2 * (A + 27 * N) + 54, 2**N)
        assert total == 96 + 18 * power
        count += 1
    # Finite angular filter with extra zero-mark modes in the heat difference.
    for k, q in product(range(8, 16), range(2, 23)):
        rho = k / 16
        levels = [
            (m, rho * (2 * pi * abs(m) + a))
            for m in range(-24, 25)
            for a in (0.0, 0.7, 3.25)
        ]
        total = fsum(exp(-x) for m, x in levels if m)
        picked = fsum(exp(-x) for m, x in levels if m % q)
        missed = fsum(exp(-x) for m, x in levels if m and m % q == 0)
        qdiff = fsum(exp(-x / 2) * (1 - exp(-x / 4)) ** 2 for _, x in levels)
        assert isclose(total, picked + missed, rel_tol=1e-14)
        assert missed <= exp(-pi * rho * q) * qdiff / (1 - exp(-pi * rho * q / 2)) ** 2
        if q <= 12:
            assert missed > 0
        count += 1
    return count


def ordinary_boxes():
    low, high = F(1414, 1000), F(1415, 1000)
    assert low**2 < 2 < high**2
    ratios = [F(16, 2**j) for j in range(4)]
    assert min(ratios) >= 2 and ratios[-1] == 2
    # Integrating sigma*(exp(-z)-exp(-sigma*z)) keeps sigma-1 at zero.
    for sigma in (F(2), F(17, 16)):
        primitive_at_zero = sigma - sigma / sigma
        assert primitive_at_zero == sigma - 1
        assert (primitive_at_zero >= 1) == (sigma == 2)
    cost = 2 + 2 * sum(x * (x - low) for x in ratios) / (4 - 2 * high)
    assert cost < 512
    assert 512**4 * 3 == 206158430208
    assert sum(F(8, 3 * side) for side in (4, 8, 32)) == F(13, 12)
    assert F(17, 10) ** 12 > 512
    from math import factorial
    assert F(31 * 3, 32) > F(29, 10)
    assert sum(F(29, 10)**j / factorial(j) for j in range(8)) > 16
    assert F(1, 2) * F(15, 16)**2 / (512 * F(17, 10)) > F(1, 2000)
    for limits in product(range(5), repeat=3):
        sides = [4, 8, 32]
        merged = sorted((side * 4**j // 2, i)
                        for i, side in enumerate(sides) for j in range(limits[i]))
        cost_total = F(0)
        for time, i in merged:
            assert sides[i] == 2 * time
            cost_total += F(1, time)
            sides[i] *= 4
        assert cost_total <= F(13, 12)
        assert sides == [s * 4**k for s, k in zip((4, 8, 32), limits)]
    for d in (2, 3):
        for n in range(1, 21):
            prefix = sum(F(d, 4**j) for j in range(n))
            assert prefix + F(4 * d, 3 * 4**n) == F(4 * d, 3)
    # w>=pi, B-w>=3*pi. Use exp(pi)>8 to bound the chord.
    assert 2 - F(1, 8) - F(2, 8**3) > 1
    return 42 + 5**3


def main():
    results = {
        "rank_one": geometry(),
        "integer_basis": winding(),
        "flow": trajectory(),
        "divisors": arithmetic(),
        "scales": scales(),
        "model": model(),
        "activation": activation(),
        "finite_prefix": prefix(),
        "ordinary_boxes": ordinary_boxes(),
    }
    results["Fourier"], error = fourier()
    results["boosted"], error2 = boosted()
    print(" ".join(f"{key}={value}" for key, value in results.items()))
    print(f"total={sum(results.values())} max_normalized_integral_error={max(error, error2):.3g}")


if __name__ == "__main__":
    main()
