"""Finite rational checks for the sparse-subsequence area test.  No file I/O."""
from fractions import Fraction as F
from math import prod


def add(p, q, weight=F(1)):
    result = [F(0)] * max(len(p), len(q))
    for i, val in enumerate(p):
        result[i] += val
    for i, val in enumerate(q):
        result[i] += weight * val
    return result


def mul(p, q):
    result = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] += a * b
    return result


def value(p, x):
    total = F(0)
    for a in reversed(p):
        total = a + total * x
    return total


def l1(p):
    return sum(map(abs, p))


def check_shear():
    # The old half-seam in (time, space) has columns (s,t/2),(0,t).
    # The new half-seam has columns (2s,0),(s,t/2).
    assert 2 * 0 - 1 * (-1) == 1
    for v in [F(1, 2**j) for j in range(1, 19)] + [F(2**j) for j in range(1, 19)]:
        r = F(2)
        grow = v >= 16
        while (r**4 < v if grow else r**4 > v):
            sides = [r] * 3
            for j in range(3):
                t = v / prod(sides)
                s = r if grow else r / 2
                old_t = t if grow else 2 * t
                assert (2 * s, 2 * old_t / 2 - old_t) == (2 * s, 0)
                if grow:
                    assert t / (2 * r) >= F(1, 8)
                    sides[j] *= 2
                    assert (t / 2) * prod(sides) == v
                else:
                    assert v / r**3 <= t <= 4 * v / r**3 and t / r <= 4
                    a = min(t / 2, r / 2)
                    assert a >= v / (2 * r**3)
                    assert v / (2 * a**4) <= 8 * r**12 / v**3
                    sides[j] /= 2
                    assert (2 * t) * prod(sides) == v
            r = sides[0]
        assert F(1, 16) <= v / r**4 <= 16
    # Three changes of space, paying the spectator area at each change.
    for j in range(12):
        r = F(2, 2**j)
        for z in (r / 2, 3 * r / 4, r):
            left = r / 4
            ratio = max((1 - left) / (z - left), (z - left) / (1 - left))
            assert ratio <= 6 / r
        for step in range(1, 4):
            assert r ** (3 - step) * r ** -3 == r ** -step
            assert r ** -step * (1 / r) ** (4 - step) == r ** -4


def check_count():
    # exp(s) >= 1+s gives F(T) >= h + T * sum lambda.
    for n in (2, 3, 8, 23, 1009):
        h = n**3
        b, tau = F(1, h), F(1, 3 * n)
        pos, neg = b / 2, -F(1, 2 * n)
        slope = (h - n) * pos + n * neg
        assert slope == -F(1, 2 * n**2)
        assert n * slope >= -1 and (1 + 1 / tau) * slope >= -1
        assert neg < -tau and h * b / tau == 3 * n
        assert (h - n) * pos**2 + n * neg**2 <= 1
    # For x >= 1/2, 1-(1+x)e^(-x) >= 1 - (3/2)/(1+1/2+1/8).
    assert 1 - F(3, 2) / (1 + F(1, 2) + F(1, 8)) == F(1, 13)


def check_filter():
    # A rational test directly in z.  Include a repeated root, a near root
    # and a tail.  The time grid is delta times the exponents of P.
    A, B, a = F(33, 32), F(65, 64), F(7, 8)
    delta = F(1, 4)
    killed = [F(1, 2), F(1, 2), F(4, 5)]
    near = [a + (B - a) * j / 100 for j in range(101)]
    tail = [F(1, 3), F(1, 4), F(1, 16)]
    R = [-(a + B) / (B - a), 2 / (B - a)]
    assert value(R, a) == -1 and value(R, B) == 1 and value(R, A) > 1
    k = 12
    t0, t1 = [F(1)], R
    for j in range(2, k + 1):
        t0, t1 = t1, add(mul([2 * u for u in R], t1), t0, -1)
        assert l1(t1) <= (2 * l1(R) + 1) ** j
    assert max(abs(value(t1, z)) for z in near) <= 1
    base = [v / value(t1, A) for v in t1]
    for root in killed:
        base = mul(base, [-root / (A - root), 1 / (A - root)])
        assert all(0 <= (z - root) / (A - root) <= 1 for z in near)
    Q = mul(base, base)
    m = 128
    P = [F(0)] * m + [c / A**m for c in Q]
    assert len(Q) - 1 == 2 * (k + len(killed)) and l1(P) <= l1(Q)
    assert all(j * delta >= 16 for j, c in enumerate(P) if c)
    assert value(P, A) == 1 and all(value(P, z) == 0 for z in killed)
    assert sum(value(P, z) for z in near) < F(1, 4)
    assert sum(value(P, z) for z in tail) <= l1(Q) * sum(z**m for z in tail) < F(1, 4)
    assert all(value(P, z) >= 0 for z in killed + near + tail + [A, F(3, 2)])
    source = [A, F(5, 8)]
    target = killed + near[::10] + tail
    gap = sum(value(P, z) for z in source) - sum(value(P, z) for z in target)
    moments = sum(c * (sum(z**j for z in source) - sum(z**j for z in target))
                  for j, c in enumerate(P) if c)
    assert gap == moments and gap >= F(1, 2)


def check_many_scales():
    # W = M^8 at the lower end.  Every half-seam time s in (E14)
    # costs at least W * min{1/T,T/M^6}/64 in the gap exponent.
    for j in range(5, 13):
        M = 2**j
        W = M**8
        for T in (M**3, F(3, 2) * M**3, 2 * M**3, F(M**4, 16), F(M**4, 8)):
            for k in range(j):
                r = 2**k
                for step in range(3):
                    old_t = F(T, (2**step) * r**3)
                    for s in (F(r), old_t / 2):
                        assert s >= F(1, 4)
                        q = W * s**2 / T
                        assert q >= W * min(F(1, T), F(T, M**6)) / 64
                        if T <= 2 * M**3:
                            assert q >= F(M**5, 128)
                        else:
                            assert q >= F(M**4, 8)
        # Test times of the form N delta through (N+2D+deg V) delta.
        delta = F(1, M**2)
        N, D = M**5, M**4
        assert M**3 <= N * delta <= (N + 2 * D + 2 * j) * delta <= 2 * M**3
        # If b <= d = 16/M^4, exp(delta*b)-exp(-delta*d) <= 4 delta*d.
        # The lower denominator is at least delta/(2 M^3).
        d = F(16, M**4)
        assert 4 * delta * d / (delta / (2 * M**3)) == F(128, M)


def check_second_polynomial():
    # Rational variables after exponentiation, with y_star = z_cut^2.
    # Include an initial high-energy point and a different endpoint tail.
    alpha, z_cut = F(1025, 1024), F(15, 16)
    y_star = z_cut**2
    high = [F(1, 2), F(4, 5)]
    V = [F(1)]
    for z in high:
        q = [-z / (alpha - z), 1 / (alpha - z)]
        V = mul(V, mul(q, q))
    assert value(V, alpha) == 1 and all(value(V, z) == 0 for z in high)
    N, D = 96, 8
    U = [F(0)] * N + V
    factor = [alpha / (alpha - y_star), -1 / (alpha - y_star)]
    for _ in range(2 * D):
        U = mul(U, factor)
    start = [alpha, F(1), z_cut, F(1, 4)] + high
    end = [y_star, F(2, 3), F(1, 8), F(1)]
    for z in start:
        assert value(U, z) >= 0
        if z >= z_cut:
            assert value(U, z) <= z**N * F(3, 4)**(2 * D)
        if z < F(1, 3):
            assert value(U, z) <= l1(U) * z**N
    assert all(value(U, y) >= y**N * value(V, y) for y in end if y <= y_star)
    diff = sum(value(U, y) for y in end) - sum(value(U, z) for z in start)
    coeff = sum(c * (sum(y**j for y in end) - sum(z**j for z in start))
                for j, c in enumerate(U) if c)
    assert diff == coeff


def check_exponents():
    # K = h^(1/3) L^(2/3).  W^(5/4) <= C (K L)^2.
    cap_h, cap_l = F(2, 3), -F(2, 3)
    assert (1 - cap_h, -cap_l) == (cap_h / 2, 1 + cap_l / 2)
    k_h, k_l = 1 - cap_h, -cap_l
    assert (2 * k_h / F(5, 4), 2 * (1 + k_l) / F(5, 4)) == (F(8, 15), F(8, 3))
    assert 1 - F(1, 4) == 3 * F(1, 4)
    # K_star L / M^5 cubed = h L^5 / M^17.
    cap = (F(2, 3), -F(4, 3), -F(2, 3))  # h, M, L powers in tau_star/b
    k_star = tuple(a - b for a, b in zip((1, -2, 0), cap))
    assert k_star == (F(1, 3), -F(2, 3), F(2, 3))
    assert tuple(3 * (a + b) for a, b in zip(k_star, (0, -5, 1))) == (1, -17, 5)
    assert (F(8, 17), F(8, 17) * 5) == (F(8, 17), F(40, 17))


if __name__ == "__main__":
    check_shear()
    check_count()
    check_filter()
    check_many_scales()
    check_second_polynomial()
    check_exponents()
    print("PASS  real-time grids, shear scales, counts, two polynomials, h^(8/17) L^(40/17)")
