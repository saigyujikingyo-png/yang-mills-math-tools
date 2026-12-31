"""Offline checks for the two cuts, signed Gaussian and tail recurrence."""
import cmath
from fractions import Fraction as Q
import math


def check_geometry():
    count = 0
    for kappa in [Q(1), Q(1, 2)]:
        for q in range(2, 43):
            for t in [Q(3, 5), Q(1), Q(7, 3)]:
                for j in range(-9, 10):
                    v = Q(j, 56)
                    T = q * t
                    S = 2 * kappa * T
                    shift = -(1 + v) / (2 * q)
                    a0, a1 = t, -t * v
                    b0, b1 = 0, T * (1 - v)
                    c0, c1 = kappa * (a0 + a1), kappa * (a1 - a0)
                    d0, d1 = kappa * (b0 + b1), kappa * (b1 - b0)
                    assert c0 == kappa * t * (1 - v)
                    assert c1 == shift * S
                    assert d0 - q * c0 == 0 and d1 - q * c1 == S
                    assert a1 / b1 == -v / (q * (1 - v))
                    r0, r1 = kappa * t * (1 + v), S * shift
                    assert (r0 - r1) / (2 * kappa) == t * (1 + v)
                    assert (r0 + r1) / (2 * kappa) == 0
                    assert S / (2 * kappa) == T
                    assert (-T + q * t * (1 + v)) / (t * (1 + v)) == q * v / (1 + v)
                    b_F, b_G = (Q(1), Q(1, 2)) if kappa == 1 else (Q(1, 2), Q(1))
                    assert b_F * T == kappa * b_G * S
                    for mu, u in [(Q(-5), Q(7)), (Q(1, 5), Q(-4, 3))]:
                        d = b_G * S - mu
                        star = b_G * S - u
                        for sign in (-1, 1):
                            left = -b_F * T * t + kappa * t * (mu * (1 - sign * v) + sign * star * v)
                            assert left == -kappa * t * d + sign * kappa * t * (d - u) * v
                    count += 1
    return count


def integrate(f, a, b, n=2400):
    step = (b - a) / n
    return step * (f(a) + f(b) + sum((4 if j % 2 else 2) * f(a + j * step)
                                      for j in range(1, n))) / 3


def check_gaussian():
    count, largest = 0, 0.0
    for q in [7, 13]:
        for l in [1, q - 1, q, q + 2, 2 * q + 1, 3 * q + 2]:
            for y in [-3, -0.6, 0, 0.45, 2.6]:
                for z in [-0.3, -0.01, 0.08, 0.22]:
                    phase = cmath.exp(-1j * math.pi * l / q)

                    def integrand(x):
                        return (cmath.exp(-x * x / 2 + 1j * y * x) *
                                (math.sinh(z * x) / x if x != 0 else z))

                    raw = 1j * phase * integrate(integrand, -11, 11) / math.pi
                    H = integrate(lambda s: math.exp((s * z) ** 2 / 2) * math.cos(s * z * y), 0, 1, 200)
                    closed = (math.sqrt(2 / math.pi) * z * math.exp(-y * y / 2) * H *
                              complex(math.sin(math.pi * l / q), math.cos(math.pi * l / q)))
                    largest = max(largest, abs(raw - closed))
                    if l % q != 0:
                        assert raw.real * z * (1 if l % (2 * q) < q else -1) > 0
                    count += 1
    assert largest < 1e-11
    return count, largest


def check_tail():
    flat, chirp = 0.0, []
    for T in [12, 24, 48, 96]:
        q = T
        B = float(2 ** 44)
        sigma = 1 / (T * math.sqrt(B))
        maxerr = 0
        for j in range(-12, 13):
            y = j / 3
            m = B - y * q / (2 * math.pi * sigma)
            normal = math.erfc(y / math.sqrt(2)) / 2

            def pair(x, a):
                def sample(x):
                    v = sigma * x
                    return cmath.exp(-x * x / 2 + 1j * y * x -
                                     2j * math.pi * a * m * v * v / (q * (1 - v)))
                return (sample(x) - sample(-x)) / x if x else 2j * y

            first = 0.5 + 1j * integrate(lambda x: pair(x, 0), 0, 11) / (2 * math.pi)
            second = 0.5 + 1j * integrate(lambda x: pair(x, 1), 0, 11) / (2 * math.pi)
            flat = max(flat, abs(first - normal))
            maxerr = max(maxerr, abs(second - normal))
        chirp.append(maxerr)
    assert flat < 1e-12
    assert all(b < a / 7 for a, b in zip(chirp, chirp[1:]))
    return 100, flat, chirp


def check_steps():
    count = 0
    for initial in [Q(1), Q(1, 2)]:
        for T in [7, 21, 55]:
            for q0 in [17, 49, 109]:
                kappa, V, x = initial, Q(T), Q(T, q0)
                for i in range(21):
                    assert V / x == 2 ** i * q0
                    if i % 2 == 0:
                        j = i // 2
                        assert V == 2 ** j * T
                        assert x == Q(T, q0 * 2 ** j)
                        assert (V / T) ** 2 * (Q(T, q0) / x) ** 4 == 2 ** (6 * j)
                    V, x, kappa = 2 * kappa * V, kappa * x, 1 / (2 * kappa)
                    count += 1
    return count


def check_envelope():
    count = 0
    for r in range(32, 1025):
        s = 4 * r // 3
        assert (s + 1) ** 2 <= 2 * r ** 2
        assert 4 * (2 ** r) <= 2 ** (s - 1)
        assert 9 * s - 1 >= 12 * r - 10
        for b in [s, s + 1]:
            smallest = (2 ** (8 * b)) * (2 ** b + 1 - 4 * 2 ** r)
            assert smallest >= 2 ** (12 * r - 10)
            count += 1
    for r in range(1, 9):
        for j in range(17):
            a = 2 * math.pi * j / 17
            n = 2 ** r
            z = abs(sum(cmath.exp(1j * a * k) for k in range(n + 1))) ** 2
            f = sum((n + 1 - abs(k)) * cmath.exp(1j * a * k) for k in range(-n, n + 1))
            assert abs(z - f) <= 1e-8
            count += 1
    return count


if __name__ == "__main__":
    print("basis and shifts", check_geometry())
    print("Gaussian count and max absolute error", check_gaussian())
    print("tail count, flat error, chirp errors", check_tail())
    print("recurrences", check_steps())
    print("two-shell and finite angle checks", check_envelope())
