"""Finite checks for physical-pack113. Standard library only, no writes."""

from cmath import exp
from fractions import Fraction as F
from math import gcd, pi, sin


def reflection_and_chain_rule():
    """Differentiate a finite R6 right side before exchanging its variables."""
    count = 0
    max_error = 0.0
    for d in range(1, 14):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            b = pow(a, -1, d)
            beta = -F(b, d)
            T = 0.75 - 0.2j
            B = 1.1
            t_star = 1 / (d * d * T)
            b_star = 1 / (d * d * B)
            for m in (1, 2, 5):
                for v in (0.0, 0.2, 1.4):
                    u = 2 * pi * m + v
                    phase = exp(2j * pi * m * b / d)

                    def right(w):
                        r = 1 / (d * d * w)
                        first = phase * exp(-r * u - t_star * v)
                        second = phase.conjugate() * exp(-r * v - t_star * u)
                        return (r + t_star) ** 2 + first + second

                    # Check the sign in d/dB Z_beta(T*, B*) independently.
                    p = exp(2j * pi * m * float(beta))
                    dual_a = p * v * exp(-t_star * u - b_star * v)
                    dual_c = p.conjugate() * u * exp(-t_star * v - b_star * u)
                    derivative = -(2 * (t_star + b_star) - dual_a - dual_c) / (
                        d * B
                    ) ** 2
                    h = 2e-5
                    numerical = (right(B + h) - right(B - h)) / (2 * h)
                    error = abs(derivative - numerical)
                    max_error = max(max_error, error)
                    assert error < 6e-9
                    count += 1
    return count, max_error


def triangular_kernels():
    """Test the actual triangular integral against its closed form."""
    n = 3000
    cases = 0
    for width in (1, 2, 17, 99):
        for gap in (0.0, 0.125, 0.9, 1.0, 2.25, 5.0, 19.0):
            z = gap / (2 * width)
            exact = ((sin(z) / z) if z else 1.0) ** 2 / width
            # Symmetric composite trapezoidal rule on the two linear pieces.
            approx = (1 + 2 * sum(
                (1 - k / n) * exp(1j * gap * k / (n * width)).real
                for k in range(1, n)
            )) / (n * width)
            assert abs(approx - exact) < 1e-7
            if gap <= 1:
                assert exact >= 1 / (2 * width)
            cases += 1
    return cases


def reciprocal_segments():
    cases = 0
    for d in (1, 2, 5, 13):
        for x in (1, 3, 127, 256, 8192):
            for k in range(-14, 7):
                delta = F(2) ** k
                for frac in (F(1, 2), F(2, 3), F(3, 4), F(1)):
                    theta = frac * delta
                    if theta < F(2, x):
                        continue
                    eps = F(1, x)
                    norm = eps**2 + theta**2
                    s = eps / (d**2 * norm)
                    y = theta / (d**2 * norm)
                    jac = d**2 * norm**2 / (theta**2 - eps**2)
                    s0 = 1 / (2 * d**2 * x * delta**2)
                    assert s0 <= s <= 8 * s0
                    assert y <= 2 / (d**2 * delta)
                    assert jac <= F(25, 12) * d**2 * delta**2
                    assert 2 / s0 == 4 * d**2 * x * delta**2
                    cases += 1
    return cases


def contraction():
    assert 2 * (3 + 8 * 2) == 38
    assert 2 + 14 * 7 * 4 == 394
    k = 200000
    h = 8192
    assert 2 * F(25, 12) * 394 * 38 * 3 < k
    ratio = F(128 * k, h**2) * F(8, 7)
    assert ratio < F(1, 2)
    for b in (F(1, 20), F(3, 5), F(7), F(19, 2)):
        assert b**2 * b**-4 == (1 / b) ** 2
    return ratio


def projection():
    cases = 0
    for q in range(1, 32):
        for j in range(q):
            direct = sum(
                exp(-2j * pi * k * j / q) / (q // gcd(k, q))**4
                for k in range(q)
            ) / q
            via_divisors = F()
            for d in range(1, q + 1):
                if q % d:
                    continue
                c = sum(
                    exp(2j * pi * j * b / d)
                    for b in range(d) if gcd(b, d) == 1
                )
                assert abs(c - round(c.real)) < 1e-11
                via_divisors += F(round(c.real), q * d**4)
            assert via_divisors > 0
            assert abs(direct - float(via_divisors)) < 1e-11
            # Conversion from U-length and V-window to m-length and 2V.
            assert F(2) * F(1, 2) * F(1, 2) == F(1, 2)
            cases += 1
    return cases


def shells():
    ratio = F(23, 20)
    assert 2 * 3 * 7 > 40  # pi > 3, so s = 2 pi n < 40 has n <= 6.
    for n in range(1, 7):
        assert int(ratio * n) == n
        assert all(F(k, n) < 1 / ratio for k in range(1, n))
    assert ratio / (1 + ratio)**2 == F(460, 1849)
    assert F(460, 1849) * 36 > F(529, 64)
    for r in (F(101, 100), F(9, 8), ratio):
        x, z = r / (1 + r), 1 / (1 + r)
        assert x + z == x / r + r * z == 1
        assert x * z >= F(460, 1849)
    # An endpoint countercheck for the strict condition r > 1.
    x, z = F(99, 100), F(1, 100)
    assert x + z == 1 and 4 * F(22, 7)**2 * x * z < F(529, 64)


def harmonic_tests():
    """Exact cancellation of Laguerre rows after the swap and shell moments."""
    from math import comb, factorial

    def row(j):
        return [
            (-1)**p * comb(j + 1, p + 1) * (factorial(j) // factorial(p))
            for p in range(j + 1)
        ]

    for k in range(17):
        coefficients = [
            (-1)**j * comb(k + 1, j) * comb(k + 1, j + 1)
            for j in range(k + 1)
        ]
        target = {(j, k - j): c for j, c in enumerate(coefficients)}
        result = {}
        for j, c in enumerate(coefficients):
            for b, u in enumerate(row(j)):
                for a, v in enumerate(row(k - j)):
                    result[a, b] = result.get((a, b), 0) + c * u * v
        assert {key: c for key, c in result.items() if c} == target
        assert all(coefficients[k - j] == (-1)**k * c
                   for j, c in enumerate(coefficients))
        if k in (2, 4):
            for x in range(7):
                for z in range(7):
                    s, t = x + z, x * z
                    direct = sum(c * x**j * z**(k - j)
                                 for j, c in enumerate(coefficients))
                    expected = (3 * (s**2 - 5*t) if k == 2 else
                                5 * (s**4 - 14*s**2*t + 42*t**2))
                    assert direct == expected
    assert F(-24, 9 * 2**4) == F(-1, 6)
    assert 1 - F(7, 2) * F(4, 5) + F(21, 8) * F(24, 35) == 0
    assert F(7, 6) * F(24, 35) == F(4, 5)
    assert F(8, 5) / 120 == F(1, 75)
    # The central point contributes one to the third power sum.
    assert 5 * F(21, 16)**2 - 18 * F(21, 16) + 15 < 0
    margins = []
    for c in (0, 1):
        for m in (F(5, 4), F(21, 16)):
            r = 9 * m / 4
            assert 4*r/5 - F(3, 8) < 2
            b, s = (r - c) / 2, (4*r/5 - c) / 2
            assert s == 4*b/5 - F(c, 10)
            assert F(12, 5) - 3*b < 0
            margin = (3*b*s - b**3)/2 - s + F(3, 16)
            assert margin > 0
            margins.append(margin)
    return min(margins)


def fifth_symmetric_obstruction():
    """Generate scaled H_k from binomial coefficients, then invert the moments."""
    from math import comb

    moments = [F(1)]
    for k, multiplier in ((2, 0), (4, -24), (6, 216), (8, 456)):
        row = [(-1)**j * comb(k + 1, j) * comb(k + 1, j + 1)
               for j in range(k + 1)]
        # Subtract the basis (x+z)^(k-2j) (xz)^j in increasing order.
        polynomial = []
        for j in range(k // 2 + 1):
            value = row[j]
            polynomial.append(F(value, 4**j))
            for i in range(j, k - j + 1):
                row[i] -= value * comb(k - 2*j, i - j)
        assert not any(row)
        first = sum(c * F(4, 5)**i for i, c in enumerate(polynomial))
        second = first * F(multiplier, 9 * 2**k)
        known = sum(c * m for c, m in zip(polynomial, moments))
        moments.append((second - known) / polynomial[-1])
    assert moments == [1, F(4, 5), F(52, 75), F(232, 375), F(1052, 1875)]
    e5 = []
    for center in (0, 1, 2):
        power = [(F(18, 5) * m - center)/2 for m in moments]
        elementary = [F(1)]
        for k in range(1, 6):
            elementary.append(sum((-1)**(j-1) * power[j-1] * elementary[k-j]
                                  for j in range(1, k+1)) / k)
        e5.append(elementary[5])
    assert e5 == [F(-69, 125000), F(-6033, 4000000), F(-143, 15625)]
    return " ".join(map(str, e5))


def sparse_countercheck():
    for n in range(2, 11):
        start = n**5
        total = sum(n for m in range(start, 2 * start) if m % n == 0)
        assert total == start
        assert n * total == n**6
        assert total // n == n**4
        for j in range(n):
            for h in range(1, 3 * n + 1):
                count = (j + h) // n - j // n
                assert abs(n * count - h) < n


if __name__ == "__main__":
    count, error = reflection_and_chain_rule()
    print("reflected derivative", count, "max discrepancy", f"{error:.3g}")
    print("triangular kernel", triangular_kernels())
    print("reciprocal segments", reciprocal_segments())
    print("contraction factor", contraction())
    print("residue projections", projection())
    shells()
    print("shell obstruction minimum endpoint margin", harmonic_tests())
    print("fifth symmetric coefficients", fifth_symmetric_obstruction())
    sparse_countercheck()
    print("paired shells and sparse counterexample passed")
