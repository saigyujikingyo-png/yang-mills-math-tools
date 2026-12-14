"""Exact arithmetic for (A), (B), (17) and numerical checks of the slit map."""

from fractions import Fraction as F
from math import atan, cos, exp, hypot, isclose, log1p, pi, sqrt, tan


def product(*polynomials):
    """Coefficient order starts at degree zero."""
    result = [1]
    for factors in polynomials:
        accum = [0] * (len(result) + len(factors) - 1)
        for i, a in enumerate(result):
            for j, b in enumerate(factors):
                accum[i+j] += a*b
        result = accum
    return result


def exact_constants():
    pi_upper = F(22, 7)
    # Integrating x^4 (1-x)^4 / (1+x^2) from zero to one gives 22/7 - pi > 0.
    quotient = [4, 0, -4, 0, 5, -4, 1]
    expansion = product(quotient, [1, 0, 1])
    expansion[0] -= 4
    assert expansion == [0, 0, 0, 0, 1, -4, 6, -4, 1]
    assert sum(F(a, j+1) for j, a in enumerate(quotient)) == pi_upper

    # (A), r = 3 y for y <= 1/6. Otherwise use 15 B <= H.
    assert F(64*6, 47*15) < F(3, 5)
    assert pi_upper**2 / 8 < F(5, 4)
    assert 24 * (2 - F(1, 6)/4) == 47
    lhs = product([3*47*9], [8, 3], [24, 47])
    rhs1 = product([5*64], [4, 3], [4, 3], [24, 47])
    rhs2 = product([5*64*30], [4, 3], [3, 0, 1])
    residual = [a-b-c for a, b, c in zip(lhs+[0], rhs1, rhs2, strict=True)]
    assert residual == [5568, 57152, -289551, -164160]
    assert sum(F(x, 6**i) for i, x in enumerate(residual[1:])) == F(8667, 2)
    print("(A) polynomial coefficients", residual, "lower bound", residual[0])

    # (B), tau = 2.
    r, length = F(2, 25), 2
    assert r / (2*(length+r)) == F(1, 52)
    d = r / (4+r) + r/4
    assert d == F(101, 2550)
    cmax = F(1, 540)
    x = (pi_upper / 52)**2 / 2
    assert x / (1-x) < cmax
    m1 = F(47, 64)*d + cmax/2 - 16*cmax
    m2 = 12*F(47, 64)*d - ((1+cmax)/3 + r/(4*length))
    assert m1 > 0 and m2 > 0
    print("(B) contraction and trace margins", m1, m2)

    # Fixed radii after SLIT (17).
    prefactor = 320*pi_upper / 47
    assert prefactor < 22
    for denominator, prev, current in [(64, F(11, 8), 470), (192, F(1, 2), 1408)]:
        assert 4*prefactor / denominator < prev
        assert prefactor * denominator / 3 < current
    print("SLIT (17) fixed radii verified")


def linear_constants():
    # Tail from 1/5! is bounded by a geometric series of ratio 1/6.
    emax = F(30, 11)
    assert F(65, 24) + F(1, 120)/(1-F(1, 6)) < emax
    assert emax + 1/(1+emax+emax**2) < F(17, 6)
    lhs = product([270*47], [17, 6], [F(3, 5), F(1, 6)])
    rhs1 = product([270*64*F(1, 27)], [13, 3], [13, 3])
    rhs2 = product([270*64*F(1, 8)], [0, 1], [13+F(3, 5), 3])
    m = [a-b-c for a, b, c in zip(lhs, rhs1, rhs2, strict=True)]
    assert m == [21278, 2343, 450]
    lhs = product([45*47], [7, 96], [F(3, 5), 8])
    rhs = product([45*64], [5, 48], [F(5, 9), F(34, 3)])
    n = [a-b for a, b in zip(lhs, rhs, strict=True)]
    assert n == [883, 264, 57600]
    print("(I) linear estimates, residuals", list(map(int, m)), list(map(int, n)))
    assert F(64, 47) * F(16, 12*20) == F(64, 705)
    for j in range(101):
        h = j/100
        for k in range(21):
            v = 1 + 3*k/20
            for w in (0, 0.001, h/2, h, h+0.01, h+1, 5):
                left = min(1, exp(v*(h-w)))
                right = exp(-4*w) + (4/3+1.5*h)*(exp(-w)-exp(-4*w))
                assert left <= right + 1e-14
                if v == 1:
                    assert left-exp(-16*w) <= exp(h)*(exp(-w)-exp(-32*w)) + 1e-14


def probabilities(length, r, eps):
    z = pi / (2*(length+r))
    h = tan(z*(length-eps))
    b = hypot(1, h)
    v = sqrt(tan(z*length)**2 - h*h)
    left = 2/pi * (atan(v/h)-atan(v/b))
    right = 2/pi * atan(v/b)
    slit = 2/pi * atan(h/v)
    assert min(left, right, slit) > 0
    assert isclose(left+right+slit, 1, abs_tol=1e-14)
    return left, right


def map_samples():
    tests = 0
    for length in [1, 2, 3]:
        for r in [2/25, 1/4, 1, 5, 10]:
            left, right = probabilities(length, r, length*1e-8)
            expected = 1/cos(pi*r/(2*(length+r)))-1
            assert isclose(left/right, expected, rel_tol=1e-5)
            tests += 1
    # Truncating [0, 1] to the first energy produces strictly positive e_k.
    truncation = log1p(exp(-4))/4
    errors = [truncation / probabilities(2, 2/25, 10**(-j))[1] for j in (3, 5, 7)]
    assert errors[1] > 9*errors[0] and errors[2] > 9*errors[1]
    print("Slit map samples", tests, "fixed-cutoff errors", errors)


if __name__ == "__main__":
    exact_constants()
    linear_constants()
    map_samples()
