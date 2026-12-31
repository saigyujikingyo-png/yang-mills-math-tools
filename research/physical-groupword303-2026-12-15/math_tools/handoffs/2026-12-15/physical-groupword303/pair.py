"""Finite checks for Pair.md. Standard library only. No output files."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import cos, exp, factorial, pi, prod, sin, sqrt

AXES = tuple(tuple(F(i == j) for i in range(4)) for j in range(4))
ONE = AXES[0]
UNITS = AXES + tuple(tuple(F(i, 2) for i in signs)
                     for signs in product((-1, 1), repeat=4))


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def tr(m):
    return sum(m[5*i] for i in range(4))


def mm(a, b):
    return tuple(sum(a[4*i+k]*b[4*k+j] for k in range(4))
                 for i, j in product(range(4), repeat=2))


def weighted(items):
    items = tuple(items)
    return tuple(sum(w*m[i] for w, m in items) for i in range(16))


@lru_cache(maxsize=None)
def rot(u, v):
    cols = tuple(mul(mul(u, x), conj(v)) for x in AXES)
    return tuple(cols[j][i] for i, j in product(range(4), repeat=2))


def proj(u):
    return tuple(i*j for i in u for j in u)


def pair_weights(d, e):
    return 1 - 3*(1-d)*(1-e)/4, (1-d)*(1-e)/4 + d*e


def check_quaternions():
    # Rotated orthonormal axes realize the exact normalized second moment.
    def pin(u, d):
        return tuple((mul(u, x), (1-d)/4 + d*(x == ONE)) for x in AXES)

    trials = 0
    strengths = ((F(0), F(0)), (F(1), F(0)), (F(0), F(1)), (F(2, 3), F(4, 5)))
    for k, (u, v, (d, e)) in enumerate(product(UNITS, UNITS, strengths)):
        x = UNITS[(7*k+5) % len(UNITS)]
        if k % 3 == 1:
            u, v, d, e = v, u, e, d
        exact = weighted((pa*pb, rot(mul(mul(a, b), x), mul(mul(b, a), x)))
                         for (a, pa), (b, pb) in product(pin(u, d), pin(v, e)))
        fourth = rot(mul(u, v), mul(v, u))
        rhs = weighted((((1-d)*(1-e)/4, rot(ONE, ONE)), (d*(1-e), proj(u)),
                        ((1-d)*e, proj(conj(v))), (d*e, fourth)))
        assert exact == mm(rhs, rot(x, x))
        assert tr(rot(u, v)) == 4*u[0]*v[0]
        r, s = F(7, 8), F(1, 3)
        assert (r-s)*rot(u, v)[0] + s*tr(rot(u, v)) == (
            (r+3*s)*u[0]*v[0] + (r-s)*sum(u[i]*v[i] for i in range(1, 4)))
        if u == v == ONE:
            q, w = pair_weights(d, e)
            assert rhs == weighted(((w, rot(ONE, ONE)), (q-w, proj(ONE))))
        trials += 1
    print(f"Quaternion matrices and trace formula: {trials} exact cases")


def check_products():
    cases = 0
    for j in range(5):
        f = F(j, 4)
        q, w = pair_weights(f, f)
        a = (1-f)/4
        assert q == 1-12*a*a and w == 4*a*a+f*f
        values = set(pair_weights(F(i, 4), F(k, 4))
                     for i, k in product(range(j+1), repeat=2))
        for x, y in values:
            assert x >= y and x <= q and x+3*y <= q+3*w
        for m in range(1, 4):
            for pairs in product(values, repeat=m):
                Q = prod(p[0] for p in pairs)
                W = prod(p[1] for p in pairs)
                for c in (0, F(1, 3), 1, 2, 3):
                    assert Q+c*W <= q**m+c*w**m
                cases += 1
    print(f"Product support bounds: {cases} exact cases")


def check_residuals():
    for k in range(64):
        values = [F(factorial(j), factorial(j+k)) for j in (1, 2, 3)]
        assert values[1]**2 <= values[0]*values[2]
    for j in range(1, 301):
        a = F(j, 1200)
        q = 1-12*a*a
        rho = 1-F(128, 9)*a*a
        trivial = min(1-3*a, F(3, 2)*(1-4*a))
        one = min(1-3*a/2-20*a*a/3, F(7, 4)-8*a+16*a*a/3)
        assert trivial <= rho and one <= rho and 1-4*a <= rho
        assert rho**27 <= q**32
    # These two differences are convex quadratics. Check both endpoints.
    for a in (F(1, 6), F(1, 4)):
        assert F(1, 2)-6*a+F(128, 9)*a*a < 0
        assert F(3, 4)-8*a+F(176, 9)*a*a < 0
    print("Residual blocks: 64 series terms, 300 exact parameter values, endpoint signs")


def profile(z, n=2048):
    # Even integrand, x = cos(theta). Simpson rule on [0, pi/2].
    h = pi/(2*n)
    def integrand(i):
        t = h*i
        return sin(t)**2*sqrt((1-z)**2+8*z*(1+z)*cos(t)**2)
    s = sum((1 if i in (0, n) else 2 + 2*(i % 2))*integrand(i)
            for i in range(n+1))
    return 8/(3*pi) * 4/pi * s*h/3


def check_limits():
    assert abs(profile(0)-8/(3*pi)) < 1e-12
    assert abs(profile(1)-128/(9*pi*pi)) < 1e-12
    # Test the scale m beta^2 by evaluating Bessel series directly.
    def multiplier(beta):
        t = 6*beta
        def bessel(n):
            return sum((t/2)**(2*k+n)/(factorial(k)*factorial(n+k))
                       for k in range(12))
        return bessel(3)/bessel(1)
    for tau in (0, 1/48, 1/12, 1/3, 1):
        z = exp(-12*tau)
        if tau:
            m = 100000
            f = multiplier(sqrt(tau/m))
            q, w = pair_weights(f, f)
            assert abs((w/q)**m-z) < 1e-5
        print(f"tau={tau:.8f}  z={z:.9f}  TV/r={profile(z):.9f}  L_inf/r={4+12*z:.9f}")


if __name__ == "__main__":
    check_quaternions()
    check_products()
    check_residuals()
    check_limits()
