"""Finite algebra checks for Filter.md, using exact rational arithmetic."""
from fractions import Fraction as Q
from math import comb, factorial, prod


def check_second_coefficient():
    # Differentiate the roots at b^2=0 by implicit differentiation.
    checks = 0
    for m in range(6, 17):
        n, eta, d = 2**m, Q(1, 2**m), Q(1, 8)
        x = [1 + eta * Q(2*j-m-1, m) for j in range(1, m+1)]
        assert sum(x) == m and n*m*eta**2 <= 1
        assert eta+d < Q(3, 20) and n*d**m < (Q(1, 2)-eta)**m
        velocities = [-d**m / prod(r-s for s in x if r != s) for r in x]
        h = [Q(1)] + [Q(0)] * (4*m)
        for r in x:
            for k in range(1, len(h)):
                h[k] += r*h[k-1]
        for t in range(1, 5*m+1):
            actual = -n*t*sum(r**(t-1)*v for r, v in zip(x, velocities))
            expected = t*Q(1, 4)**m*h[t-m] if t >= m else 0
            assert actual == expected
            if t >= m:
                assert actual >= m*comb(t, m)*Q(1, 4)**m*(1-eta)**(t-m)
            if t == 5*m:
                assert 2*actual >= Q(1, 5)*Q(5, 4)**t
            checks += 1
    # Lower bound log(1+x) by 2x/(2+x), upper bound by x-x^2/2+x^3/3.
    a_lower = Q(2, 11)
    u2 = Q(1, 16)**2
    z = Q(3, 20)
    assert a_lower > Q(1, 6)
    assert a_lower*(1-u2)-u2-(z-z*z/2+z**3/3) > Q(1, 32)
    return checks


def check_filtered_numerator():
    # Divide out exp(zeta * sum f). Both sides of (4) are polynomials.
    checks = 0
    for count in range(1, 8):
        roots = [Q(2*j+3, 7) for j in range(count)]
        f = [r*r*(1-r) for r in roots]
        for s in (5, 6, 7):
            for platform in (1, 1000):
                t0 = sum(r**s for r in roots)-platform
                t1 = sum(r**s*x for r, x in zip(roots, f))
                for y in (Q(-7, 5), Q(0), Q(1, 8), Q(49, 4)):
                    den = prod(1-y*x for x in f)
                    removed = [prod(1-y*v for k, v in enumerate(f) if k != j)
                               for j in range(count)]
                    lhs = sum(r**s*c for r, c in zip(roots, removed))-platform*den
                    rhs = den*(t0+y*t1) + y*y*sum(
                        r**s*x*x*c for r, x, c in zip(roots, f, removed))
                    assert lhs == rhs
                    checks += 1
    return checks


def check_interpolation():
    checks = 0
    for n in range(2, 14):
        nodes = [Q(2*j-n+1, n) for j in range(n)]
        for b in (Q(-1), Q(1), Q(1, 7), Q(-3, 5)):
            factors = [prod((b-y)/(x-y) for y in nodes if x != y) for x in nodes]
            assert sum(map(abs, factors)) <= Q((2*n)**(n-1), factorial(n-1))
            for k in range(n):
                assert sum(v*x**k for v, x in zip(factors, nodes)) == b**k
                checks += 1
    return checks


if __name__ == "__main__":
    print("second coefficients", check_second_coefficient())
    print("filtered numerators", check_filtered_numerator())
    print("interpolation", check_interpolation())
