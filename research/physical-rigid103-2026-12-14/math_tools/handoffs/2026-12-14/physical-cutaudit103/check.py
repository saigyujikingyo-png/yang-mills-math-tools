#!/usr/bin/env python3
"""Offline exact checks for the independent two-cut audit. No file writes."""
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt


def sphere():
    # Machin's identity. 4*atan(1/5) has tangent 120/119 and is in (0,pi/2).
    t = F(1, 5)
    t2 = 2*t/(1-t*t)
    t4 = 2*t2/(1-t2*t2)
    assert t4 == F(120, 119) and (t4-F(1, 239))/(1+t4/239) == 1
    pi_lower = 16*sum((-1)**i*t**(2*i+1)/(2*i+1) for i in range(4))-F(4, 239)
    assert pi_lower > F(3141, 1000)
    b1, b2, delta = F(1, 50), F(59, 10000), F(33, 1000)
    assert 8/(9*pi_lower)-F(1, 4) < delta
    assert (F(1, 4)-8/(15*pi_lower))/4 > b1
    assert (F(1, 4)-32/(45*pi_lower))/4 > b2
    assert delta/9 < F(16, 25)*b2
    assert 1/(128*(1-F(3, 5))) <= b1
    for lo, hi in [(F(3, 5), F(7, 10)), (F(7, 10), F(4, 5))]:
        assert (1/(128*(1-hi))-b1)*(F(16, 25)-lo*lo) < b2*lo*lo
    # Polynomial identity checks on more rational nodes than the degree in
    # each variable. The analytical use of the identities is in SPHERE.md.
    grid = [F(i, 11) for i in range(10)]
    for u in grid:
        assert F(16, 9)*(1-u)**2-(F(16, 25)-u**2) == F(25, 9)*(u-F(16, 25))**2
        assert (2*(1+u)*(1+u+u*u/2)-9*u ==
                (u-F(2, 3))**2*(u+F(13, 3))+u/3+F(2, 27))
    for y, z in product(grid, repeat=2):
        # -F'(t)/w(t); y=t, z=R.
        assert y*(1+3*z*y/4)-(1-y*y)*z/4 == y+z*(y*y-F(1, 4))
        # Paired cosines after factoring out cos(delta)cos(eta).
        x = y*z
        assert (1+x)**3-(1-x)**3 == 2*x*(3+x*x)
        assert ((1-x)**3*(y+z)-(1+x)**3*(y-z) ==
                2*z*(1-3*y*y+(3-y*y)*x*x))
        # Derivative numerator in (A3), y now denotes squared tangent.
        den = 1-3*y+(3-y)*z
        numerator = 2*(y+z)*den + (3+z)*den - 2*(3+z)*(y+z)*(3-y)
        assert numerator == 3*(1-z)**2-y*(z*z+6*z+25)
    # Moments of (1-T^2)^(1/2), multiplied by pi.
    integ = lambda n: F(2, n+1) if n % 2 == 0 else F(0)
    assert 2*(integ(0)-integ(2))/3 == F(8, 9)
    assert 2*(integ(2)-integ(4)) == F(8, 15)
    assert F(2, 3)*(integ(0)-2*integ(2)+integ(4)) == F(32, 45)
    print("S3   signed radial pairing, tangent and angular coefficients verified")


def end_value(c, d, t):
    # Solve the tridiagonal system for a half-band by forward elimination.
    diag, rhs = 1-12*c, c
    for _ in range(1, d):
        diag, rhs = 1-12*c-c*c/diag, c*rhs/diag
    return rhs/(diag-t*c)


def noise_average(lam, d):
    return (lam**(2*d)*(1-lam**2)**2 /
            ((1-lam**(2*d+2))*(1-lam)*(1+lam**(2*d+1))))


def finite_guide(beta, length, lam, avg, threshold):
    d = length//2-1
    r = max(10, d)
    assert r < 4*length
    rho, eps = 14*beta/4, lam**(2*d)/1000
    def first_passing(predicate):
        left, right = 0, 1
        while not predicate(right):
            left, right = right, 2*right
        while left+1 < right:
            mid = (left+right)//2
            if predicate(mid):
                right = mid
            else:
                left = mid
        return right
    sweeps = first_passing(lambda k: rho**k <= eps)
    constant = 12*(6+27*beta/2)
    n = first_passing(lambda i: 36*(constant/(i*i))**r <= (1-rho)**2*eps**2)
    assert n >= 2
    scale = 10**100
    root_up = F(1+isqrt((scale*scale*avg.numerator)//avg.denominator), scale)
    assert root_up**2 >= avg
    full = 12*beta*1024*length**3*(root_up+6*eps)**2/F(69, 100)
    assert full < threshold
    print(f"finite K={sweeps}, r={r}, n={n}   U0<={float(full):.12g}")


def bands():
    cases = [
        # beta, l, lambda, strict upper thresholds for J and inf U_0
        (F(1, 512), 4, F(1, 2000), F("3.85e-4"), F("5.57e-4")),
        (F(1, 8), 8, F(51, 1000), F(".01451"), F(".02103")),
        (F(1, 8), 64, F(51, 1000), F("3.13e-72"), F("4.53e-72")),
        (F(1, 4), 64, F(27, 100), F("5.27e-27"), F("7.64e-27")),
        (F(7, 25), 64, F(59, 100), F("5.81e-6"), F("8.41e-6")),
    ]
    log2_lower = 2*(F(1, 3)+F(1, 81))
    assert log2_lower > F(69, 100)
    n = 0
    for beta, length, lam, j_bound, u_bound in cases:
        c = beta/4
        c_star = 1/(12+lam+1/lam)
        assert c <= c_star < F(1, 14)
        d = length//2 - 1
        assert d >= 1 and 2*d+2 == length
        for t in [F(i, 16) for i in range(17)]:
            a = lam**(2*d+1)*(t-lam)/(1-t*lam)
            v = [(lam**i+a/lam**i)/(1+a) for i in range(d+2)]
            assert min(v) >= 0 and v[0] == 1 and v[d+1] == t*v[d]
            for i in range(1, d+1):
                mass = 12*v[i]+v[i-1]+v[i+1]
                assert v[i] == c_star*mass and v[i] >= c*mass
            assert end_value(c, d, t) <= end_value(c_star, d, t) == v[d]
            assert v[d] == lam**d*(1-lam*lam)/(1-lam**(2*d+2)-(lam-lam**(2*d+1))*t)
            n += 1
        avg = noise_average(lam, d)
        # For a reciprocal affine function the integral of its square is
        # the product of endpoint values.
        assert avg == end_value(c_star, d, F(0))*end_value(c_star, d, F(1))
        assert avg < end_value(c_star, d, F(1))**2
        volume = 1024*length**3
        j = 12*beta*volume*avg
        u = j/F(69, 100)
        assert j < j_bound and u < u_bound
        print(f"beta={str(beta):>5} l={length:2} d={d:2}   J<={float(j):.12g}"
              f"   inf U0<={float(u):.12g}")
        finite_guide(beta, length, lam, avg, u_bound)
    print("band tridiagonal comparisons", n)


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)] for row in a]


def power(a, n):
    result = [[int(i == j) for i in range(len(a))] for j in range(len(a))]
    while n:
        if n % 2:
            result = mul(result, a)
        a = mul(a, a)
        n //= 2
    return result


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def section(a, b):
    return [[u-v for u, v in zip(row, other)] for row, other in zip(a, b)]


def squared_norm(a):
    return sum(x*x for row in a for x in row)


def angular():
    # Scalarization by the adjugate works for singular filters as well.
    def cofactor(t, i, j):
        a, b = [[y for col, y in enumerate(row) if col != j]
                for line, row in enumerate(t) if line != i]
        return (-1)**(i+j)*(a[0]*b[1]-a[1]*b[0])
    count = 0
    for diagonal in product([0, F(1, 3), F(7, 8), 1], repeat=3):
        h = [[int(i == j)-F(x*y, 7) for j, y in enumerate([1, 2, 3])]
             for i, x in enumerate([1, 2, 3])]
        t = mul([[x*v for x, v in zip(row, diagonal)] for row in h], h)
        adj = [[cofactor(t, j, i) for j in range(3)] for i in range(3)]
        det = diagonal[0]*diagonal[1]*diagonal[2]
        assert mul(t, adj) == [[det*int(i == j) for j in range(3)] for i in range(3)]
        assert 0 <= 1-det <= 3*max(1-v for v in diagonal)
        count += 1
    print("scalar angular projection, singular and invertible", count)


def cut_grams():
    # Rectangular positive half-kernel. Use squares of affinities to keep
    # both conditional and unconditional computations exactly rational.
    count = 0
    for r in [[[3, 1], [2, 7], [4, 3]], [[1, 3], [2, 6], [3, 9]],
              [[2, 3, 4], [1, 2, 6]]]:
        t, h = mul(r, transpose(r)), mul(transpose(r), r)
        for p in [2, 3, 7, 16]:
            q = 32*p
            a, b = power(h, p), power(h, q)
            cross = sum(x*y for row, row2 in zip(a, b) for x, y in zip(row, row2))
            z, u = squared_norm(a), squared_norm(b)
            assert cross == trace(power(t, p+q))
            assert z == trace(power(t, 2*p)) and u == trace(power(t, 2*q))
            lower = min(F(sum(x*y for x, y in zip(r1, r2))**2,
                          sum(x*x for x in r1)*sum(y*y for y in r2))
                        for r1, r2 in zip(a, b))
            assert 0 < lower <= F(cross**2, z*u) <= 1
            count += 1
    print("positive half-kernel and conditional affinity comparisons", count)


def rank():
    # Conservative Wilson plaquette constant and one untouched SU(2) edge.
    assert 4*(F(16, 3)+(3+F(1, 16))*F(51, 10)+3*F(11, 10)) < 100
    for a, b in [(F(51, 10), 162), (F(11, 10), 3)]:
        assert sum(a**i/factorial(i) for i in range(20)) > b
    beta = F(2**24)
    assert 10*24/beta < 1
    delta, top = 101/beta, F(2**14)
    assert (4-delta)/(1+8*top) > delta
    one = (4-delta)*17*F(69, 100)/32-delta*top/4
    assert one > F(7, 5)
    print("one untouched SU2 edge  hidden square >", 4*one, "> 28/5")
    # Pointwise matrix estimate in R3, with P, T and R not assumed to commute.
    def rotated_diag(vec, entries):
        h = [[int(i == j)-F(2*x*y, sum(u*u for u in vec))
              for j, y in enumerate(vec)] for i, x in enumerate(vec)]
        return mul([[x*v for x, v in zip(row, entries)] for row in h], h)
    count = 0
    for d, k, spectrum in product(range(5), range(5), product([0, F(1, 2), F(7, 4)], repeat=4)):
        p = rotated_diag([1, 2, -1, 3], [int(i < d) for i in range(4)])
        r = rotated_diag([3, -1, 2, 1], [int(i >= k) for i in range(4)])
        t = rotated_diag([2, 2, 4, -1], spectrum)
        assert max(0, d-k) <= trace(mul(r, p)) <= 4*trace(mul(r, t))+8*squared_norm(section(t, p))
        count += 1
    print("rank projection comparisons", count)


if __name__ == "__main__":
    assert __debug__
    sphere()
    bands()
    angular()
    cut_grams()
    rank()
