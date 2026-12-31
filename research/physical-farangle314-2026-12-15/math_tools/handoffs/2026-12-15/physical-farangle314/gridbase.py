"""Finite checks for the fixed-T grid and its contour. Standard library only."""
import cmath
from fractions import Fraction as Q
from itertools import product
from math import ceil, erf, exp, fsum, pi, sin, sqrt


def geometry():
    signs = set()
    n = 0
    for T, x, a, r in product((Q(95, 2), Q(67), Q(463, 3), Q(1024)),
                              (Q(2, 3), Q(1), Q(5, 4), Q(7, 4)),
                              (0, 1, 7, 12, 16), range(-12, 13)):
        j = ceil(T/x)
        delta = Q(a, 16)
        w, q = r+delta, j+delta
        m = q-w
        assert m == j-r > 0
        t, phi = T/q, -1/(2*q)
        U, V = t/(1-w/q), 2*T/(1+w/q)
        s, h = (U-phi*V)/2, (U+phi*V)/2
        theta = h/T
        assert -V/2 + m*s == 0 and V/2 + m*h == T
        assert U*V/2 == s*T and s == t/(1-(w/q)**2)
        assert 0 <= x-t <= 2*x*x/T
        assert 0 <= s-t == T*w*w/(q*(q*q-w*w))
        signs.add((s > x)-(s < x))
        assert s+h == T/(j-r) and s-h == T/(j+r+2*delta)
        den = q*q-w*w
        assert theta == w/den
        # Differentiate T*q/den and w/den with q and w both moving.
        assert (den-2*q*m)/den**2 == -1/(j+r+2*delta)**2
        assert (den-2*w*m)/den**2 == 1/(j+r+2*delta)**2
        low, high = Q(r, j*j-r*r), Q(r+1, (j-r)*(j+r+2))
        assert low <= theta <= high
        assert (theta == low) == (a == 0)
        assert (theta == high) == (a == 16)
        n += 1
    assert signs == {-1, 0, 1}
    return n


def band(b, w):
    return 2*b if w == 0 else sin(2*pi*b*w)/(pi*w)


def along(f, p, q):
    """Eight-point Gauss integration on short oriented line segments."""
    rule = ((.1834346424956498, .3626837833783620),
            (.5255324099163290, .3137066458778873),
            (.7966664774136267, .2223810344533745),
            (.9602898564975363, .1012285362903763))
    n = ceil(5*abs(q-p))
    step = (q-p)/n
    total = 0j
    for i in range(n):
        mid = p+(i+.5)*step
        for u, v in rule:
            total += v*(f(mid-u*step/2)+f(mid+u*step/2))
    return total*step/2


def residues():
    worst = 0.
    n = 0
    for T, delta, mode in product((48, 73, 138), (0., 1e-9, .37, 1-1e-9, 1.),
                                 range(3)):
        b = (1/sqrt(T), .20, .25)[mode]
        L, Y = T//10, .2*b*T

        def H(z):
            u = z/sqrt(T)
            return (1+(.3+.2j)*u)*cmath.exp((-7.5-.2j)*u*u+(.28-.6j)*u)

        def integrand(z):
            return (H(z)*cmath.sin(pi*((2*b-1)*z+delta))
                    / (z*cmath.sin(pi*(z-delta))))

        left, right = delta-L-.5, delta+L+.5
        corners = [left-1j*Y, right-1j*Y, right+1j*Y, left+1j*Y, left-1j*Y]
        integral = sum(along(integrand, p, q)
                       for p, q in zip(corners, corners[1:]))/(2j*pi)
        expected = sum(H(r+delta)*band(b, r+delta) for r in range(-L, L+1))-H(0)
        worst = max(worst, abs(expected-integral))
        n += 1
    assert worst < 1e-11, worst
    return n, worst


def gaussian():
    # G=1. For these T, both omitted tails and shifted aliases are tiny.
    n = 0
    worst = 0.
    for T, delta, mode in product((128, 256, 512, 1024), (0., .12, .5, .87, 1.),
                                 range(4)):
        b = (1/sqrt(T), 1.5/sqrt(T), 2/sqrt(T), .25)[mode]
        L = T//4
        sampled = fsum(exp(-8*(r+delta)**2/T)*band(b, r+delta)
                       for r in range(-L, L+1))
        worst = max(worst, abs(sampled-erf(pi*b*sqrt(T/8))))
        if mode == 0:
            assert .1 < 1-sampled < .2
        n += 1
    assert worst < 1e-13, worst
    return n, worst


if __name__ == "__main__":
    print("exact grid cases", geometry())
    print("oriented contour cases, max residual", residues())
    print("Gaussian cases, max residual", gaussian())
