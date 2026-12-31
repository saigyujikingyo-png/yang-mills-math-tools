"""Finite checks for B1–18.  Standard library only, no files or network."""
from cmath import sqrt as csqrt
from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, exp, fsum, hypot, isclose, pi, sin


def check_nodes():
    """Use the actual thermal edge s as length unit.  Both periods are rational."""
    count = 0
    for j, v, r in product(range(28, 104, 3), range(-4, 5), range(-14, 15)):
        q = j + Q(v, 16)
        w = r + Q(v, 16)
        m = q - w
        assert m == j - r > 0
        t = w / q
        # U/s=1+t and V/(2s)=q(1-t).
        U, V = 1 + t, 2*q*(1 - t)
        phi = -1/(2*q)
        time, h = (U - phi*V)/2, (U + phi*V)/2
        R = V/2 + m*h
        assert time == 1 and h == t and -V/2 + m*time == 0
        assert R == q*(1 - t*t) == U*V/2
        assert h/R == w/(q*q - w*w)
        # Derivatives along (q,w) -> (q+v,w+v).
        den = q*q - w*w
        assert 1/q - (q-w)/den == w*(q-w)/(q*den)
        assert (den - 2*w*(q-w))/den**2 == 1/(q+w)**2
        if v == 0:
            # Reflection maps L(t) to -L(-t) - 2j B(-t).
            assert -V/2 == j*(1+t)-2*j
            assert -V/2 == -j*(1+t)+2*j*t
        count += 1
    return count


def check_target():
    count = 0
    for a, b, d in product(range(100, 581, 10), range(4, 13), range(7)):
        T, x = Q(a, 3), Q(b, 8)
        h = Q(1, 128)*Q(1, 10**d)/T
        j = ceil(T/x)+1
        s = T/j - h
        c2 = s*s - h*h
        q = s*T/c2
        delta = q-j
        assert 0 < delta == j*h/(s-h) == q*h/s <= Q(1, 4)
        assert 0 < x-s < (2*x*x+1)/T
        assert c2*q == s*T and delta/(q*q - delta*delta) == h/T
        assert c2*q*q/(q*q - delta*delta) == s*s
        assert c2*(q*q - delta*delta) == T*T
        count += 1
    return count


def check_matrix():
    """Two by two noncommuting affine Hermitian pencils with a collision case."""
    count = 0
    for i, j, u, v, N in product(range(4, 8), range(4, 8),
                                   (-0.5, 0., 0.375), (-.25, .01, .15), (8, 32, 88)):
        def eig(z):
            a = i/12 + z/32
            d = j/12 - z/32
            b = z/16
            t = (a + d)/2
            y = csqrt(((a-d)/2)**2 + b*b)
            return t+y, t-y
        real = eig(u)
        assert all(t.imag == 0 and .25 < t.real < 1 for t in real)
        base = sum(t.real**N for t in real)
        moved = sum(abs(t)**N for t in eig(complex(u, v)))
        # ||A'|| <= 1/8, d >= 1/4, so |r|^2 <= d^2 (1+v^2/4).
        assert moved <= exp(N*v*v/8)*base*(1+1e-12)
        count += 1
    return count


def sinc(t):
    return 1. if t == 0 else sin(pi*t)/(pi*t)


def sinc_prime(t):
    if abs(t) < 1e-4:
        return -pi*pi*t/3 + pi**4*t**3/30
    return (cos(pi*t)-sinc(t))/t


def check_contour():
    """Damped interpolation on entire test functions, including tiny seam gaps."""
    error = 0.
    count = 0
    for T, delta, alpha, c in product((512, 768, 1024), (0., -.25, .125, 1e-6, 1e-9),
                                      (.125, -.375, 1.), (-.125, .25)):
        # f(w)=delta (alpha*w+c*w^2) exp(w^2/(2T))/T.  A=4.
        L = T//8
        def term(r):
            z = r+delta
            return ((alpha*z+c*z*z)*exp(-3.5*z*z/T)
                    *sinc(z/16)**8 * sinc_prime(-z))
        # Normalize away delta/T before comparing; delta=0 uses the limiting test.
        got = fsum(term(r) for r in range(-L, L+1))
        error = max(error, abs(got-alpha))
        count += 1
    assert error < 1e-10
    return count, error


def check_dyadic():
    count = 0
    for k in range(0, 34):
        for M in (2**k - 1, 2**k + 1, 3 * 2**k):
            cut = (1+M).bit_length()-1
            for last in (2, 16, 60, 240):
                total = sum(min(1, Q(1+M, 2**r)) for r in range(last+1))
                assert total <= cut + 3
                if last >= cut:
                    geometric = Q(1+M, 2**cut) * (1-Q(1, 2**(last-cut)))
                    assert total == (cut+1) + geometric
                count += 1
    return count


def check_obstructions():
    counts = [0, 0]
    for T in (24, 37, 49, 64, 80):
        K, mass = 2**(2*T), Q(1, 2**(3*T))
        assert mass*K == Q(1, 2**T) and mass*K*K == 2**T > T**3
        assert mass*min(K*K, 2**(2*T)) <= T**3
        for h in (Q(1, 2**(j*T)) for j in range(5)):
            assert mass*min(2, 20*(K*h/T)**2) <= h/2**T
            counts[0] += 1
        eps = exp(-T)
        for d in (eps**2/10, eps**2, 0.1, -0.125):
            x = sin(pi*d)
            f = -x/hypot(x, eps**2)
            def value(w):
                return 1 + eps*f*(sin(pi*(w-d))+x)
            assert value(0) == 1
            for r in range(-5, 6):
                assert isclose(value(r+d), 1 + eps*f*x, abs_tol=1e-15)
                assert eps*f*x <= 0 and abs(eps*f*x) <= pi*eps*abs(d)
                counts[1] += 1
            if 0 < d <= eps**2:
                derivative = eps*f*pi*cos(pi*d)
                assert abs(derivative)/d >= 1/eps
    return tuple(counts)


if __name__ == "__main__":
    print("nodes, target", check_nodes(), check_target())
    print("Schur bounds", check_matrix())
    print("interpolation, max error", check_contour())
    print("dyadic sums", check_dyadic())
    print("tail, scalar examples", check_obstructions())
