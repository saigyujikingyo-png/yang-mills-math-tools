"""Offline checks for the fixed-y projection bound and diagonal dispersion."""

from cmath import cos as ccos, exp as cexp, log as clog, tan
from fractions import Fraction as Q
from math import asinh, atan, cos, cosh, exp, pi, sin, sinh, sqrt
from random import Random


def tracer():
    """Finite circle resolvent and Hilbert-valued zero-mean Sobolev test."""
    rng = Random(1803)
    peak = 0.0
    peak_kernel = 0.0
    for L in (4, 6, 8, 10, 16, 30, 64, 96, 128, 256):
        for j in range(-12, 13):
            r = 2.0 ** j
            avg = sum(1 / (r * r + 4 * sin(pi * i / L) ** 2)
                      for i in range(1, L)) / L
            ratio = avg * r * sqrt(4 + r * r)
            assert ratio < 1 + 1e-13
            peak_kernel = max(peak_kernel, ratio)
        for _ in range(20):
            v = [[complex(rng.gauss(0, 1), rng.gauss(0, 1))
                  for _ in range(3)] for _ in range(L)]
            v = [[x - y for x, y in zip(v[i], v[i-2])] for i in range(L)]
            a = sum(abs(x) ** 2 for row in v for x in row)
            b = sum(abs(x - y) ** 2 for i in range(L)
                    for x, y in zip(v[i], v[i-1]))
            ratio = max(sum(abs(x) ** 2 for x in row) for row in v) / sqrt(a*b)
            assert ratio < 1 + 1e-13
            peak = max(peak, ratio)
    return peak_kernel, peak


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def trace_product(*args):
    A = args[0]
    for B in args[1:]:
        A = mul(A, B)
    return sum(A[i][i] for i in range(len(A)))


def twisted():
    """Two-state twisted trace, nonsymmetric bounded blocks, rational checks."""
    count = 0
    peak = Q(0)
    S = [[0, 1], [1, 0]]
    H = [[1, 1], [1, -1]]
    def hat(A):
        return [[Q(x, 2) for x in row] for row in mul(mul(H, A), H)]
    for r in (Q(1, 5), Q(1, 2), Q(9, 10), Q(41, 42), Q(1023, 1024)):
        def T(n):
            u, v = (1+r**n)/2, (1-r**n)/2
            return [[u, v], [v, u]]
        for M in (7, 11, 21, 41):
            Z, Z0 = 1-r**M, 1+r**M
            assert trace_product(S, T(M)) == Z
            for h in (1, 2, 3):
                K = M-2*h
                R = T(h)
                A = [[R[0][0], -R[0][1]], [R[1][0]/3, -R[1][1]/2]]
                B = [[-R[0][0]/2, R[0][1]], [R[1][0]/5, R[1][1]]]
                a, b = hat(A), hat(B)
                for k in range(K):
                    exact = trace_product(S, T(K-k), A, T(k), B) / Z
                    direct = 0
                    approx = 0
                    tv = 0
                    for i, li in enumerate((Q(1), r)):
                        for j, lj in enumerate((Q(1), r)):
                            coef = (-1)**i * a[i][j] * b[j][i] / Z
                            direct += coef * li**(K-k) * lj**k
                            approx += coef * li**K * (min(li, lj)/max(li, lj))**k
                            tv += abs(coef) * li**K
                    assert direct == exact and tv <= Z0/Z
                    bound = Q(2*k, K-k+1) * Z0/Z
                    assert abs(exact-approx) <= bound
                    if bound:
                        peak = max(peak, abs(exact-approx) / bound)
                    count += 1
    return count, float(peak)


def dispersion():
    """Check the conformal map, aliases, free example and step comparison."""
    err = 0.0
    peak = 0.0
    n = 0
    for i in range(1, 98):
        p = pi*i/97
        ep = 2*asinh(sin(p/2))
        for frac in (0.1, 0.5, 0.99, 1.0, 1.2):
            E = ep*frac
            for q in (p+1j*E, 2*pi-p+1j*E):
                z = clog(1/tan(q/4))
                angle = atan(sinh(E/2) / sin(p/2))
                err = max(err, abs(abs(z.imag) - angle))
                u = 2-2*ccos(q)
                err = max(err, abs(u-16/(cexp(z)+cexp(-z))**2))
                if frac != 1:
                    assert (abs(z.imag) < pi/4) == (frac < 1)
        for j in range(1, 37):
            t = pi*j/37
            u = lambda x: 4*sin(x/2)**2
            for m2 in (0.125, 1.0, 3.0):
                a = 4+m2
                folded = (1/(m2+u(t)+u(p))+1/(m2+u(t+pi)+u(p+pi)))/2
                other = a/(a*a-(4-u(t+p))*(4-u(t-p)))
                err = max(err, abs(folded-other))
                n += 1
        for k in (1, 2, 4, 16, 1024):
            for d in (1, 3, 17, 101):
                lhs = 1-exp(-d*ep)
                rhs = (1-exp(-2*d*asinh(1/k))) * (1-cos(k*p))/2
                assert lhs + 1e-14 >= rhs
                peak = max(peak, rhs/lhs)
    assert err < 5e-13
    # At q2=pi, anisotropic axis average gives an increasing function of u1.
    alpha, m2 = Q(1, 4), Q(1, 4)
    A = m2+2*(1+alpha)
    d0, dpi = 1/A, A/(A*A-4*(1-alpha)**2)
    assert dpi > d0 and m2 + 2*alpha < 2
    return n, err, peak, str(d0), str(dpi)


if __name__ == '__main__':
    print("finite trace and vector ratios", tracer())
    print("twisted trace count and error/bound", twisted())
    print("fold count, error, shift ratio, reverse endpoints", dispersion())
