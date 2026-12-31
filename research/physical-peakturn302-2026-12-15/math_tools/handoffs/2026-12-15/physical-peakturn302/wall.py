"""Two-state positive transfer, finite Fourier and exact polynomial checks."""
from fractions import Fraction as Q
from math import cos, exp, fsum, log, pi, sqrt
from cmath import exp as cexp


def wall_pairs(a, y, L):
    # Both eigenvectors have entries of absolute value 1/sqrt(2).
    # Flattening equal and unequal pairs combines their two equal copies.
    z = sum(exp((L+a)*t) for t in y)
    return [sqrt(exp((L+a)*t)/z) for t in y]


def to_wall(x):
    return [(x[0]+x[1])/sqrt(2), (x[0]-x[1])/sqrt(2)]


def norm(x):
    return abs(x)**2


def density_tv(p, q):
    return fsum(abs(x-y) for x, y in zip(p, q))/2


def positive_test():
    n = 31
    W = range(n)
    coeff = [1+cos(2*pi*j/n) for j in W]
    denom = sqrt(sum(x*x for x in coeff))
    weights = [x/denom for x in coeff]
    dft = [[cexp(-2j*pi*j*k/n)/sqrt(n) for j in W] for k in W]
    def fft(x):
        return [sum(c*u for c, u in zip(row, x)) for row in dft]
    kernel = [norm(z) for z in fft(weights)]
    def one(a, j, y, L):
        # Frequency nodes 2*pi*j/n with integer spectral positions.
        pp = wall_pairs(a, y, L)
        return to_wall([r*cexp(2j*pi*j*t/n) for r, t in zip(pp, y)])
    def extended(a, y, L):
        raw = [[weights[j]*one(a, j, y, L)[k] for j in W] for k in (0, 1)]
        return [fft(row) for row in raw], raw
    residuals = []
    cases = 0
    gap = 0
    for y in [(1, 0), (0, -2), (2, -1), (5, 1)]:
        for L in (1, 2, 4, 8):
            for s, t in [(-0.21, 0.23), (0, 0.17), (0.03, 0.24)]:
                p, q = wall_pairs(s, y, L), wall_pairs(t, y, L)
                pa, pb = to_wall(p), to_wall(q)
                assert min(pa+pb) > 0
                tvp = density_tv([norm(z) for z in p], [norm(z) for z in q])
                tvw = density_tv([norm(z) for z in pa], [norm(z) for z in pb])
                gap = max(gap, abs(tvp-tvw))
                fa, ua = extended(s, y, L)
                fb, ub = extended(t, y, L)
                tv = density_tv([norm(x) for row in fa for x in row],
                                [norm(x) for row in fb for x in row])
                for a, b, x, z, f, g in [(fa, fa, p, p, ua, ua),
                                          (fa, fb, p, q, ua, ub),
                                          (fb, fb, q, q, ub, ub)]:
                    for k in (0, 1):
                        left = sum(u*v.conjugate() for u, v in zip(a[k], b[k]))
                        right = sum(u*v.conjugate() for u, v in zip(f[k], g[k]))
                        residuals.append(abs(left-right))
                    for j in W:
                        first = sum(a[k][j]*b[k][j].conjugate() for k in (0, 1))
                        second = sum(r*t*kernel[(j-m) % n] for r, t, m in zip(x, z, y))
                        residuals.append(abs(first-second))
                # Cauchy estimates on both sets of fibers.
                for A, B in [(fa, fb), (list(zip(*fa)), list(zip(*fb)))]:
                    hi, lo = 0., 0.
                    for row, other in zip(A, B):
                        plus = sum(norm(x+z) for x, z in zip(row, other))
                        minus = sum(norm(x-z) for x, z in zip(row, other))
                        hi += sqrt(plus*minus)/2
                        lo += abs(sum(norm(x)-norm(z) for x, z in zip(row, other)))/2
                    assert lo-1e-12 <= tv <= hi+1e-12
                cases += 1
    assert max(residuals) < 3e-14 and gap > 0.01
    print("walls and spectra: finite Fourier cases", cases, "inner products",
          len(residuals), "max error", max(residuals), "finite TV gap", gap)


def polynomial_test():
    # Use 0<delta<1/7 by choosing rho>exp(-1/14). Verify C14 without
    # converting huge binomial coefficients to floating point.
    count = 0
    for rho in (Q(15, 16), Q(31, 32), Q(63, 64)):
        threshold = (rho+1)/2
        for r in (4, 6, 8, 10):
            target = Q(1, 2**r)
            k = 2
            while True:
                d0 = r*(2/threshold)**k
                d = (d0.numerator+d0.denominator-1)//d0.denominator
                small = d*(rho/2)**k
                if small < 1 and small/(1-small) <= target:
                    break
                k *= 2
            # (1-u)^d <= exp(-du) <= exp(-r) < 2^-r
            assert d*(threshold/2)**k >= r
            assert small/(1-small) <= target
            count += 1
    print("C14 exact: polynomial tail certificates", count)


if __name__ == "__main__":
    positive_test()
    polynomial_test()
