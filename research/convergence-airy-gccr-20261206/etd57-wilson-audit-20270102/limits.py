"""LS finite checks. No Monte Carlo or continuum data."""
from fractions import Fraction as Q
from itertools import product
from math import exp, expm1, log, log1p, prod


def spectral_checks():
    count = 0
    for (t, s, j, u), gap, mult in product(
        ((3, 4, 5, 6), (2, 5, 20, 40), (1, 7, 8, 80)),
        (0., 1e-8, .1, 1., 5.), (1, 2, 10**6, 10**70),
    ):
        def heat(x):
            return log1p(mult * exp(-gap*x) + 4*exp(-(gap+1)*x))
        def pressure(x):
            return 71.25 + heat(x) / x
        rho = s*(u-j)/(u*(j-s))
        assert pressure(j)-pressure(u) <= rho*(pressure(s)-pressure(j))+1e-11
        theta = (j-s)/(j-t)
        assert heat(s) <= expm1(heat(j))**(1-theta)*exp(theta*heat(t))+1e-11
        w = heat(t)-t/j*heat(j)
        assert 1-exp(-heat(s)) <= exp(w-(s-t)*gap)+1e-12
        count += 1
    return count


def box_checks():
    count = 0
    for d, t, parity in product((2, 3, 11), range(4, 22), (0, 1)):
        # CO1 has exact integer multiplicities on every rectangular section.
        def pressure(*edges):
            return log(sum(d**x for x in edges)) / prod(edges)
        h = 2*t
        j = h+parity
        w = t*j**3*(pressure(t,j,j,j)-pressure(j,j,j,j))
        half_a = t*h**3*(pressure(t,h,h,h)-pressure(h,h,h,h))
        assert w <= (j/h)**3*(1+1/t)**4*half_a + 1e-10
        for s, u in ((t, 2*j), (j-1, j+1), (j-1, 3*j)):
            rho = s*(u-j)/(u*(j-s))
            base = pressure(j,j,j,j)
            delta = pressure(s,j,j,j)-base
            prev = 0
            for k in range(1, 5):
                new = base-pressure(*((u,)*k+(j,)*(4-k)))
                assert new <= (1+rho)*prev + rho*delta + 1e-12
                prev = new
            assert prev <= ((1+rho)**4-1)*delta + 1e-12
            count += 1
    return count


def window_checks():
    count = 0
    for p, depth, r in product((Q(101, 100), Q(6, 5), Q(3, 2)), (1, 3, 9), (Q(13,7), Q(5))):
        b = p**depth
        ys = [p**i*r for i in range(depth+1)]
        def coeff(xs):
            return (1-1/p)*sum(xs[-1]**4*ys[i]/(xs[i-1]*xs[i]**3)
                              for i in range(1,depth+1))
        target = r*(b**4-b)*(p-1)/(p**3-1)
        assert coeff(ys) == target
        n = 10**6
        assert abs(coeff([int(n*y) for y in ys]) / target-1) < Q(5,n)
        count += 1
    assert 30*exp(-10)<.023
    return count


if __name__ == '__main__':
    print(f'LS: {spectral_checks()} spectra, {box_checks()} boxes, {window_checks()} windows')
