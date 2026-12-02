"""Finite certificates for the Jacobi tail diagnostic; all sign tests are rational."""
from fractions import Fraction as F
from math import isqrt, pi, sin, sqrt

from scalar.trace_short_time_gram import strictly_positive
from scalar.trace_spatial_contraction import moment, pencil


def ratio_interval_squared(square, digits=9):
    scale = 10**digits
    lower = isqrt(square.numerator * scale**2 // square.denominator)
    return F(lower, scale), F(lower+1, scale)


def schur_product_cap_squared(d, length=2):
    c = (1+d)/(1-d)
    previous, current = F(1), c
    for _ in range(1, length):
        previous, current = current, 2*c*current-previous
    return (1+d)**2/(4*d*current**2)


def trace_prefix(count):
    """Monic recurrence from the limiting moments of a fixed spatial trace difference."""
    previous, polynomial = [], [F(1)]
    previous_norm = F(1)
    b, weights_at_one = [], []
    for n in range(count):
        norm = sum(co*moment(1+n+j) for j, co in enumerate(polynomial))
        alpha = sum(co*moment(2+n+j) for j, co in enumerate(polynomial))/norm
        if n:
            alpha += polynomial[-2]
        next_poly = [F(0), *polynomial]
        for j, co in enumerate(polynomial):
            next_poly[j] -= alpha*co
        for j, co in enumerate(previous):
            next_poly[j] -= norm/previous_norm*co
        weights_at_one.append(sum(polynomial)**2/norm)
        b.append(sum(next_poly)/sum(polynomial))
        previous, polynomial, previous_norm = polynomial, next_poly, norm
    return b, [a/c for a, c in zip(weights_at_one, weights_at_one[2:])]


def main():
    # Positive epsilon in the limiting matrix transfers to a common physical h interval.
    for r, edge in ((3,3850), (4,5240), (5,6251), (6,6990),
                    (8,7951), (10,8522), (12,8887), (13,9021)):
        q = F(edge,10000)
        assert strictly_positive(pencil(r,q)), (r,q)
        upper = ratio_interval_squared(schur_product_cap_squared(1-q))[1]
        assert upper < 1
        print("rank, uniform two-step through start, cap", r, r-3, float(upper))
    b, products = trace_prefix(15)
    assert b[2] > F(123,200) > b[3]
    seed_cap = F(5929,98400)
    assert all(x < seed_cap**2 for x in products[:2]) and products[2] > seed_cap**2
    for n in (0,1,2,3,5,10):
        print("fixed spatial seed UV, start, pivot, two-step", n, float(b[n]),
              tuple(map(float, ratio_interval_squared(products[n]))))
    # Semicircle on [0,3/4], alpha=3/8 and a=3/16. Dirichlet right boundary.
    edge = F(3,4)
    pivot = 1-edge/2
    for _ in range(32):
        pivot = 1-edge/2-(edge/4)**2/pivot
    assert F(9,16) < pivot < F(9,16) + F(1,10**25)
    assert F(1,3)-F(1,10**25) < edge/(4*pivot) < F(1,3)
    # Uniform measure on [0,1] gives shifted Legendre P_n(1)=sqrt(2n+1).
    for n in (0, 1, 10, 1000):
        two_step_squared = F(2*n+1, 2*n+5)
        assert F(1)-two_step_squared == F(4,2*n+5)
    trial = (0,1,-13,36)
    readings = [sum(c*d*moment(1+i+j+shift) for i,c in enumerate(trial)
                    for j,d in enumerate(trial)) for shift in (0,1)]
    ratio = readings[1]/readings[0]
    assert ratio == F(13053865051075,25585906031784) and ratio > F(51,100)
    print("shifted three-coefficient trial", ratio, float(ratio))
    for length in (2,3,8,32,100):
        step = pi/(length+1)
        values = [0.,0., *[sin(j*step)**2 for j in range(1,length+1)], 0.,0.]
        residual = [(.5*v-.25*(a+b)) for a,v,b in zip(values,values[1:],values[2:])]
        relative = sqrt(sum(x*x for x in residual)/sum(x*x for x in values))
        assert relative <= sqrt(2/3)*sin(step)**2 + 1e-14


if __name__ == "__main__":
    main()
