"""One-sided curvature and open-arc overlap in the Wilson seam calculation."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

import numpy as np
from scipy.stats import t as student

if __package__:
    from . import mixed_paired_cold_final_star as square
    from .mixed_paired_fractional_scale import Interval
    from .mixed_paired_kernel_midpoint import bessel
    from .mixed_paired_winding_seam import lower
    from .mixed_paired_winding_seam_probe_bound import certify
else:
    import mixed_paired_cold_final_star as square
    from mixed_paired_fractional_scale import Interval
    from mixed_paired_kernel_midpoint import bessel
    from mixed_paired_winding_seam import lower
    from mixed_paired_winding_seam_probe_bound import certify


def curvature_floor(L, beta, variance_ceiling):
    """The preceding certificate rounds the variance upwards to a thousandth."""
    actual = certify(L, beta)["one_seam_variance_upper"]
    assert Fraction(str(actual)) <= variance_ceiling
    p0 = lower(beta, 2*L, L**2//2)
    scale = 10**19
    root = Fraction(isqrt(p0.numerator*scale**2//p0.denominator), scale)
    assert root**2 <= p0 < (root+Fraction(1, scale))**2
    return -2*(variance_ceiling-Fraction(L**3, 2))*(1/root-1)


def square_loss(moments):
    """Estimate 1-q. Products of boundary means always use distinct chains."""
    sym = (moments+moments.transpose(0, 2, 1))/2
    diagonal = np.diagonal(sym, axis1=1, axis2=2).mean(axis=0)
    mean_squares = np.array([square.u_product(row, row) for row in sym[:, :, 0].T])
    weights = square.R**4
    return (weights@(diagonal-mean_squares))/(weights@diagonal)


def square_report(samples):
    chains, records = samples.shape[:2]
    means = samples.mean(axis=1)
    loss = square_loss(means)
    deletes = [square_loss(np.delete(means, i, axis=0)) for i in range(chains)]
    chain_error = np.sqrt(chains-1)*np.std(deletes)
    blocks = records//48
    assert blocks >= 2 and blocks*48 == records
    grouped = samples.reshape(chains, blocks, 48, *samples.shape[2:]).mean(axis=2)
    block_variance = 0.0
    for i in range(chains):
        values = []
        altered = means.copy()
        for piece in grouped[i]:
            altered[i] = (blocks*means[i]-piece)/(blocks-1)
            values.append(square_loss(altered))
        block_variance += (blocks-1)*np.var(values)
    error = max(chain_error, np.sqrt(block_variance))
    return loss, error, loss+student.ppf(.975, chains-1)*error


def squares_with_two_restored_edges(L):
    def sign(vertex):
        x, y, z = vertex
        return (z+(x+y)//2) % 2
    def step(vertex, axis):
        out = list(vertex)
        out[axis] = (out[axis]+1) % L
        return tuple(out)
    counts = {0:0, 2:0, 4:0}
    for start in product(range(L), repeat=3):
        for i, j in combinations(range(3), 2):
            along_i = step(start, i)
            boundary = [start, along_i, step(along_i, j), step(start, j), start]
            weak = sum(sign(u) != sign(v) for u,v in zip(boundary, boundary[1:]))
            counts[weak] += 1
    assert counts == {0:0, 2:2*L**3, 4:L**3}
    return counts[2]


def two_dimensional(m, beta):
    """Interval evaluation on the periodic spatial circle with M=1."""
    last = beta//2+8
    first = bessel(1, beta)
    ratios = [Interval(1)]+[bessel(d, beta)/first for d in range(2, last+1)]
    def partition(power):
        tail_ratio = (Interval(beta)/(2*(last+1))).power(power)
        tail = ratios[-1].power(power)*tail_ratio/(1-tail_ratio)
        return sum(r.power(power) for r in ratios)+Interval(0, tail.high)
    z = partition(2*m*m)
    q = Interval(1)/z
    p = partition(4*m*m)/(z*z)
    assert (q*q).high < p.low
    h = 5*m//6
    power = 2*m*h
    first_omitted_ratio = (Interval(last+1)/last).power(2)*(Interval(beta)/(2*(last+1))).power(power)
    weighted_tail = last**2*ratios[-1].power(power)*first_omitted_ratio/(1-first_omitted_ratio)
    eta = sum(d*d*ratios[d-1].power(power) for d in range(2,last+1))+Interval(0,weighted_tail.high)
    assert eta.high < 1
    j_bound = (1+q)/4-q*eta.power(2)/(2*(1-eta))
    assert j_bound.low > Interval('0.49311').high
    return q, p, j_bound


if __name__ == "__main__":
    for L, beta, bound, expected in [(12, '2.299188', '19260.833', '-0.228'),
                                     (24, '2.510363', '161344.481', '-0.0000029')]:
        floor = curvature_floor(L, Fraction(beta), Fraction(bound))
        assert floor > Fraction(expected)
        print('four-dimensional L, curvature floor', L, f'{float(floor):.12g}')
    samples = np.stack([square.read(i) for i in range(24)])
    for label, group in [('all', samples), ('first 12 chains', samples[:12]),
                         ('last 12 chains', samples[12:]), ('cold', samples[::2]),
                         ('hot', samples[1::2])]:
        print('one-square', label, '1-q, SE, upper interval end', *square_report(group))
    print('one-square truncation upper', float(square.truncation()))
    covariance = square.summarize(samples)['fund_chi_cov']
    for L in (12, 24):
        print('basic squares with two weak links', L, squares_with_two_restored_edges(L))
    multiplier = 2*12**3*square.R[1]**2/8
    print('coarse basic squares, K0/alpha contribution and SE',
          multiplier*covariance['estimate'], multiplier*covariance['se'])
    for m, beta in [(6, 22), (12, 88)]:
        q, p, j_bound = two_dimensional(m, beta)
        print('two-dimensional m,beta', m, beta, 'q', q.low, q.high,
              'q^2', (q*q).low, (q*q).high, 'p', p.low, p.high)
        print('thick block h, certified lower on flip probability', 5*m//6, j_bound.low)
