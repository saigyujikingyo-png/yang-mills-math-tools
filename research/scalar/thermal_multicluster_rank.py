"""Independent checks of prefix differences, reflected packing, and a two-circle integral."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, exp, log, pi

import numpy as np
from scipy.integrate import quad
from scipy.special import iv


def prefix_differences(order):
    # Track translations of (the whole left part, the isolated central word).
    terms = Counter()
    for left_order in range(order + 1):
        right_order = order - left_order
        assert max(left_order, right_order) >= (order + 1)//2
        for first in range(left_order + 1):
            for second in range(right_order + 1):
                sign = (-1)**(order-first-second)
                terms[first-left_order-second, first] += (
                    sign*comb(order, left_order)*comb(left_order, first)
                    * comb(right_order, second))
    nonzero = {offset: value for offset, value in terms.items() if value}
    exact = {(0, j): (-1)**(order-j)*comb(order, j) for j in range(order+1)}
    assert nonzero == exact


def middle_band():
    # The isolated word lies between two noncommuting bands on the same ring.
    period = 220
    energies = np.array([0., .018, .13, .44])
    rng = np.random.default_rng(1009)
    bands = [rng.normal(size=(4,4)) for _ in range(3)]
    normalizer = np.exp(-period*energies).sum()

    def trace_with_shifts(left, middle):
        points = [7+left, 25+middle, 45]
        gaps = [points[1]-points[0], points[2]-points[1],
                period+points[0]-points[2]]
        matrix = np.eye(4)
        for band, length in zip(bands, gaps):
            matrix = (matrix @ band)*np.exp(-length*energies)
        return np.trace(matrix)/normalizer

    # Apply the prefix formula numerically as well as the exact symbolic identity.
    order = 4
    distinct = sum((-1)**(order-j)*comb(order, j)*trace_with_shifts(0,j)
                   for j in range(order+1))
    prefix = 0.
    for j in range(order+1):
        for p in range(j+1):
            for q in range(order-j+1):
                prefix += (comb(order,j)*comb(j,p)*comb(order-j,q)
                           * (-1)**(order-p-q)*trace_with_shifts(p-j-q,p))
    np.testing.assert_allclose(prefix, distinct, rtol=1e-7, atol=1e-13)
    assert abs(distinct) > 1e-9
    print(f"Interior fourth difference on a {period}-step ring: {distinct:.10g}")


def wick_moment(covariance):
    @lru_cache(maxsize=None)
    def pair(mask):
        if mask == 0:
            return 1.
        first = (mask & -mask).bit_length()-1
        rest = mask ^ (1 << first)
        total, candidates = 0., rest
        while candidates:
            bit = candidates & -candidates
            total += covariance[first,bit.bit_length()-1]*pair(rest ^ bit)
            candidates ^= bit
        return total
    return pair((1 << len(covariance))-1)


def reflected_periodic_gaussian():
    # All four axes are dynamical. Use one transverse difference so the probe has zero mean.
    side = 24
    dispersion = 4*np.sin(pi*np.fft.fftfreq(side))**2
    inverse = (dispersion[:,None,None,None]+dispersion[None,:,None,None]
               + dispersion[None,None,:,None]+dispersion[None,None,None,:]+.065**2)
    covariance = np.fft.ifftn(dispersion[None,None,:,None]/inverse).real
    choices = [[(1,1,2), (2,2,1), (1,2,2)]]
    for wall in (3, 7):
        choices += [[(2*wall-x,y,z) for x,y,z in box] for box in choices]

    def diagonal(centers):
        points = np.array([(time,*position) for time in (0,2) for position in centers])
        separation = (points[:,None,:]-points[None,:,:]) % side
        return wick_moment(covariance[tuple(separation.transpose(2,0,1))])

    previous = diagonal([choices[0][0]])
    for copies in (2,4):
        readings = [diagonal(placement) for placement in product(*choices[:copies])]
        assert min(readings) >= 0
        mean = np.mean(readings)
        assert mean >= previous**2*(1-1e-12)
        print(f"4D Gaussian, {copies} independently positioned probes: "
              f"{len(readings)} configurations, Gram average/Jensen bound={mean/previous**2:.7f}")
        previous = mean


def check_two_circle_integral():
    # Genuine two-dimensional Wilson torus. Neutral SU(2) electric representations
    # have odd dimension. The omitted dimensions at beta <= 4 have negligible weight.
    spatial_sites, time_steps, coupling = 3, 4, 4.
    dimensions = np.arange(1, 20, 2)

    def trace_and_face(v, area):
        if v < 1.e-12:
            return 0., 0.
        coeff = 2*iv(dimensions,v)/v
        ratio = coeff/coeff[0]
        powers = ratio**area
        derivative = .5*(iv(dimensions-1,v)+iv(dimensions+1,v))/iv(dimensions,v)-1/v
        return area*log(coeff[0])+log(powers.sum()), np.dot(powers,derivative)/powers.sum()

    area = spatial_sites*time_steps
    first, _ = trace_and_face(coupling, area)
    second, _ = trace_and_face(coupling, 2*area)
    exact = 2*first-second
    integral, _ = quad(lambda v: 2*area*(trace_and_face(v,area)[1]
                                            -trace_and_face(v,2*area)[1]),
                       0., coupling, epsabs=1.e-14)
    assert 0 < exact < .01
    np.testing.assert_allclose(integral, exact, atol=8.e-15, rtol=1.e-8)
    print(f"2D SU(2) neutral S2: character traces={exact:.10g}, "
          f"integrated face difference={integral:.10g}")
    # Normalize the vacuum out here to keep small positive curvature terms resolvable.
    modes = iv(dimensions,coupling)/iv(1,coupling)
    def physical_log_trace(steps):
        return np.log1p(np.sum(modes[1:]**(steps*spatial_sites)))
    def s2(steps):
        return 2*physical_log_trace(steps)-physical_log_trace(2*steps)
    for base in (1, 2, 4):
        steps = base
        total = 0.
        for _ in range(4):
            curvature = (2*physical_log_trace(steps)+physical_log_trace(4*steps)
                         -3*physical_log_trace(2*steps))
            assert curvature >= 0
            total += curvature
            steps *= 2
        np.testing.assert_allclose(total+s2(steps), s2(base), rtol=2.e-14)
    print("2D SU(2) positive time-doubling decomposition, three initial circles")


def many_soft_levels():
    # At the critical length the massive local gas contributes o(1) to S2.
    # A commuting spectator supplies an arbitrary volume power without changing its fields.
    from .thermal_translate_rank import bulk_log_z

    for size in (16, 64, 256):
        length_ratio = 1+size
        time = 3*log(length_ratio)
        degeneracy = length_ratio**8-1
        def spectator_log_trace(t):
            return log(1+degeneracy*exp(-t/size))
        gaussian_s2 = 2*bulk_log_z(size,time)-bulk_log_z(size,2*time)
        total = gaussian_s2+2*spectator_log_trace(time)-spectator_log_trace(2*time)
        assert abs(total/log(length_ratio)-8) < .01
        print(f"Critical massive gas plus soft levels, P={size}: "
              f"S2/log(1+P)={total/log(length_ratio):.8f}")


if __name__ == "__main__":
    for count in (1, 2, 4, 8):
        prefix_differences(6*count+2)
    print("Exact integer prefix differences for orders 8, 14, 26, 50")
    middle_band()
    reflected_periodic_gaussian()
    check_two_circle_integral()
    many_soft_levels()
