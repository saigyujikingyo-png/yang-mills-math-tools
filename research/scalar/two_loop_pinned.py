"""Rational full-spin certificate for two SU(2) plaquettes sharing one spatial edge."""

from fractions import Fraction
from itertools import product

import numpy as np

from scalar.cube_discrete_limit import inverse, neighbor, word
from scalar.one_loop_pinned import UNIT, bessel_interval


def ratio_bounds(beta, maximum):
    norm_low, norm_high = bessel_interval(beta, 1)
    lower, upper = [Fraction(1)], [Fraction(1)]
    for j in range(1, maximum + 1):
        a, b = bessel_interval(beta, j+1)
        lower.append(Fraction((UNIT*a/norm_high).__floor__(), UNIT))
        upper.append(Fraction((UNIT*b/norm_low).__ceil__(), UNIT))
    return lower, upper


def certify(beta, cutoff=14):
    low, high = ratio_bounds(beta, 2*cutoff)
    spectral_sum = Fraction()
    for n, m in product(range(cutoff+1), repeat=2):
        if n == m == 0:
            continue
        for k in range(abs(n-m), n+m+1, 2):
            spectral_sum += (n+1)*(m+1)*(k+1)*high[n]**3*high[m]**3*high[k]
    t = high[1]**3
    total = (1+t)/(1-t)**3
    first_omitted = (cutoff+2)**2 * t**(cutoff+1)
    consecutive = t * Fraction(cutoff+3, cutoff+2)**2
    assert consecutive < 1
    tail = 2*total*first_omitted/(1-consecutive)
    spectral_sum += tail
    f = 4*low[1]**4
    g = 4*low[1]**6
    j = 12*low[1]**6*low[2]
    assert f >= 8*high[1]**6 + 16*high[1]**6*high[2]
    minimum, maximum = 1-spectral_sum+2*(g+j), 1+spectral_sum
    assert minimum > 0
    projective = (maximum-minimum)/(maximum+minimum)
    print(f"beta={float(beta):.6f}  S <= {float(spectral_sum):.9f}  tail <= {float(tail):.2e}"
          f"  D >= {float(minimum):.9f}  c_1 <= {float(projective):.9f}")
    return spectral_sum, projective, g+j


def check_geometric_cancellation():
    rng = np.random.default_rng(321881)
    data = rng.normal(size=(2, 10000, 3, 4))
    data /= np.linalg.norm(data, axis=-1, keepdims=True)
    left, right, common = (data[:, :, index, :] for index in range(3))
    u, v, w = (np.sum(p*q, axis=-1).prod(axis=0) for p, q in ((left, common), (right, common), (left, right)))
    for f, g in ((.21, .05), (.2, .1), (1., .001)):
        assert np.min(f*(u+v)+g*w) >= g-2*f
        assert -2*f+g == f*(-1-1)+g*1
    a = np.sum(left*common, axis=-1)
    b = np.sum(right*common, axis=-1)
    d = np.sum(left*right, axis=-1)
    normalized_triplet = (4*a*b-d)/3
    assert np.all(normalized_triplet.prod(axis=0) >= 1-4*(2+u+v)/3-1e-14)


def check_conditioned_temporal_pair():
    identity = np.array([1., 0., 0., 0.])
    root = np.array([-.5, np.sqrt(3)/2, 0., 0.])
    opposite = ((1, 1, identity), (1, -1, -identity), (2, 1, root), (2, -1, inverse(root)))
    fixed = {}
    faces = set()
    for time in (1, 2):
        base = (0, 0, 0, time)
        for axis, sign, value in opposite:
            shifted = list(base)
            shifted[axis] += sign
            fixed[tuple(shifted), 0] = value
            faces.add((base if sign > 0 else tuple(shifted), axis))
    for time in (0, 1, 2):
        faces.add(((0, 0, 0, time), 3))

    def trace(base, axis):
        return word((fixed.get((base, 0), identity),
                     fixed.get((neighbor(base, 0), axis), identity),
                     inverse(fixed.get((neighbor(base, axis), 0), identity)),
                     inverse(fixed.get((base, axis), identity))))[0]

    assert len(faces) == 11
    rng = np.random.default_rng(581034)
    for _ in range(32):
        u, v = rng.normal(size=(2, 4))
        u, v = u/np.linalg.norm(u), v/np.linalg.norm(v)
        fixed[(0, 0, 0, 1), 0], fixed[(0, 0, 0, 2), 0] = u, v
        assert abs(sum(trace(base, axis) for base, axis in faces) - u@v) < 3e-15
        assert abs(trace((0, 0, 0, 1), 1) - u[0]) < 3e-15
        assert abs(trace((0, 0, 0, 2), 1) - v[0]) < 3e-15
    low, high = ratio_bounds(Fraction("2.299188"), 1)
    assert Fraction("0.47916120") < low[1] < high[1] < Fraction("0.47916121")
    print("eleven genuine Wilson faces verified; conditioned plaquette correlation 0.47916120...")


if __name__ == "__main__":
    check_geometric_cancellation()
    check_conditioned_temporal_pair()
    assert certify(Fraction("2.299188"))[1] < Fraction(413, 1000)
    previous_even_weight = Fraction()
    for endpoint in ("2.34", "2.4", "2.43", "2.46", "2.47"):
        spectral_sum, _, even_weight = certify(Fraction(endpoint))
        interval_upper = (spectral_sum-even_weight)/(1+previous_even_weight)
        print(f"  interval ending at {endpoint}  c_1 upper {float(interval_upper):.9f}")
        assert interval_upper < Fraction(498, 1000)
        previous_even_weight = even_weight
