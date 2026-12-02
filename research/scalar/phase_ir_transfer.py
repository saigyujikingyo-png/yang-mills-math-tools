"""精确角色公式、有限动量星和双簇 Hilbert–Schmidt 下界的确定性复算。"""

from itertools import permutations, product
from math import exp, log, log10, sqrt

import numpy as np
from scipy.special import ive


def two_dimensional_wilson(beta=20., side=6, cutoff=28):
    """2D SU(2) 周期 Wilson 的四个互异真实小方格。省略共同 Haar 因子。"""
    nfaces = side**2
    d = np.arange(1, cutoff+1)
    bessel = ive(d, beta)
    ratios = bessel / bessel[0]
    probs = ratios**nfaces
    probs /= probs.sum()
    cos1 = (ive(d-1, beta) + ive(d+1, beta))/(2*bessel) - 1/beta
    cos2 = ((ive(abs(d-2), beta) + 2*bessel + ive(d+2, beta))/(4*bessel)
            - (ive(d-1, beta) + ive(d+1, beta))/(beta*bessel) + 2/beta**2)
    moment = np.array((cos1, cos2))
    moment -= (moment @ probs)[:, None]
    coefficients = np.array((.7, .3))
    gram = (moment*probs) @ moment.T
    paired = coefficients @ moment**2
    ordinary = probs @ paired**2
    jensen = coefficients @ (abs(gram)**2) @ coefficients
    vacuum = probs @ paired
    assert ordinary > jensen > 0
    # For |Y|<=2, a marked face character coefficient / k_1 is at most 2.
    tail_power = nfaces-4
    ratio_first = ive(cutoff+1, beta) / ive(1, beta)
    subsequent_ratio = beta/(2*(cutoff+2))
    tail_log10 = (log10(16) + tail_power*log10(ratio_first)
                  - log10(1-subsequent_ratio**tail_power))
    return ordinary, jensen, vacuum, tail_log10


def cubic_group():
    ops = []
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        for signs in product((-1, 1), repeat=3):
            det = (-1)**inversions * int(np.prod(signs))
            ops.append((perm, signs, det))
    return ops


def acted(g, k):
    perm, signs, _ = g
    return tuple(signs[i] * k[perm[i]] for i in range(3))


def genuine_chamber(k):
    return 0 < k[0] < k[1] < k[2]


def finite_star():
    group = cubic_group()
    seeds = [(0, 0, 0), (0, 1, 2), (1, 2, 3), (1, 3, 4)]
    momenta = sorted({acted(g, k) for g in group for k in seeds})
    positions = {k: j for j, k in enumerate(momenta)}
    shuffle = [[positions[acted(g, k)] for k in momenta] for g in group]
    chamber = np.array([genuine_chamber(k) for k in momenta])
    regular = np.array([all(k) and len(set(map(abs, k))) == 3 for k in momenta])
    rng = np.random.default_rng(1129)
    f = rng.normal(size=len(momenta)) + 1j*rng.normal(size=len(momenta))
    energies = np.sqrt(.75**2 + .1**2*np.sum(np.array(momenta)**2, axis=1))
    heat = np.exp(-1.4*energies)
    def rotate(index, values):
        result = np.empty_like(values)
        result[shuffle[index]] = group[index][2] * values  # pseudoscalar before projection
        return result

    invariant_total = 0.
    for j in range(len(group)):
        arm = chamber*rotate(j, f)
        scalar = sum(rotate(k, arm) for k in range(len(group))) / sqrt(len(group))
        np.testing.assert_allclose(rotate(0, scalar), scalar, atol=2e-15)
        np.testing.assert_allclose(abs(scalar)**2 @ heat, abs(arm)**2 @ heat)
        invariant_total += abs(scalar)**2 @ heat
    direct = (regular*abs(f)**2) @ heat
    np.testing.assert_allclose(invariant_total, direct, rtol=2e-14)
    return len(group), int(regular.sum()), direct, invariant_total


def conjugate_clusters():
    momenta = np.array([[.11, 0., 0.], [.14, .02, 0.], [-.12, 0., .01],
                        [-.11, 0., .02], [.6, 0., 0.]])
    energies = np.sqrt(.2**2 + (momenta**2).sum(axis=1))
    u, radius, time = .3, .08, .8
    weights = np.array([.5, .2, .1])
    rng = np.random.default_rng(20261129)
    v = rng.normal(size=(3, 5)) + 1j*rng.normal(size=(3, 5))
    z = (weights[:, None]*v).T @ v.conj()
    energy_sum = energies[:, None] + energies[None, :]
    total_p = np.linalg.norm(momenta[:, None] - momenta[None, :], axis=2)
    actual = np.sum(abs(z)**2 * np.exp(-time*energy_sum) * (total_p <= radius))
    # In this example two boxes cover all four modes with E<=u.
    boxes = [[0, 1], [2, 3]]
    for box in boxes:
        assert np.max(total_p[np.ix_(box, box)]) < radius
    assert np.array_equal(np.flatnonzero(energies <= u), np.concatenate(boxes))
    box_lower = 0.
    for box in boxes:
        qv = v[:, box]
        gram = qv.conj() @ qv.T
        box_lower += weights @ abs(gram)**2 @ weights
        np.testing.assert_allclose(np.sum(abs(z[np.ix_(box, box)])**2),
                                   weights @ abs(gram)**2 @ weights)
    proxy = np.max(weights**2 * (np.sum(abs(v[:, energies <= u])**2, axis=1))**2)
    coarse = exp(-2*time*u)*proxy/len(boxes)
    assert 0 < coarse <= exp(-2*time*u)*box_lower <= actual
    return actual, coarse


if __name__ == "__main__":
    direct, lower, vev, tail = two_dimensional_wilson()
    np.testing.assert_allclose(two_dimensional_wilson(cutoff=42)[:3],
                               [direct, lower, vev], rtol=2e-11)
    print(f"2D SU(2) four-point={direct:.12g}, Jensen lower={lower:.12g}, "
          f"one-point={vev:.12g}, log10 marked numerator tail<={tail:.3f}")
    size, reg, direct, scalar = finite_star()
    print(f"cubic group={size}, generic momenta={reg}, "
          f"unrestricted regular Gram={direct:.12g}, scalar sum={scalar:.12g}")
    value, bound = conjugate_clusters()
    print(f"near-rest two-cluster heat weight={value:.12g}, lower={bound:.12g}")
