"""Check the two short-circle experiments and the long-band entropy bounds."""

from math import log, log1p, pi

import numpy as np
from scipy.special import ive, xlogy

from .block_uv_disclosure import information, wall_prefix_costs


def magnetic_ring(nodes, beta_t, beta_s):
    theta = pi*np.arange(1, nodes+1)/(nodes+1)
    indices = np.arange(1, nodes+1)
    table = np.sqrt(2/(nodes+1))*np.sin(theta[:, None]*indices)
    half = np.exp(.5*beta_s*np.cos(theta))
    modes = (ive(indices, beta_t)/ive(1, beta_t))**4
    transfer = (half[:, None]*table*modes) @ (table.T*half)
    assert np.min(transfer) > 0
    return transfer


def binary_entropy(probability):
    return float(-xlogy(probability, probability)-xlogy(1-probability, 1-probability))


def check_bands(transfer, projector, n, width, rollback, bits=None):
    eig, vectors = np.linalg.eigh(transfer)
    normalized = transfer/eig[-1]
    omega = vectors[:, -1]
    omega = omega*np.sign(omega.sum())
    assert np.min(omega) > 0
    projected = projector @ normalized
    np.testing.assert_allclose(projected, normalized @ projector, atol=2e-14)
    r = np.clip(np.linalg.eigvalsh(projected), 0., 1.)
    g, m = n//2-width, n-2*width
    assert 0 < rollback < m
    gap = projector @ np.linalg.matrix_power(normalized, g)
    band = np.linalg.matrix_power(normalized, width)
    size = len(eig)
    joint = np.einsum("ab,bc,cd,da->abcd", band, gap, band, gap)
    joint /= joint.sum()
    vacuum_band = omega[:, None]*band*omega[None, :]
    base = np.einsum("ab,cd->abcd", vacuum_band, vacuum_band)
    q = gap/np.outer(omega, omega)
    lm, ln = np.sum(r**m), np.sum(r**n)
    experiment_1 = base*q[None, :, :, None]**2/lm
    experiment_2 = base*q[:, None, None, :]**2/lm
    affinity = np.sqrt(experiment_1*experiment_2)
    probability = ln/lm
    np.testing.assert_allclose(affinity.sum(), probability, atol=1e-13)
    np.testing.assert_allclose(affinity/probability, joint, atol=1e-13)
    np.testing.assert_allclose([experiment_1.sum(), experiment_2.sum()], 1., atol=1e-13)

    def mutual(law):
        return information(law.reshape(1, size**2, size**2))[1]

    true_info = mutual(joint)
    heat_law = r**m/lm
    entropy = -np.sum(xlogy(heat_law, heat_law))
    assert mutual(experiment_1) <= entropy + 2e-13
    bound = (entropy+2*(1-probability)+binary_entropy(1-probability))/probability
    assert true_info <= bound + 2e-13
    s = m-rollback
    earlier = r**s
    epsilon = 1 - (earlier @ earlier)/earlier.sum()**2
    if epsilon <= .5:
        trace_bound = (-(m/rollback)*log1p(-epsilon)+2*epsilon+binary_entropy(epsilon))/(1-epsilon)
        assert true_info <= trace_bound + 2e-13
    if bits is not None:
        costs = wall_prefix_costs(joint.reshape(size**2, size**2), bits)
        assert 2*costs[:, :, 0].sum() <= true_info+2e-13
    return true_info, entropy, probability


def finite_center():
    labels = np.arange(16)
    spins = 1-2*((labels[:, None] >> np.arange(4)) & 1)
    features = np.column_stack([spins[:, 0], spins[:, 1:]*np.exp(.12*spins[:, :1])])
    t = np.exp(.4*(features @ features.T))
    center = np.mean([np.eye(16)[labels ^ (z << 1)] for z in range(8)], axis=0)
    info, entropy, prob = check_bands(t, center, 8, 1, 2, bits=8)
    print(f"Eight center twists: I={info:.8g}, shorter-circle S={entropy:.8g}, "
          f"acceptance={prob:.9f}")


if __name__ == "__main__":
    finite_center()
    for n, width in ((8, 1), (16, 2), (32, 3)):
        result = check_bands(magnetic_ring(16, 8., .35), np.eye(16), n, width, 2, bits=8)
        finer = check_bands(magnetic_ring(24, 8., .35), np.eye(24), n, width, 2)
        np.testing.assert_allclose(result, finer, atol=7e-11)
        info, entropy, prob = result
        print(f"SU2 magnetic ring n={n:2d}, w={width}: I={info:.9g}, "
              f"shorter-circle S={entropy:.9g}, acceptance={prob:.9f}")
