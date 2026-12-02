"""Enumerate both periodic cuts and their conditional block distributions."""

from itertools import product
import math

import numpy as np


def h_squared(p, q):
    return .5 * np.square(np.sqrt(p) - np.sqrt(q)).sum()


def block_disclosures(r, bits):
    blocks = bits.shape[1]
    squared = np.empty((blocks, blocks))
    for i, j in product(range(blocks), repeat=2):
        # Keep X_<i,Z_<j as prefixes and expose a binary Z_j.
        joint = np.zeros((2**i, 2**j, 2, 2))
        px = bits[:, :i] @ (2 ** np.arange(i))
        pz = bits[:, :j] @ (2 ** np.arange(j))
        np.add.at(joint, (px[:, None], pz, bits[:, j], bits[:, i, None]), r)
        eps = 0.
        for prefix in joint.reshape(-1, 2, 2):
            baseline = prefix.sum(axis=0) / prefix.sum()
            for row in prefix:
                eps += row.sum() * h_squared(row / row.sum(), baseline)
        squared[i, j] = eps
    return squared


def whole_cut_disclosures(r, bits):
    result = []
    for i in range(bits.shape[1]):
        prefixes = bits[:, :i] @ (2 ** np.arange(i))
        joint = np.zeros((2**i, 2, len(bits)))
        np.add.at(joint, (prefixes, bits[:, i]), r)
        error = 0.
        for prefix in joint:
            independent = prefix.sum(axis=1)[:, None] * prefix.sum(axis=0) / prefix.sum()
            error += h_squared(prefix, independent)
        result.append(error)
    return np.array(result)


def parity_check():
    bits = np.array(list(product([0, 1], repeat=5)))
    parity = (-1)**bits.sum(axis=1)
    law = (1 + .55 * parity[:, None] * parity) / len(bits)**2
    endpoint = h_squared(law, np.full_like(law, 1/len(bits)**2))
    pairwise = block_disclosures(law, bits)
    whole = whole_cut_disclosures(law, bits)
    np.testing.assert_allclose([pairwise[-1, -1], whole[-1]], endpoint)
    np.testing.assert_allclose([pairwise.sum(), whole.sum()], endpoint)
    print(f"parity-only dependence: final conditional block pair H2={pairwise[-1, -1]:.7f}")


def run():
    bits = np.array(list(product([0, 1], repeat=3)))
    spins = 1 - 2 * bits
    magnetic = .25 * (spins * np.roll(spins, 1, axis=1)).sum(axis=1)
    electric = np.exp(.72 * spins @ spins.T)
    t = np.exp(magnetic[:, None] / 2) * electric * np.exp(magnetic / 2)
    eigenvalues, vectors = np.linalg.eigh(t)
    assert eigenvalues.min() > 0.
    t /= eigenvalues[-1]
    vacuum = np.abs(vectors[:, -1])
    ratio = eigenvalues[-2] / eigenvalues[-1]
    for n in (4, 8, 12):
        k = np.linalg.matrix_power(t, n // 2)
        z = np.square(k).sum()
        r = np.square(k) / z
        a = k[:, :, None, None] * k[None, None, :, :]
        b = a.swapaxes(1, 3)
        u = np.trace(np.linalg.matrix_power(t, 2 * n)) / z**2
        swap_score = (a-b)**2 / (a*a + b*b)
        np.testing.assert_allclose(
            [np.sum(a*b) / z**2, 1 - np.sum(a*a * swap_score) / z**2,
             1 - h_squared(a*a/z**2, b*b/z**2)], u, atol=1e-13)
        p0 = (vacuum @ np.sqrt(r) @ vacuum)**2
        np.testing.assert_allclose(p0, 1/z, atol=1e-13)
        product_marginals = r.sum(axis=0)[None, :] * r.sum(axis=1)[:, None]
        eps = block_disclosures(r, bits)
        whole = whole_cut_disclosures(r, bits)
        endpoint = h_squared(r, product_marginals)
        assert 1 - u <= 4 * endpoint + 1e-13
        assert endpoint <= np.sqrt(eps).sum()**2 + 1e-13
        assert endpoint <= 7*whole.sum() + 1e-13
        assert np.all(whole <= 7*eps.sum(axis=1) + 1e-13)
        rho = ratio**n
        assert u <= (1 + rho*rho) / (1 + rho)**2 + 1e-13
        certified = 0.
        if u > .5:
            upper = 2 * (1-u) / (1 + math.sqrt(2*u-1))**2
            certified = -math.log(upper) / n
            assert rho <= upper + 1e-13
        print(f"N={n:2d}  1-u={1-u:.8f}  H2 endpoints={endpoint:.8f}"
              f"  max local H2={eps.max():.8f}  gap lower={certified:.7f}"
              f"  exact gap={-math.log(ratio):.7f}")
    rho = .071
    u = (1 + rho*rho) / (1 + rho)**2
    np.testing.assert_allclose(2 * (1-u) / (1 + math.sqrt(2*u-1))**2, rho)
    for copies in (1, 10, 100):
        print(f"independent two-level systems={copies:3d}  fixed-time purity={u**copies:.8g}")
    mass, c = .72, 10.
    for side in (8, 32, 128, 512):
        # Choose physical length units with ell=1, and M=side^3.
        short_time = c * math.log(side)
        x = math.exp(-mass * short_time)
        log_purity = side**3 * (math.log1p(x*x) - 2 * math.log1p(x))
        error = -math.expm1(log_purity)
        q = 2 * error / (1 + math.sqrt(1 - 2*error))**2
        certified = -math.log(q) / short_time
        odds = math.expm1(side**3 * math.log1p(x))
        assert odds <= q * (1 + 1e-12)
        long_odds = math.expm1(side**3 * math.log1p(math.exp(-mass * (3*short_time))))
        assert long_odds <= q**3
        assert certified <= mass and abs(certified - (mass-3/c)) < 1e-4
        print(f"short thermal circle  L={side:3d}  1-u={error:.5g}"
              f"  inferred gap={certified:.7f}  limiting bound={mass-3/c:.2f}")


if __name__ == "__main__":
    run()
    parity_check()
