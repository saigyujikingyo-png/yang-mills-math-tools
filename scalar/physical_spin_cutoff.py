"""Check discrete Wilson spin cutoffs in the four-link SU(2) magnetic loop."""

import math

import numpy as np
from mpmath import iv
from scipy.special import ive


def exponent(beta, highest):
    z = highest / (6 * beta)
    return 6 * beta * (z * math.asinh(z) - z*z/(math.sqrt(1+z*z)+1))


def magnetic_loop(beta, labels):
    j = np.arange(labels)
    half = ive(abs(j[:, None]-j), beta/2) - ive(j[:, None]+j+2, beta/2)
    electric = (ive(j+1, beta) / ive(1, beta))**4
    transfer = (half * electric) @ half
    return transfer / np.linalg.eigvalsh(transfer)[-1]


def single_link_law(transfer, period):
    powered = np.linalg.matrix_power(transfer, period)
    return powered.diagonal() / np.trace(powered)


def check_loop(beta, labels):
    transfer = magnetic_loop(beta, labels)
    period = 4
    law = single_link_law(transfer, period)
    cutoff = max(3, round(2*math.sqrt(beta)))
    larger = single_link_law(magnetic_loop(beta, labels+15), period)
    np.testing.assert_allclose(law, larger[:labels], atol=3e-12, rtol=5e-10)
    tail = law[cutoff:].sum()
    assert tail <= 4*math.exp(-exponent(beta, cutoff))

    # A physical character-j loop has reduced weight 1/(j+1) in each left m.
    for y in (.025, .055, .12):
        block_values = [np.exp(2*y*np.arange(-j, j+1, 2)).mean() for j in range(labels)]
        assert np.dot(law, block_values) <= np.exp(6*beta*(np.cosh(y)-1)) + 1e-12

    # All four edges carry the same spin in this graph.
    compressed = transfer[:cutoff, :cutoff]
    z = np.trace(np.linalg.matrix_power(transfer, period))
    z_cut = np.trace(np.linalg.matrix_power(compressed, period))
    loss = 1-z_cut/z
    assert -1e-13 <= loss <= period*tail + 1e-13
    projected_output = np.linalg.svd(transfer[cutoff:, :], compute_uv=False)[0]
    assert projected_output <= 2*math.exp(-exponent(beta, cutoff)/2) + 1e-12
    median_spin_label = np.searchsorted(law.cumsum(), .5)
    print(f"SU2 loop beta={beta:g}  median highest weight={median_spin_label}  "
          f"cut={cutoff}  tail={tail:.6g}  trace loss={loss:.6g}")


def four_dimensional_bounds():
    beta, volume, period = 2.299188, 6**3, 8
    for cut in (28, 40, 48):
        d = exponent(beta, cut)
        op = 4*math.sqrt(3*volume)*math.exp(-d/2)
        trace = 12*period*volume*math.exp(-d)
        print(f"4D 6^3 x 8   cut={cut}  relative operator <= {op:.8g}  "
              f"relative thermal trace loss <= {trace:.8g}")
    slope = 11/(3*math.pi**2)
    cutoff_power = slope*exponent(1, 16)
    assert cutoff_power > 6.02
    print(f"cut/β=16   exponential tail as a power of a: {cutoff_power:.8f}")


def check_reported_enclosures():
    beta = iv.mpf("2.299188")
    z = 40/(6*beta)
    radical = iv.sqrt(1+z**2)
    d = 6*beta*(z*iv.log(z+radical) - z**2/(1+radical))
    operator = 4*iv.sqrt(3*6**3)*iv.exp(-d/2)
    trace = 12*8*6**3*iv.exp(-d)
    assert iv.mpf("4.8468485e-8") < operator < iv.mpf("4.8468487e-8")
    assert iv.mpf("4.6983882e-15") < trace < iv.mpf("4.6983884e-15")
    z_cont = iv.mpf(16)/6
    radical_cont = iv.sqrt(1+z_cont**2)
    d_cont = 6 * (11/(3*iv.pi**2)) * (
        z_cont*iv.log(z_cont+radical_cont) - z_cont**2/(1+radical_cont))
    assert iv.mpf("6.0298374") < d_cont < iv.mpf("6.0298375")


def trace_tangent_check():
    # Projections at successive times need not commute with the transfer.
    rng = np.random.default_rng(187)
    for n in (2, 4, 8):
        for _ in range(30):
            a = rng.normal(size=(10, 10)) + 1j*rng.normal(size=(10, 10))
            t = a @ a.conj().T
            t /= np.linalg.eigvalsh(t)[-1]
            rho = np.linalg.matrix_power(t, n)
            z = np.trace(rho).real
            for cut in (3, 6, 9):
                tail = np.trace(rho[cut:, cut:]).real / z
                compressed = t[:cut, :cut]
                cut_rho = np.linalg.matrix_power(compressed, n)
                cut_trace = np.trace(cut_rho).real
                loss = 1 - cut_trace/z
                assert -1e-13 <= loss <= n*tail + 1e-13
                padded = np.zeros_like(t)
                padded[:cut, :cut] = compressed
                epsilon = np.linalg.norm(t - padded, 2)
                eig = np.linalg.eigvalsh(t)[::-1]
                cut_eig = np.linalg.eigvalsh(compressed)[::-1]
                ratio = cut_eig/cut_eig[0]
                assert np.all(eig[:cut] >= (1-epsilon)*ratio - 1e-13)
                assert np.all(eig[:cut] <= ratio + epsilon + 1e-13)
                if n*tail < 1:
                    cut_purity = np.trace(cut_rho @ cut_rho).real / cut_trace**2
                    v = (1-n*tail)**2 * cut_purity
                    if v > .5:
                        root = math.sqrt(2*v-1)
                        assert eig[1]**n <= (1-root)/(1+root) + 1e-13


def neutral_half_circle_check():
    # (Z2)^3 acts freely on the second coordinate of a sixteen-state space.
    labels = np.arange(16)
    group = labels % 8
    local = np.where(labels < 8, -1., 1.)
    signs = 1 - 2*((group[:, None] >> np.arange(3)) & 1)
    features = np.column_stack((local, (.8 + .15*local[:, None])*signs))
    t = np.exp(.31*(features @ features.T) + .13*(local[:, None]+local))
    t /= np.linalg.eigvalsh(t)[-1]
    rotations = [np.eye(16)[labels ^ g] for g in range(8)]
    neutral = np.mean(rotations, axis=0)
    for rotation in rotations:
        np.testing.assert_allclose(t @ rotation, rotation @ t, atol=1e-15)
    k = t @ t
    k0 = neutral @ k
    z, z0 = np.trace(k @ k), np.trace(k @ k0)
    factor = np.sqrt(z/z0)
    assert 1 <= factor <= np.sqrt(8)
    for a in range(16):
        middle = 1.3*(labels == a) + .2*(group == a % 8)
        start = .5 + (labels == ((a + 3) % 16))
        kf = start[:, None] * ((t * middle) @ t)
        kf2 = start[:, None]**2 * ((t * middle**2) @ t)
        expected = np.trace(kf @ k0) / z0
        moment = np.trace(kf2 @ k) / z
        assert expected <= factor*np.sqrt(moment) + 1e-13
    print(f"neutral half circle: {len(rotations)} twists, 16 inserted functions, factor={factor:.7f}")


if __name__ == "__main__":
    for beta, size in ((2.3, 22), (8., 30), (32., 52), (128., 80), (512., 150)):
        check_loop(beta, size)
    four_dimensional_bounds()
    check_reported_enclosures()
    trace_tangent_check()
    neutral_half_circle_check()
