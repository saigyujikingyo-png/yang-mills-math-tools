"""Deterministic checks of the two-circle flux-resolved thermal endpoint."""
import math

import numpy as np


SHARP = 1 + 1/math.sqrt(2)


def endpoint(sectors):
    """Return d_Gamma and actual probability outside one leading state per sector.

    Inputs are the eigenterms of T**N, with arbitrary common normalization.
    """
    rows = [np.asarray(row, dtype=float) for row in sectors]
    if any(np.any(row < 0) or not np.isfinite(row).all() for row in rows):
        raise ValueError("Thermal weights must be finite and nonnegative")
    total = sum(float(v.sum()) for v in rows)
    if total <= 0:
        raise ValueError("The partition function must be positive")
    mass = np.array([v.sum()/total for v in rows])
    top = np.array([v.max(initial=0)/total for v in rows])
    two = np.array([np.linalg.norm(v)/total for v in rows])
    return float((mass-two).sum()), float((mass-top).sum())


def from_long(p, sector_probabilities):
    a = np.array(sector_probabilities, dtype=float)
    if not 0 < p <= 1 or np.any(a < 0) or not np.isclose(a.sum(), 1., rtol=0, atol=1e-12):
        raise ValueError("Expected a physical ordinary purity and long-circle probabilities")
    return 1-math.sqrt(p)*np.sqrt(a).sum()


def refresh(size, excited_weight):
    return excited_weight*np.eye(size) + (1-excited_weight)*np.ones((size, size))/size


def matrix_check():
    # One four-state spectator, one two-state local spin, three independent flux signs.
    n = 3
    e_spectator, m, splitting = 1.5, .6, .07
    neutral = np.kron(refresh(4, math.exp(-e_spectator)), refresh(2, math.exp(-m)))
    factor = refresh(2, math.exp(-splitting))
    center = np.kron(factor, np.kron(factor, factor))
    full = np.kron(neutral, center)
    assert np.all(full > 0) and np.linalg.eigvalsh(full)[0] > 0
    neutral_e = np.array([0., m, e_spectator, e_spectator+m,
                          e_spectator, e_spectator+m, e_spectator, e_spectator+m])
    traces = {}
    for length in (n, 2*n):
        power = np.linalg.matrix_power(full, length)
        per_flux = []
        for e in range(8):
            ch = np.array([(-1)**((e&z).bit_count()) for z in range(8)])
            proj = np.kron(np.eye(8), np.outer(ch, ch)/8)
            per_flux.append(np.trace(proj @ power))
        traces[length] = np.array(per_flux)
        assert np.isclose(traces[length].sum(), np.trace(power))
    e_rows = [neutral_e+e.bit_count()*splitting for e in range(8)]
    weights = [np.exp(-n*v) for v in e_rows]
    d, tail = endpoint(weights)
    z1, z2 = traces[n], traces[2*n]
    p = z2.sum()/z1.sum()**2
    assert math.isclose(d, from_long(p, z2/z2.sum()), abs_tol=2e-14)
    cq1, cq2 = z1/z1[0], z2/z2[0]
    d_q = 1-np.sqrt((z2[0]/z1[0]**2)*cq2).sum()/cq1.sum()
    assert math.isclose(d_q, d, abs_tol=2e-14)
    e0, epsilon = .55, .24
    escape = sum(w[e >= epsilon].sum() for w, e in zip(weights, e_rows))/z1.sum()
    assert d <= tail <= SHARP*d and 0 <= escape-d <= math.sqrt(8)*math.exp(-n*e0/2)+8*math.exp(-n*epsilon)
    # Four-word inequality on two genuine different periods with a positive band.
    rng = np.random.default_rng(8829)
    b = rng.normal(size=(64, 9))
    band = b @ b.T
    n1, width = 6, 2
    z_first = np.trace(np.linalg.matrix_power(full, n1))
    z_second = np.trace(np.linalg.matrix_power(full, 2*n1))
    m1 = np.trace(np.linalg.matrix_power(full, n1-2*width) @ (band @ band))/z_first
    m2 = np.trace(np.linalg.matrix_power(full, 2*n1-2*width) @ (band @ band))/z_second
    assert m2 <= m1/math.sqrt(z_second/z_first**2)
    return d, tail, escape


def log1pexp(x):
    return max(x, 0.) + math.log1p(math.exp(-abs(x)))


def gas_parameters(P, B, target_energy):
    k = max(1, math.floor((target_energy*P-B)/math.log(2)))
    log_d = k*math.log(2)
    return (log_d+B)/P, log_d


def gas_window(P, B, target_energy):
    energy, _ = gas_parameters(P, B, target_energy)
    s1 = 2*log1pexp(-B+energy*P/2)-log1pexp(-B)
    s2 = 2*log1pexp(-B)-log1pexp(-B-energy*P)
    signal = -math.log(-math.expm1(-s2))
    return s1/P, signal, B/energy


def spectator(P, m=.8):
    energy, log_d = gas_parameters(P, 0., math.sqrt(P))
    def log_z0(s):
        return log1pexp(log_d-energy*s)+log1pexp(-m*s)
    def s2q(s):
        return 2*log_z0(s)-log_z0(2*s)
    # The flux multiplicities and their probabilities are included in ordinary purity.
    split = P**-2
    s2_full = s2q(P) + 3*(2*log1pexp(-P*split)-log1pexp(-2*P*split))
    dP = -math.expm1(-s2q(P)/2)
    d2P = -math.expm1(-s2q(2*P)/2)
    # Difference of the two <sigma(0) sigma(1)> before rounding either to its vacuum value.
    t1 = math.exp(-m*P)
    visible_diff = 2*math.sinh(m)*t1*(1-t1)/((1+t1)*(1+t1*t1))
    return dP, d2P, math.exp(-s2_full), visible_diff


def main():
    d, tail, escape = matrix_check()
    rng = np.random.default_rng(913741)
    for _ in range(500):
        sample = [np.exp(rng.uniform(-40, 12, size=rng.integers(1, 60))) for _ in range(8)]
        d1, tail1 = endpoint(sample)
        assert -1e-14 <= d1 <= tail1+1e-14 <= SHARP*d1+2e-14
    ds, ts = endpoint([np.array([.5, .5])])
    assert math.isclose(ts/ds, SHARP)
    print(f"64-state transfer: d_Gamma={d:.8f}, tail outside eight leading states={tail:.8f}, probability E>=0.24={escape:.8f}")
    print("P   energy target       S1/P      -log(1-p2)       B/E")
    for P in (64, 256, 1024, 4096):
        for target in (P**.25, math.sqrt(P)):
            row = gas_window(P, math.sqrt(P), target)
            print(f"{P:4d} {target:14.6f} {row[0]:11.6f} {row[1]:15.6f} {row[2]:10.6f}")
    print("P   d_Gamma(P)    d_Gamma(2P)   ordinary_p(P)   visible two-circle difference")
    for P in (8, 16, 32, 64, 128):
        row = spectator(P)
        print(f"{P:3d} {row[0]:12.8f} {row[1]:14.6g} {row[2]:15.8f} {row[3]:18.6g}")
    last = spectator(128)
    assert abs(last[0]-.5) < 1e-12 and last[1] < 1e-30 and abs(last[2]-1/32) < 2e-6
    print("Passed the sharp constant, normalized twist traces, comparison of four-word moments, and both exact refresh spectra.")


if __name__ == "__main__":
    main()
