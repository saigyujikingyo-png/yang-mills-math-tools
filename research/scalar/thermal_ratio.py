"""Check the positive thermal trace and its log-convex translated ratio."""

from itertools import product

import numpy as np
from scipy.special import logsumexp


def check_reflected_word():
    energies = np.array([0., .16, .7, 1.4])
    word = np.array([[1, 2j, .3, 0], [-1, .4, 2, .1j],
                     [.8j, -.4, 0, 1.3], [.6, .9, .2j, 1.]])
    tau, width = 2, 3
    step = np.diag(np.exp(-tau * energies))
    difference = step @ word - word @ step
    for period in (54, 55):
        log_partition = logsumexp(-period * energies)
        measured = []
        for n in range(1, 20):
            power = period/2 - width - tau - n
            assert power > 0
            block = (np.exp(-n*energies)[:, None] * difference
                     * np.exp(-power*energies)[None, :])
            norm = np.vdot(block, block).real * np.exp(-log_partition)
            direct = np.trace(np.diag(np.exp(-2*n*energies)) @ difference
                              @ np.diag(np.exp(-2*power*energies)) @ difference.conj().T)
            np.testing.assert_allclose(norm, direct * np.exp(-log_partition), atol=4e-15)
            measured.append(np.log(norm))
        assert np.min(np.diff(measured, 2)) >= -2e-14
    print("Reflected word trace, commutator and log-convexity passed for both time parities.")


def soft_log_norm(period, n):
    energies = np.array([1., 1/period])
    log_weights = np.array([0., -np.sqrt(period)])
    log_weights += 2 * np.log(-np.expm1(-energies))
    return logsumexp(np.logaddexp(-2*n*energies, -(period-2*n-2)*energies)
                     + log_weights) - logsumexp([0., -float(period), -1.])


def check_all_paths():
    transfer = np.array([[1.3, .29], [.29, .71]])
    edge_word = np.array([[.3+.2j, 1-.1j], [-.4+.8j, .7-.3j]])
    band = edge_word * transfer
    difference = transfer @ band - band @ transfer
    for period in (9, 10):
        paths = np.array(list(product(range(2), repeat=period)))
        weights = transfer[paths, np.roll(paths, -1, axis=1)].prod(axis=1)
        partition = weights.sum()
        for n in (1, 2):
            positive = (edge_word[paths[:, n+1], paths[:, n+2]]
                        - edge_word[paths[:, n], paths[:, n+1]])
            reflected = (edge_word[paths[:, -n-1], paths[:, -n-2]]
                         - edge_word[paths[:, -n], paths[:, -n-1]]).conj()
            pairing = weights @ (positive * reflected) / partition
            trace = np.trace(np.linalg.matrix_power(transfer, 2*n) @ difference
                             @ np.linalg.matrix_power(transfer, period-2*n-4)
                             @ difference.conj().T) / partition
            np.testing.assert_allclose(pairing, trace, atol=3e-15)
            if period % 2 == 0:
                moment = 0.
                for left, right in product(range(2), repeat=2):
                    use = (paths[:, 0] == left) & (paths[:, period//2] == right)
                    mass = weights[use].sum()
                    moment += abs(weights[use] @ positive[use])**2 / mass
                np.testing.assert_allclose(moment/partition, trace, atol=3e-15)
    print("All length-9/10 paths and the even-period two-slice conditional mean agree.")


if __name__ == "__main__":
    check_reflected_word()
    check_all_paths()
    for period in (256, 4096, 65536):
        values = []
        for n in (int(period**.25), period//8):
            log_ratio = soft_log_norm(period, n+1) - soft_log_norm(period, n)
            values.append(np.exp(log_ratio))
        print(f"period={period:5d}  distance=P^(1/4)  {values[0]:.9f}  "
              f"distance=P/8  {values[1]:.9f}")
    np.testing.assert_allclose(values[0], np.exp(-2), atol=2e-13)
    assert values[1] > .999
