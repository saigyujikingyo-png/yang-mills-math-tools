"""Rational upper bounds for high SU(2) spins in a low-energy spectral window."""

from collections import defaultdict
from fractions import Fraction as Q

import numpy as np
from scipy.linalg import eigh_tridiagonal


def trace_power(multiplicity):
    """Coefficients of (chi_1/2)^k in orthonormal SU(2) characters chi_n."""
    if multiplicity < 0:
        raise ValueError("Number of trace insertions must be nonnegative.")
    coeff = {0: Q(1)}
    for _ in range(multiplicity):
        result = defaultdict(Q)
        for n, val in coeff.items():
            result[n + 1] += val / 2
            if n:
                result[n - 1] += val / 2
        coeff = result
    return dict(sorted(coeff.items()))


def spin_tail(coupling, energy, n, faces=4):
    """Norm bound on spins >=n/2. Inputs are sigma*tau and Delta*tau."""
    coupling, energy = map(Q, (coupling, energy))
    if coupling < 0 or energy < 0 or n < 0 or faces < 0:
        raise ValueError("Expected nonnegative parameters.")
    bound = Q(1)
    for k in range(1, n + 1):
        separation = Q(k * (k + 2), 2) - energy
        if separation > 0:
            bound *= min(Q(1), faces * coupling / separation)
    return bound


def block_cutoff(coupling, energy, num_links, tolerance, faces=4):
    """First n giving norm <= tolerance after removing spins >=n/2 in a block."""
    tolerance = Q(tolerance)
    if num_links < 1 or not 0 < tolerance < 1:
        raise ValueError("Use a nonempty block and tolerance strictly between zero and one.")
    n = 1
    while num_links * spin_tail(coupling, energy, n, faces)**2 > tolerance**2:
        n += 1
    return n


def single_square(coupling, cutoff, energy):
    """Independent finite-matrix check on the open, gauge-invariant square."""
    if cutoff < 1 or energy < 0 or coupling < 0:
        raise ValueError("Invalid parameters.")
    n = np.arange(cutoff + 1)
    diag = 2.0 * n * (n + 2)
    offdiag = np.full(cutoff, -float(coupling) / 2)
    values, states = eigh_tridiagonal(diag, offdiag)
    return values, states[:, values <= values[0] + energy]


if __name__ == "__main__":
    print("P^2", trace_power(2), "P^4", trace_power(4))
    print("sigma*tau,Delta*tau,links,tolerance,first_excluded_n,largest_kept_spin")
    for coupling, energy, size in [(Q(1, 10), 1, 7), (1, 2, 7), (4, 2, 7), (16, 2, 7),
                                    (16, 2, 192), (64, 2, 192)]:
        tol = Q(1, 10000)
        n = block_cutoff(coupling, energy, size, tol)
        print(f"{coupling},{energy},{size},{tol},{n},{Q(n-1,2)}")
