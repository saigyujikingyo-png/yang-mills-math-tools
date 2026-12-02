"""Certified low eigenvalues of the open, reflection-even two-square SU(2) block."""

from fractions import Fraction as Q
from itertools import product
from math import ceil, floor, lcm

import numpy as np
from scipy.linalg import eigh

from scalar.spin_tail import spin_tail


def configurations(cutoff):
    return [(a, b, c) for a, b, c in product(range(cutoff), repeat=3)
            if abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0]


def transitions(state, arm):
    """Magnetic trace on arm 0 or 1; columns in the unnormalised spin-network basis."""
    a, b, c = state
    n = state[arm]
    spectator = state[1-arm]
    gamma = Q(n*(n+2) + c*(c+2) - spectator*(spectator+2), 8)
    for p, q in product((-1, 1), repeat=2):
        if n + p < 0 or c + q < 0:
            continue
        first = Q(n + (2 if p == 1 else 0), 2)
        third = Q(c + (2 if q == 1 else 0), 2)
        weight = (first * third + p*q*gamma) / ((n+1) * (c+1))
        if weight:
            dest = [a, b, c+q]
            dest[arm] += p
            yield tuple(dest), weight


def forms(cutoff, coupling, even=True):
    """Exact energy and Gram forms in the even or complete gauge-invariant basis."""
    if cutoff < 2 or coupling < 0:
        raise ValueError("Use cutoff >=2 and nonnegative magnetic coupling.")
    coupling = Q(coupling)
    states = configurations(cutoff)
    def representative(state):
        a, b, c = state
        return (min(a,b), max(a,b), c) if even else state
    orbits = sorted({representative(s) for s in states})
    ix = {s: i for i, s in enumerate(orbits)}
    size = len(orbits)
    gram = [Q(0)] * size
    energy = [[Q(0)] * size for _ in range(size)]
    for state in states:
        a, b, c = state
        j = ix[representative(state)]
        weight = Q(1, (a+1)*(b+1)*(c+1))
        gram[j] += weight
        energy[j][j] += weight * Q(3*a*(a+2) + 3*b*(b+2) + c*(c+2), 2)
        for arm in (0, 1):
            for dest, transition in transitions(state,arm):
                if max(dest) < cutoff:
                    i = ix[representative(dest)]
                    norm_dest = Q(1, (dest[0]+1)*(dest[1]+1)*(dest[2]+1))
                    energy[i][j] -= coupling * norm_dest * transition
    if any(energy[i][j] != energy[j][i] for i in range(size) for j in range(i)):
        raise ArithmeticError("Magnetic form must be symmetric.")
    return energy, gram


def inertia_below(energy, gram, threshold):
    """Exact negative inertia from signs of leading minors, using integer Bareiss."""
    rows = []
    for i, source in enumerate(energy):
        row = source.copy()
        row[i] -= threshold * gram[i]
        scale = lcm(*(v.denominator for v in row))
        rows.append([int(v * scale) for v in row])
    # Each leading minor has the same sign after independent positive row scaling.
    n = len(rows)
    previous = 1
    changes = 0
    for k in range(n):
        pivot = rows[k][k]
        if not pivot:
            raise ArithmeticError("A leading minor vanished; use a different threshold.")
        changes += (pivot < 0) != (previous < 0)
        if k + 1 < n:
            for i in range(k + 1, n):
                row = rows[i]
                factor = row[k]
                for j in range(k + 1, n):
                    value, remainder = divmod(row[j] * pivot - factor * rows[k][j], previous)
                    if remainder:
                        raise ArithmeticError("Inexact division in integer determinant calculation.")
                    row[j] = value
        previous = pivot
    return changes


def ritz_brackets(energy, gram, count, scale=100000):
    """Floating eigenvalues select endpoints. Every endpoint is verified with integers."""
    approx = eigh(np.array(energy,dtype=float), np.diag(np.array(gram,dtype=float)),
                  subset_by_index=(0,count-1), eigvals_only=True)
    result = []
    for k, value in enumerate(approx):
        lo, hi = Q(floor(value*scale)-1,scale), Q(ceil(value*scale)+1,scale)
        if inertia_below(energy,gram,lo) != k or inertia_below(energy,gram,hi) != k+1:
            raise ArithmeticError("Candidate endpoints did not enclose a simple Ritz value.")
        result.append((lo,hi))
    return result


def certify_levels(energy, gram, potential_norm, tail_bound):
    """Apply min-max to each exact Ritz enclosure with its spectral-window loss."""
    results = []
    for ritz_lo, ritz_hi in ritz_brackets(energy,gram,2):
        u = min(Q(1), tail_bound(ritz_hi + potential_norm))
        if u >= 1:
            raise ArithmeticError("Increase cutoff until the low-energy projection is injective.")
        lo = (1-u*u)*(ritz_lo+potential_norm) - potential_norm - potential_norm*u
        results.append((lo,ritz_hi,u))
    gap = results[1][0]-results[0][1],results[1][1]-results[0][0]
    return len(gram), results, gap


def enclosure(cutoff=8, coupling=Q(1)):
    """Open, joined pair. Three edge spins on each exterior arm are equal."""
    coupling = Q(coupling)
    energy, gram = forms(cutoff,coupling)
    def tail(delta):
        return (2*spin_tail(coupling,delta,cutoff,faces=1)
                + spin_tail(coupling,delta,cutoff,faces=2))
    return certify_levels(energy, gram, 2*coupling, tail)


def single_enclosure(cutoff=8, coupling=Q(1)):
    """One open square. Two disjoint copies have the same first even excitation gap."""
    coupling = Q(coupling)
    if cutoff < 2 or coupling < 0:
        raise ValueError("Use cutoff >=2 and nonnegative magnetic coupling.")
    energy = [[Q(0)] * cutoff for _ in range(cutoff)]
    for n in range(cutoff):
        energy[n][n] = Q(2*n*(n+2))
        if n:
            energy[n-1][n] = energy[n][n-1] = -coupling/2
    return certify_levels(energy, [Q(1)]*cutoff, coupling,
                          lambda delta: spin_tail(coupling,delta,cutoff,faces=1))


def fundamental_boundary(coupling):
    """Temple enclosure with one external fundamental at each end of the common edge."""
    coupling = Q(coupling)
    if not 0 <= coupling < Q(3,2):
        raise ValueError("The electric trial state requires coupling <3/2 for this Temple bound.")
    mean = Q(3,2)
    variance = coupling**2 / 2
    return mean - variance / (3 - 2*coupling), mean


def open_line_bounds(vacuum, coupling):
    """Energy and overlap of a fundamental link attached to the neutral vacuum."""
    coupling = Q(coupling)
    lo, hi = fundamental_boundary(coupling)
    e0_lo, e0_hi = vacuum
    second_lo = Q(9,2) - 2*coupling
    # In the normalized transporter state the exact mean cost equals 3/2.
    cost = lo-e0_hi, min(Q(3,2), hi-e0_lo)
    overlap = max(Q(0), (second_lo-e0_hi-Q(3,2)) / (second_lo-lo))
    return cost, overlap


if __name__ == "__main__":
    size, results, gap = enclosure()
    print("cutoff=8, coupling=1, even_basis_dimension",size)
    for name, (lo, hi, tail) in zip(("E0","E1"), results):
        print(name, floor(lo*10**6), ceil(hi*10**6), "x 1e-6; projection_loss_upper", float(tail))
    print("E1-E0", floor(gap[0]*10**6), ceil(gap[1]*10**6), "x 1e-6")
    _, _, disjoint = single_enclosure()
    print("before_gluing", floor(disjoint[0]*10**6), ceil(disjoint[1]*10**6), "x 1e-6")
    print("change_at_gluing", floor((gap[0]-disjoint[1])*10**6),
          ceil((gap[1]-disjoint[0])*10**6), "x 1e-6")
    charged_lo, charged_hi = fundamental_boundary(1)
    print("fundamental_boundary_minus_E0", floor((charged_lo-results[0][1])*10**6),
          ceil((charged_hi-results[0][0])*10**6), "x 1e-6")
    cost, overlap = open_line_bounds(results[0][:2], 1)
    print("with_open_transporter_cost", floor(cost[0]*10**6), ceil(cost[1]*10**6),
          "x 1e-6; overlap_squared_at_least", floor(overlap*10**6), "x 1e-6")
