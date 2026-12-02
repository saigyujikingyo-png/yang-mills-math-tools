"""Scalar propagation between two seven-link cells joined by a Wilson plaquette."""

from fractions import Fraction as Q
from math import ceil, floor

from scalar.two_faces import enclosure, open_line_bounds


def lowest_bracket(diagonal, off_diagonal, steps=55):
    """Rational bisection for the least eigenvalue of a real symmetric tridiagonal form."""
    diagonal = [Q(v) for v in diagonal]
    off_diagonal = [Q(v) for v in off_diagonal]
    if not diagonal or len(off_diagonal) + 1 != len(diagonal):
        raise ValueError("Incompatible tridiagonal dimensions.")
    radius = [abs(left) + abs(right) for left, right in
              zip([0] + off_diagonal, off_diagonal + [0])]
    lo = min(a - r for a, r in zip(diagonal, radius)) - 1
    hi = min(diagonal)
    for _ in range(steps):
        mid = (lo + hi) / 2
        prev, minor = Q(1), diagonal[0] - mid
        for i, edge in enumerate(off_diagonal, start=1):
            if minor <= 0:
                break
            prev, minor = minor, (diagonal[i] - mid) * minor - edge**2 * prev
        if minor > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def seam_certificate(gamma=Q(1)):
    """Outward estimates; all energy gaps are measured in units 1/tau."""
    gamma = Q(gamma)
    if not 0 <= gamma <= 1:
        raise ValueError("This certificate covers magnetic seam strength in [0,1].")
    _, levels, neutral = enclosure()
    charged, weight = open_line_bounds(levels[0][:2], Q(1))
    fundamental = 3 + 2 * charged[0]
    other = Q(8)
    outside_neutral = lowest_bracket([fundamental, other-gamma], [gamma])[0]
    first_excited = lowest_bracket([neutral[0], fundamental, other-gamma],
                                   [gamma/2, gamma])[0]
    ground_upper = lowest_bracket([0,6], [gamma/2])[1]
    ground_lower = -gamma**2 / (4*outside_neutral)
    charge_norm = gamma/(2*outside_neutral)
    higher_norm = gamma*charge_norm/(other-gamma)
    mean_max = charge_norm + charge_norm**2
    second_min = (1-charge_norm**2)/4 - higher_norm/2
    variance_min = second_min - mean_max**2
    if variance_min <= 0:
        raise ArithmeticError("The scalar variance was not certified.")
    return {
        "disconnected_rate_min": fundamental,
        "disconnected_rate_max": 3 + 2*charged[1],
        "lowest_pair_weight_min": weight**2,
        "excursion_rate_min": outside_neutral,
        "vacuum_shift_min": ground_lower,
        "vacuum_shift_max": ground_upper,
        "scalar_rate_min": first_excited-ground_upper,
        "scalar_rate_max": 2*(1-second_min)/variance_min,
        "scalar_variance_min": variance_min,
    }


if __name__ == "__main__":
    for gamma in (Q(0), Q(1,2), Q(1)):
        print("seam coupling", gamma)
        for key, value in seam_certificate(gamma).items():
            rounding = ceil if key.endswith("max") else floor
            print(key, rounding(value * 10**6), "x 1e-6")
