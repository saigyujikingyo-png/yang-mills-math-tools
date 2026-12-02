"""Rational checks for the two-copy Wilson transfer estimates in wilson_gain.md."""

from fractions import Fraction
from math import comb, factorial


def bessel_bounds(order, beta, terms=50):
    """Enclose I_order(beta) by its positive series and a geometric tail."""
    beta = Fraction(beta)
    if order < 0 or beta <= 0 or terms < 1:
        raise ValueError("Use a nonnegative order, positive beta, and at least one term.")
    half_beta = beta / 2
    term = half_beta**order / factorial(order)
    partial = Fraction(0)
    for k in range(terms):
        partial += term
        term *= half_beta**2 / ((k + 1) * (order + k + 1))
    tail_ratio = half_beta**2 / ((terms + 1) * (order + terms + 1))
    if tail_ratio >= 1:
        raise ValueError("Increase the number of terms for a decreasing tail.")
    return partial, partial + term / (1 - tail_ratio)


def loop_transfer_bounds(order, beta, steps):
    """Four links around one gauge-invariant loop, followed for 'steps' time steps."""
    if steps < 1:
        raise ValueError("The transfer must have positive time thickness.")
    numerator_lo, numerator_hi = bessel_bounds(order, beta)
    denominator_lo, denominator_hi = bessel_bounds(1, beta)
    return ((numerator_lo / denominator_hi) ** (4 * steps),
            (numerator_hi / denominator_lo) ** (4 * steps))


def character_power(power):
    """Coefficients of the nth power of the fundamental SU(2) character."""
    spins = {0: 1}
    for _ in range(power):
        next_spins = {}
        for spin, multiplicity in spins.items():
            for new_spin in (spin - 1, spin + 1):
                if new_spin >= 0:
                    next_spins[new_spin] = next_spins.get(new_spin, 0) + multiplicity
        spins = next_spins
    return spins


def difference_moment(order, spectrum):
    """Matched E[((X1-X2)(Y1-Y2))^order], from character orthogonality."""
    def joint_moment(left, right):
        left_spins, right_spins = character_power(left), character_power(right)
        return sum(a * right_spins[spin] * spectrum[spin]
                   for spin, a in left_spins.items() if spin in right_spins)

    result = Fraction(0)
    for i in range(order + 1):
        for j in range(order + 1):
            coefficient = (-1)**(i + j) * comb(order, i) * comb(order, j)
            result += (coefficient * joint_moment(i, j)
                       * joint_moment(order - i, order - j))
    return result


def affinity_upper(fundamental_lower, adjoint_upper):
    square = fundamental_lower**2
    return 1 - square / (2 + adjoint_upper + 2 * square)


def outward_endpoints(bounds, digits=8):
    """Scaled integer endpoints, rounded outwards."""
    scale = 10**digits
    lower, upper = bounds
    low = (lower.numerator * scale) // lower.denominator
    high = -((-upper.numerator * scale) // upper.denominator)
    return low, high, scale


def outward_interval(bounds):
    low, high, scale = outward_endpoints(bounds)
    return f"[{low}/{scale}, {high}/{scale}]"


def main():
    # The inequalities in the report only use spin 0, 1/2, and 1.
    r, s = Fraction(1, 2), Fraction(1, 6)
    spectrum = [1, r, s]
    assert difference_moment(1, spectrum) == 2 * r
    assert difference_moment(2, spectrum) == 4 + 2 * s + 4 * r**2
    assert 2**8 > 6**3  # 2^(-8/3) < 1/6
    continuum_affinity = affinity_upper(r, s)
    assert continuum_affinity == Fraction(29, 32)
    discrete_r = loop_transfer_bounds(2, 8, 1)
    discrete_s = loop_transfer_bounds(3, 8, 1)
    discrete_affinity = affinity_upper(discrete_r[0], discrete_s[1])
    print("beta_t=8, b=1: r =", outward_interval(discrete_r))
    print("beta_t=8, b=1: s =", outward_interval(discrete_s))
    _, high, scale = outward_endpoints((0, discrete_affinity))
    print(f"beta_t=8, b=1: affinity <= {high}/{scale}")
    positive_coupling = Fraction(1, 2**40)
    strong_r_lower, _ = loop_transfer_bounds(2, Fraction(1, 32), 1)
    assert strong_r_lower > 1024 * positive_coupling
    c_lower = (strong_r_lower / 4 - 512 * positive_coupling / 7
               - (256 * positive_coupling / 7)**2)
    assert c_lower > Fraction(1, 2**31)
    print("beta_t=1/32, beta_s=2^-40, b=1: plaquette covariance > 2^-31")
    print("cells | lower bound for global absolute-kernel norm at r=1/2")
    for cells in (8, 32, 64, 128):
        lower = 1 - continuum_affinity**cells
        print(f"{cells:5} | {outward_interval((lower, lower))}")


if __name__ == "__main__":
    main()
