"""Finite checks for block_uv_disclosure.md. Run with Python and NumPy."""

from itertools import product
from fractions import Fraction
from math import ceil, exp, expm1, lgamma, log, log1p

import numpy as np


def poisson_tail_upper(mean, maximum):
    """Bound the omitted Poisson tail by its first atom and a geometric tail."""
    first = maximum + 1
    ratio = mean / (first + 1)
    if ratio >= 1:
        return 1.0
    first_mass = exp(-mean + first * log(mean) - lgamma(first + 1))
    return min(1.0, first_mass / (1 - ratio))


def angular_error(beta, faces, maximum):
    tail = poisson_tail_upper(2 * beta, maximum)
    if tail == 1:
        return float("inf")
    width = -faces * log1p(-tail)
    if width > 400:
        return float("inf")
    return (expm1(width / 2) + expm1(3 * width / 2)) / np.sqrt(2)


def certified_angular_error(beta_as_text, faces, maximum):
    """A rational upper bound including the Poisson exponential and Hellinger factors."""
    mean = 2 * Fraction(beta_as_text)
    term = Fraction(1)
    exp_lower = term
    for k in range(1, max(100, maximum + 2)):
        term = term * mean / k
        exp_lower += term
        if k == maximum + 1:
            first_unweighted = term
    tail = first_unweighted / (exp_lower * (1 - mean / (maximum + 2)))
    width = faces * tail / (1 - tail)
    x = width / 2
    assert 0 <= 3 * x < 1
    # exp(x)-1 <= x + x^2/[2(1-x/3)] by the series tail.
    def expm1_upper(z):
        return z + z*z / (2*(1-z/3))
    factor = Fraction(707106782, 10**9)
    assert 2 * factor**2 > 1
    return factor * (expm1_upper(x) + expm1_upper(3*x))


def quaternion_product(q, r):
    a, v = q[0], q[1:]
    b, w = r[0], r[1:]
    return np.r_[a * b - v @ w, a * w + b * v + np.cross(v, w)]


def test_trace_words():
    rng = np.random.default_rng(23)
    q = rng.normal(size=(3, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    a, b, c = q[:, 0]
    u, v, w = q[:, 1:]
    from_invariants = a*b*c - c*(u @ v) - a*(v @ w) - b*(u @ w) - np.cross(u, v) @ w
    from_words = quaternion_product(quaternion_product(q[0], q[1]), q[2])[0]
    assert abs(from_invariants - from_words) < 1e-14
    frame = rng.normal(size=4)
    frame /= np.linalg.norm(frame)
    inverse = frame * np.array([1, -1, -1, -1])
    moved = [quaternion_product(quaternion_product(frame, h), inverse) for h in q]
    assert abs(quaternion_product(quaternion_product(*moved[:2]), moved[2])[0] - from_words) < 1e-14
    # Three independent pure imaginary quaternions: identical Gram matrices
    # under a reversal of orientation, and opposite triple traces.
    axes = np.eye(4)[1:]
    assert quaternion_product(quaternion_product(*axes[:2]), axes[2])[0] == -1
    assert quaternion_product(quaternion_product(*axes[:2]), -axes[2])[0] == 1


def information(probability):
    """Input axes (conditioning, first observation, second observation)."""
    c_mass = probability.sum(axis=(1, 2), keepdims=True)
    independent = np.divide(
        probability.sum(axis=2, keepdims=True) * probability.sum(axis=1, keepdims=True),
        c_mass, out=np.zeros_like(probability), where=c_mass > 0,
    )
    positive = probability > 0
    distance = 0.5 * np.square(np.sqrt(probability) - np.sqrt(independent)).sum()
    relative_entropy = np.sum(probability[positive] * np.log(probability[positive] / independent[positive]))
    return distance, relative_entropy


def wall_prefix_costs(joint, bits):
    """Read one new bit per end, conditioning on both previously read words."""
    assert joint.shape == (2**bits, 2**bits)
    costs = np.empty((bits, bits, 2))
    for i in range(bits):
        for j in range(bits):
            axes = (2**i, 2, 2**(bits-i-1), 2**j, 2, 2**(bits-j-1))
            partial = joint.reshape(axes).sum(axis=(2, 5))
            conditioned = partial.transpose(0, 2, 1, 3).reshape(-1, 2, 2)
            costs[i, j] = information(conditioned)
    h2, kl = information(joint[None, :, :])
    assert h2 <= 49*costs[:, :, 0].sum() + 1e-14
    np.testing.assert_allclose(costs[:, :, 1].sum(), kl, atol=2e-14)
    return costs


def check_parity_walls():
    bits = 3
    signs = np.array([(-1)**i.bit_count() for i in range(2**bits)])
    joint = (1 + .8*np.outer(signs, signs)) / 2**(2*bits)
    costs = wall_prefix_costs(joint, bits)
    expected = np.zeros((bits, bits))
    expected[-1, -1] = 1 - (np.sqrt(1.8) + np.sqrt(.2))/2
    np.testing.assert_allclose(costs[:, :, 0], expected, atol=1e-15)
    print(f"Three-bit walls: conditional H2 in last pair = {costs[-1, -1, 0]:.9f}")


def check_strong_coupling_walls():
    beta = Fraction(1, 100)
    time_steps, half_width, sites = 64, 1, 8**3
    distance = time_steps//2 - 2*half_width - 4
    edges = 4*(2*half_width+3)*sites
    q_upper = 18*beta  # tanh(beta) < beta
    cost = edges * q_upper**distance / (1-q_upper)
    assert cost < Fraction("5.5e-16")
    print(f"4D SU2 8^3 x 64, beta=.01, wall half-width 1: each conditional H2 <= {float(cost):.7g}")


def wall_word(wall, center, radius):
    label = 0
    for d in range(-radius, radius + 1):
        label = 2 * label + int(wall[(center + d) % len(wall)] > 0)
    return label


def arc(kernels, start, steps):
    matrix = np.eye(2)
    for d in range(steps):
        matrix = matrix @ kernels[(start + d) % len(kernels)]
    return matrix


def free_midpoint(kernels, center, radius):
    left = arc(kernels, center - radius, radius)
    right = arc(kernels, center, radius)
    free = left.sum(axis=0) * right.sum(axis=1)
    free /= free.sum()
    discrepancy = 0.0
    for l, r in product(range(2), repeat=2):
        pinned = left[l] * right[:, r]
        pinned /= pinned.sum()
        discrepancy = max(discrepancy, abs(pinned[0] - free[0]))
    return free, discrepancy


def check_two_state_law(radius, length=10):
    """Exhaust a separate two-state periodic Gibbs model, including all walls."""
    half = length // 2
    assert 2 * radius < half
    alphabet = 2 ** (2 * radius + 1)
    shape = (2, alphabet, alphabet, 4, 4)  # prefix, near wall, far wall, X, Z
    joint, replaced_near, replaced_both = (np.zeros(shape) for _ in range(3))
    spin = np.array([-1, 1])
    signs = np.outer(spin, spin)
    eta_mass = 0.
    total = 0.
    for sequence in product(spin, repeat=length):
        wall = np.array(sequence)
        field = 0.50
        kernels = [
            np.exp(0.63 * signs + field / 2 * (wall[t] * spin[:, None] + wall[(t+1) % length] * spin))
            for t in range(length)
        ]
        joint_ends = arc(kernels, 0, half) * arc(kernels, half, half).T
        wall_mass = exp(0.41 * np.dot(wall, np.roll(wall, -1))) * joint_ends.sum()
        joint_ends /= joint_ends.sum()
        first, worst = free_midpoint(kernels, 0, radius)
        last, _ = free_midpoint(kernels, half, radius)
        eta_mass += wall_mass * worst
        total += wall_mass
        prefix = np.exp(0.71 * spin * wall[0])
        prefix /= prefix.sum()
        s = wall_word(wall, 0, radius)
        t = wall_word(wall, half, radius)
        i = 2 * int(wall[0] > 0)
        j = 2 * int(wall[half] > 0)
        for a, weight in enumerate(wall_mass * prefix):
            key = (a, s, t, slice(i, i + 2), slice(j, j + 2))
            joint[key] += weight * joint_ends
            replaced_near[key] += weight * np.outer(first, joint_ends.sum(axis=0))
            replaced_both[key] += weight * np.outer(first, last)
    joint /= total
    replaced_near /= total
    replaced_both /= total
    eta = eta_mass / total
    joint_xz = joint.sum(axis=(1, 2))
    full_d, _ = information(joint_xz)
    residual_d, residual_i = information(joint.sum(axis=2).reshape(-1, 4, 4))
    wall_d, _ = information(joint.sum(axis=(3, 4)))
    wall_zero_d, _ = information(joint_xz.reshape(2, 2, 2, 2, 2).sum(axis=(2, 4)))
    tv_near = 0.5 * np.abs(joint - replaced_near).sum()
    tv_both = 0.5 * np.abs(joint - replaced_both).sum()
    assert tv_near <= eta + 1e-14
    assert tv_both <= 2 * eta + 1e-14
    assert residual_d <= 2 * tv_near + 1e-14
    assert wall_zero_d <= full_d + 1e-14
    assert np.sqrt(full_d) <= np.sqrt(wall_d) + 4 * np.sqrt(eta)
    assert np.max(np.abs(joint.sum(axis=3) - replaced_near.sum(axis=3))) < 1e-14
    both_walls = joint.sum(axis=(0, 3, 4))
    wall_prefix_costs(both_walls, 2*radius+1)
    whole_wall_d, _ = information(both_walls[None, :, :])
    product_kernel_d, _ = information(replaced_both.sum(axis=(0, 1, 2))[None, :, :])
    whole_slice_d, _ = information(joint.sum(axis=(0, 1, 2))[None, :, :])
    assert product_kernel_d <= whole_wall_d + 1e-14
    assert np.sqrt(whole_slice_d) <= np.sqrt(whole_wall_d) + (1+np.sqrt(2))*np.sqrt(tv_both)
    return full_d, wall_d, residual_d, residual_i, tv_near, tv_both, eta


if __name__ == "__main__":
    test_trace_words()
    check_parity_walls()
    check_strong_coupling_walls()
    print("SU(2) trace and handedness checks passed")
    faces = 6 * 6**3 * 8
    for beta_text, round_up in (("2.299188", ("0.00006203", "0.000000002056")),
                                ("10",       ("0.00007130", "0.000000006231"))):
        beta = float(beta_text)
        for goal, printed_bound in zip((1e-4, 1e-8), round_up):
            maximum = ceil(2 * beta)
            while angular_error(beta, faces, maximum) > goal:
                maximum += 1
            rational = certified_angular_error(beta_text, faces, maximum)
            assert rational < Fraction(printed_bound)
            print(f"beta={beta:g} faces={faces} target={goal:g} L={maximum} "
                  f"certified_upper={printed_bound}")
    print("h H2_full H2_wall H2_residual KL_residual TV_near TV_both E_pinned_max")
    for h in (1, 2):
        print(h, *(f"{x:.9g}" for x in check_two_state_law(h)))
