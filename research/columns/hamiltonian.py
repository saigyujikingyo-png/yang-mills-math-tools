"""Continuous-time Wilson limit and a finite-space Rayleigh--Schrödinger check."""

from fractions import Fraction as Q
from math import log

from columns.certificate import universal_block


def temporal_witness(step, inertia, magnetic):
    """Finite-step witnesses for beta_t = inertia/step, beta_s = magnetic*step."""
    step, inertia, magnetic = map(Q, (step, inertia, magnetic))
    if step <= 0 or inertia <= 0 or magnetic < 0:
        raise ValueError("Expected positive step and inertia, and nonnegative magnetic coupling.")
    block = universal_block(inertia / step)
    admissible = magnetic * step <= Q(1, 100 * block)
    return block, Q(1, 2 * block) / step, admissible


def magnetic_curvatures():
    """Quadratic energy coefficients, with inertia set to one and perturbation -sum P."""
    electric_loop = Q(6)
    # A magnetic insertion on the vacuum has norm squared 1/4 and makes a loop.
    vacuum_per_face = -Q(1, 4) / electric_loop
    via_vacuum = Q(1, 4) / electric_loop
    via_adjoint_loop = Q(1, 4) / (electric_loop - 16)
    # Six fundamental edges outside the common edge contribute energy 9.
    # The common edge carries spin zero or spin one with energy 0 or 4.
    via_two_adjacent = Q(1, 16) / (electric_loop - 9) + Q(3, 16) / (electric_loop - 13)
    via_two_disjoint = Q(1, 4) / (electric_loop - 12)
    if via_two_disjoint != vacuum_per_face:
        raise ArithmeticError("The disconnected contribution must cancel.")
    diagonal = via_vacuum + via_adjoint_loop - vacuum_per_face + 12 * (
        via_two_adjacent - vacuum_per_face
    )
    hopping = via_vacuum + via_two_adjacent
    return diagonal, hopping, diagonal + 12 * hopping


if __name__ == "__main__":
    print("epsilon,b,bare-corridor-verified,kappa/epsilon")
    for n in (8, 16, 32, 64, 128, 256):
        step = Q(1, n)
        b, rate, ok = temporal_witness(step, 1, Q(1, 1000))
        print(f"{step},{b},{ok},{float(rate):.10f}")
    print("limiting_lower_rate", 3 / (4 * log(32)))
    print("H2_diagonal,H2_neighbour,H2_cubic_scalar", *magnetic_curvatures())
