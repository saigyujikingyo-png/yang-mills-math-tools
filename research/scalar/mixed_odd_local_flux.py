"""Exact flux across the signed-kernel zero set under a one-link proposal."""
from fractions import Fraction
import math

import numpy as np

from .mixed_odd_replica import arm, powers, z2_wilson


def crossing_flux(kernel, signed, end_weight, permutation):
    # Pair the two proposals once, then count each accepted transition direction.
    states = np.arange(len(kernel))
    np.testing.assert_array_equal(permutation[permutation], states)
    total = 0
    for z in states:
        source = signed[:, z]
        left = states[(states<permutation) & (source*source[permutation]<0)]
        if not len(left):
            continue
        right = permutation[left]
        mass = kernel[:, left]*np.abs(source[left])
        moved = kernel[:, right]*np.abs(source[right])
        local = 2*np.minimum(mass, moved).sum(axis=1)
        total += int(local @ end_weight[:, z])
    return total


def main():
    transfer, translations, _ = z2_wilson()
    half = 4
    blocks = powers(transfer, half)
    states = np.arange(len(transfer))
    for b in (1, 2, 3):
        k = 1
        signed = arm(blocks[b], translations, 1)[1]
        incoming = blocks[k] @ np.abs(signed)
        advanced = np.abs(blocks[k] @ signed)
        middle = blocks[2*(half-b-k)]
        end_weight = middle @ incoming
        denominator = int(np.sum(incoming*end_weight))
        envelope_loss = 1-Fraction(int(np.sum(advanced*(middle @ advanced))), denominator)
        twice_error = Fraction(int(np.sum((incoming-advanced)*end_weight)), denominator)
        vertical, horizontal = [Fraction(crossing_flux(blocks[k], signed, end_weight, states^mask),
                                           denominator) for mask in (1, 2)]
        assert 0 < vertical <= twice_error <= envelope_loss <= 2*twice_error
        assert 0 <= horizontal <= twice_error
        print(f"b={b}->{b+1}: vertical edge {float(vertical):.9f}, "
              f"horizontal edge {float(horizontal):.9f}, "
              f"twice optimal endpoint error {float(twice_error):.9f}, "
              f"two-arm loss {float(envelope_loss):.9f}")
    from scipy.integrate import quad
    def phi(x):
        return math.exp(-x*x/2)/math.sqrt(2*math.pi)
    for angle in (.5, .1, .02):
        direct = quad(lambda x: min(-x*phi(x), (x+angle)*phi(x+angle)),
                      -angle, 0, points=[-angle/2])[0]/(2*phi(0))
        exact = -math.expm1(-angle**2/8)
        assert abs(direct-exact) < 2e-14
        print(f"Gaussian step {angle:g}: crossing {exact:.9f}, "
              f"crossing/step^2 {exact/angle**2:.9f}")


if __name__ == "__main__":
    main()
