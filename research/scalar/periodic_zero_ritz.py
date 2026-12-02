"""Exact three-vector Rayleigh–Ritz certificate for the SU(2) zero-mode Hamiltonian.

H_Q = -Delta/2 + 2 sum_{i<j} |X_i x X_j|^2 on R^9. The trial space
is invariant under simultaneous color rotations, axis reversals and permutations.
ritz_upper_bounds() returns Fraction upper bounds on the first two sector energies.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import prod

import sympy as sp
from sympy.polys.rings import ring


@cache
def monomial_mean(powers):
    """Wick expectation for nine independent real N(0, 1/4) variables."""
    if any(power % 2 for power in powers):
        return sp.QQ.zero
    numerator = prod(prod(range(1, power, 2)) for power in powers)
    return sp.QQ(numerator, 4**(sum(powers)//2))


def wick_mean(poly):
    return sum((coefficient * monomial_mean(powers)
                for powers, coefficient in poly.items()), sp.QQ.zero)


@cache
def wick_forms():
    """Compute Gram and energy matrices from Gaussian moments and both energy forms."""
    algebra, *x = ring(",".join(f"x{i}" for i in range(9)), sp.QQ)
    rows = [x[3*i:3*i+3] for i in range(3)]
    radius_squared = sum((u*u for u in x), algebra.zero)
    potential = algebra.zero
    for first, second in combinations(rows, 2):
        for a, b in combinations(range(3), 2):
            potential += 2*(first[a]*second[b] - first[b]*second[a])**2

    # psi is proportional to exp(-r^2). H_Q psi / psi = 9 - 2r^2 + V.
    effective_potential = 9 - 2*radius_squared + potential
    residual = effective_potential - sp.QQ(27, 4)
    radial = radius_squared - sp.QQ(9, 4)
    trials = (algebra.one, residual, radial)
    gradients = [[p.diff(u) for u in x] for p in trials]
    physical_gradients = [[dp - 2*u*p for dp, u in zip(grad, x)]
                          for p, grad in zip(trials, gradients)]
    gram = sp.zeros(3)
    energy = sp.zeros(3)
    for i, p in enumerate(trials):
        for j in range(i, len(trials)):
            q = trials[j]
            pq = p*q
            grad_term = sum((dp*dq for dp,dq in zip(gradients[i], gradients[j])),
                            algebra.zero)
            transformed = wick_mean(effective_potential*pq + sp.QQ(1, 2)*grad_term)
            kinetic = sum((dp*dq for dp,dq in zip(physical_gradients[i], physical_gradients[j])),
                          algebra.zero)
            direct = wick_mean(potential*pq + sp.QQ(1, 2)*kinetic)
            if transformed != direct:
                raise ArithmeticError("The raw and ground-state-transformed energy forms disagree.")
            gram[i,j] = gram[j,i] = wick_mean(pq)
            energy[i,j] = energy[j,i] = direct
    return gram.as_immutable(), energy.as_immutable()


@cache
def ritz_brackets():
    """Isolate all three generalized Ritz eigenvalues by exact determinant signs."""
    gram, energy = wick_forms()
    rational = sp.Rational
    expected_gram = sp.diag(1, rational(27,16), rational(9,8))
    expected_energy = sp.Matrix([
        [rational(27,4),  rational(27,16),   0],
        [rational(27,16), rational(1845,64), rational(27,8)],
        [0,               rational(27,8),    rational(423,32)],
    ])
    if gram != expected_gram or energy != expected_energy:
        raise ArithmeticError("The computed Wick matrices do not match the certificate.")

    value = sp.symbols("E")
    polynomial = sp.Poly(-96*value**3 + 3416*value**2 - 37216*value + 124281,
                         value, domain=sp.QQ)
    determinant = sp.Poly((energy - value*gram).det(), value)
    if determinant != polynomial.mul_ground(rational(81,4096)):
        raise ArithmeticError("Unexpected generalized characteristic polynomial.")

    # Three disjoint sign-changing intervals exhaust the roots of a cubic.
    scale = 10**9
    lower_numerators = (6_569_624_654, 10_847_437_443, 18_166_271_234)
    expected_signs = ((1,-1), (-1,1), (1,-1))
    intervals = []
    for numerator, signs in zip(lower_numerators, expected_signs):
        lower = Fraction(numerator, scale)
        upper = Fraction(numerator + 1, scale)
        actual = tuple(sp.sign(polynomial.eval(rational(endpoint.numerator,
                                                        endpoint.denominator)))
                       for endpoint in (lower, upper))
        if actual != signs:
            raise ArithmeticError("An advertised interval does not isolate a sign change.")
        intervals.append((lower, upper))
    return tuple(intervals)


def ritz_upper_bounds():
    """Certified upper bounds on E_0(H_Q) and E_1(H_Q) in the stated symmetry sector."""
    first, second, _ = ritz_brackets()
    return first[1], second[1]


if __name__ == "__main__":
    print("Gram, H =", *wick_forms(), sep="\n")
    for index, (lower, upper) in enumerate(ritz_brackets()):
        print(f"Ritz {index}: ({float(lower):.9f}, {float(upper):.9f})")
    upper0, upper1 = ritz_upper_bounds()
    print(f"sector bounds: E0 < {upper0}, E1 < {upper1}")
