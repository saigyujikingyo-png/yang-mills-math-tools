#!/usr/bin/env python3
"""Exact finite controls for the Fisher and divergence review."""

from fractions import Fraction as F
import itertools
import json
from pathlib import Path


def matrix(rows):
    return [[F(value) for value in row] for row in rows]


def identity(size):
    return matrix([[int(i == j) for j in range(size)] for i in range(size)])


def transpose(value):
    return [list(row) for row in zip(*value)]


def scale(factor, value):
    return [[factor * entry for entry in row] for row in value]


def add(left, right):
    return [[a + b for a, b in zip(left_row, right_row)]
            for left_row, right_row in zip(left, right)]


def sub(left, right):
    return add(left, scale(-1, right))


def mul(left, right):
    columns = transpose(right)
    return [[sum(a * b for a, b in zip(row, col)) for col in columns]
            for row in left]


def inverse(value):
    size = len(value)
    table = [row[:] + unit[:] for row, unit in zip(value, identity(size))]
    for j in range(size):
        i = next(i for i in range(j, size) if table[i][j])
        table[i], table[j] = table[j], table[i]
        table[j] = [entry / table[j][j] for entry in table[j]]
        for i in range(size):
            if i != j:
                table[i] = [a - table[i][j] * b for a, b in zip(table[i], table[j])]
    return [row[size:] for row in table]


def determinant(value):
    if len(value) == 1:
        return value[0][0]
    return sum((-1)**j * value[0][j] * determinant(
        [row[:j] + row[j + 1:] for row in value[1:]]) for j in range(len(value)))


def positive_semidefinite(value):
    if value != transpose(value):
        return False
    indices = range(len(value))
    return all(determinant([[value[i][j] for j in selected] for i in selected]) >= 0
               for size in range(1, len(value) + 1)
               for selected in itertools.combinations(indices, size))


def schur_and_galerkin():
    b = 4
    mass = 2
    q = matrix([[mass, 0, 0], [0, 3, 0], [0, 0, 5]])
    d = matrix([[1, F(1, 3), 0], [0, 1, F(1, 4)]])
    dt = transpose(d)
    basis = matrix([[1, 0], [0, 1], [0, 0]])
    bt = transpose(basis)
    b_beta = mul(mul(d, inverse(q)), dt)
    assert positive_semidefinite(sub(identity(2), b_beta))
    k = add(q, scale(b - 1, mul(dt, d)))
    response = mul(bt, dt)
    trial = mul(mul(basis, inverse(mul(mul(bt, k), basis))), response)
    galerkin = mul(d, trial)
    assert positive_semidefinite(galerkin)
    residual = sub(dt, mul(k, trial))
    exact = mul(mul(d, inverse(k)), dt)
    error = sub(exact, galerkin)
    assert error == mul(mul(transpose(residual), inverse(k)), residual)
    error_upper = scale(F(1, mass), mul(transpose(residual), residual))
    assert positive_semidefinite(error)
    assert positive_semidefinite(sub(error_upper, error))
    schur = mul(b_beta, inverse(add(identity(2), scale(b - 1, b_beta))))
    assert schur == exact
    return {"b": b, "b_beta": b_beta, "galerkin_over_b": galerkin,
            "exact_over_b": exact, "residual_gram_error_bound_over_b": error_upper}


def ridge_schur():
    gamma = matrix([[2, 1, 0], [1, 3, 0], [0, 0, 4]])
    gauge = matrix([[1, 0], [0, 0], [0, 0]])
    columns = matrix([[0, 0], [1, 0], [0, 1]])
    gt = transpose(gauge)
    epsilon = F(1, 2)
    rhs = mul(mul(gt, gamma), columns)
    block = mul(mul(gt, gamma), gauge)
    assert determinant(block) == 0
    ridge = inverse(add(block, scale(epsilon, identity(2))))
    control = mul(gauge, mul(ridge, rhs))
    original = mul(mul(transpose(columns), gamma), columns)
    adjusted = sub(columns, control)
    adjusted_gram = mul(mul(transpose(adjusted), gamma), adjusted)
    decrease = mul(mul(transpose(rhs), add(ridge, scale(epsilon, mul(ridge, ridge)))), rhs)
    inverse_on_range = matrix([[F(1, 2), 0], [0, 0]])
    optimal = sub(original, mul(mul(transpose(rhs), inverse_on_range), rhs))
    assert decrease == sub(original, adjusted_gram)
    assert positive_semidefinite(decrease)
    assert positive_semidefinite(sub(adjusted_gram, optimal))
    assert adjusted_gram[0][0] == F(63, 25)
    assert optimal[0][0] == F(5, 2)
    return {"gauge_block": block, "original": original, "ridge": adjusted_gram,
            "schur_limit": optimal, "ridge_decrease": decrease}


def quaternion_mul(x, y):
    a, b, c, d = x
    w, i, j, k = y
    return (a*w-b*i-c*j-d*k, a*i+b*w+c*k-d*j,
            a*j-b*k+c*w+d*i, a*k+b*j-c*i+d*w)


def conjugate(x):
    return (x[0], *(-entry for entry in x[1:]))


def rotate(g, x):
    return quaternion_mul(quaternion_mul(g, x), conjugate(g))


def commutator(x, y):
    return tuple(a - b for a, b in zip(quaternion_mul(x, y), quaternion_mul(y, x)))


def pure_electric_control():
    x = (F(3, 5), F(4, 5), 0, 0)
    y = (F(5, 13), 0, F(12, 13), 0)
    g = (F(3, 5), 0, 0, F(4, 5))
    eta = (0, *x[1:])
    z = commutator(eta, y)
    gx, gy = rotate(g, x), rotate(g, y)
    g_eta = (0, *gx[1:])
    assert commutator(eta, x) == (0, 0, 0, 0)
    assert z != (0, 0, 0, 0)
    assert rotate(g, z) == commutator(g_eta, gy)
    axis = (0, 1, 0, 0)
    collinear_y = (F(5, 13), F(12, 13), 0, 0)
    assert commutator(axis, x) == commutator(axis, collinear_y) == (0, 0, 0, 0)
    haar_tangent_coordinate_second_moment = F(1, 4)
    imaginary_energy = 3 * haar_tangent_coordinate_second_moment
    z_energy = 4 * (imaginary_energy**2 - 3 * haar_tangent_coordinate_second_moment**2)
    y_energy = 9 * haar_tangent_coordinate_second_moment
    assert z_energy == F(3, 2) and y_energy == F(9, 4)
    return {"z_at_rational_point": z, "haar_z_energy": z_energy,
            "g_score_gram": y_energy, "original_gamma_coefficient": 2 * (imaginary_energy + z_energy),
            "adjusted_gamma_coefficient": 2 * imaginary_energy}


def one_arm_ward_and_fixed_step():
    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    def orbit_edge(eta_s, point, eta_t):
        return tuple(a - b for a, b in zip(quaternion_mul(eta_s, point),
                                           quaternion_mul(point, eta_t)))

    x = (F(3, 5), F(4, 5), 0, 0)
    y = (F(5, 13), 0, F(12, 13), 0)
    eta_s = (0, 0, 1, 0)
    eta_t = (0, 0, 0, 1)
    assert dot(x, orbit_edge(eta_s, y, eta_t)) == -dot(orbit_edge(eta_s, x, eta_t), y)
    assert dot(x, orbit_edge(eta_s, y, eta_t)) != 0

    # Finite rational Gram with a degenerate gauge block.
    beta = F(2, 3)
    t = 1 / (12 * beta)
    block = matrix([[2, 0], [0, 0]])
    q = matrix([[1, F(3, 2)], [0, 0]])
    estimated_q = matrix([[1, 1], [F(1, 6), F(1, 4)]])
    assert positive_semidefinite(sub(scale(12 * beta, identity(2)), block))
    exact_drop = sub(scale(4 * t, mul(transpose(q), q)),
                     scale(2 * t*t, mul(mul(transpose(q), block), q)))
    guaranteed_drop = scale(2 * t, mul(transpose(q), q))
    assert positive_semidefinite(sub(exact_drop, guaranteed_drop))
    mix = mul(transpose(q), estimated_q)
    estimated_drop = sub(scale(2 * t, add(mix, transpose(mix))),
                         scale(2 * t*t, mul(mul(transpose(estimated_q), block), estimated_q)))
    error = sub(q, estimated_q)
    estimate_bound = scale(2 * t, sub(mul(transpose(q), q), mul(transpose(error), error)))
    assert positive_semidefinite(sub(estimated_drop, estimate_bound))
    return {"ward_edge_pairing": dot(x, orbit_edge(eta_s, y, eta_t)),
            "fixed_step": t, "exact_covariance_cost_drop": exact_drop,
            "certified_cost_drop": guaranteed_drop,
            "approximate_control_cost_drop": estimated_drop,
            "approximate_control_certified_drop": estimate_bound}


def small_coupling():
    # For beta <= 1/(96 |S|), exp(12 beta |S|) <= 1/(1-1/8).
    exponent_cap = F(1, 8)
    density_upper = 1 / (1 - exponent_cap)
    delta = density_upper - 1
    assert 24 * delta**2 < 1
    step = 1 / (24 * density_upper)
    assert step == F(7, 192)
    lower_complete_cost_decrease_per_beta_sq_field_energy = step / 2
    return {"beta_times_number_of_links_cap": F(1, 96), "density_upper": density_upper,
            "fixed_control_step": step,
            "complete_cost_decrease_per_beta_sq_field_energy":
                lower_complete_cost_decrease_per_beta_sq_field_energy}


def jensen_and_two_moment():
    b = 3
    spectrum = [F(1, 4), F(3, 4)]
    weight = F(1, 2)
    mean = weight * sum(spectrum)
    second = weight * sum(x*x for x in spectrum)
    h = lambda x: b * x / (1 + (b - 1) * x)
    exact = weight * sum(h(x) for x in spectrum)
    wrong_compression = h(mean)
    lower = b * mean * mean / (mean + (b - 1) * second)
    assert wrong_compression == F(3, 4)
    assert exact == F(7, 10)
    assert wrong_compression > exact >= lower == F(2, 3)
    return {"wrong_jensen_direction": wrong_compression, "true_compressed_filter": exact,
            "two_moment_lower_bound": lower}


def approximate_right_inverse():
    d = scale(F(1, 2), matrix([[1, F(1, 3), 0], [0, 1, F(1, 4)]]))
    trial = scale(2, matrix([[1, 0], [0, 1], [F(1, 2), 0]]))
    error = sub(identity(2), mul(d, trial))
    eta = F(3, 8)
    cost_sq = F(9)
    assert positive_semidefinite(sub(scale(eta**2, identity(2)), mul(transpose(error), error)))
    assert positive_semidefinite(sub(scale(cost_sq, identity(2)), mul(transpose(trial), trial)))
    lower = (1 - eta)**2 / cost_sq
    assert positive_semidefinite(sub(mul(d, transpose(d)), scale(lower, identity(2))))
    assert mul(d, mul(trial, inverse(mul(d, trial)))) == identity(2)
    return {"residual": error, "eta": eta, "cost_squared": cost_sq, "inf_sup_lower": lower}


def main():
    result = {
        "scope": "Exact algebra, pure electric control and Wilson proof constants. No chain sampling.",
        "schur_and_galerkin": schur_and_galerkin(),
        "ridge_schur": ridge_schur(),
        "pure_electric_control": pure_electric_control(),
        "one_arm_ward_and_fixed_step": one_arm_ward_and_fixed_step(),
        "small_coupling": small_coupling(),
        "compression_counterexample": jensen_and_two_moment(),
        "approximate_right_inverse": approximate_right_inverse(),
    }
    path = Path(__file__).with_name("results.json")
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2, default=str) + "\n")


if __name__ == "__main__":
    main()
