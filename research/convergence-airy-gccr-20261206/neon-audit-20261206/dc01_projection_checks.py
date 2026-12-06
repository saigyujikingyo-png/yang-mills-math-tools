#!/usr/bin/env python3
"""Exact rational checks for DC01-PROJECTION-REPAIR.md.

Run with Python's standard library only:
    python -I -B dc01_projection_checks.py > DC01-PROJECTION-CHECKS.json

The transfer example is an algebraic countermodel, not a Wilson gauge model.
Finite-power checks corroborate, but do not replace, the all-power proof
recorded in the JSON: coordinatewise ordering of the sorted positive spectra.
All matrix and spectral checks use fractions.Fraction. Only quantities whose
keys end in '_float' use floating-point arithmetic.
"""

from fractions import Fraction as Q
import json
from math import expm1, log, sqrt


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def identity(n):
    return tuple(tuple(Q(i == j) for j in range(n)) for i in range(n))


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(ar, br))
                 for ar, br in zip(a, b))


def scale(s, a):
    return tuple(tuple(s * x for x in row) for row in a)


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    bt = transpose(b)
    return tuple(tuple(sum((x * y for x, y in zip(ar, bc)), Q(0))
                       for bc in bt) for ar in a)


def matvec(a, v):
    return tuple(sum((x * y for x, y in zip(row, v)), Q(0)) for row in a)


def dot(v, w):
    return sum((x * y for x, y in zip(v, w)), Q(0))


def power(a, n):
    out = identity(len(a))
    while n:
        if n & 1:
            out = multiply(out, a)
        a = multiply(a, a)
        n >>= 1
    return out


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Q(0))


def block_transfer(a, b):
    return tuple(tuple(a[i][j] if (r < 2) == (s < 2) else b[i][j]
                       for s, j in enumerate((0, 1, 0, 1)))
                 for r, i in enumerate((0, 1, 0, 1)))


def exact_matrix(a):
    return [[str(x) for x in row] for row in a]


def exact_list(xs):
    return [str(x) for x in xs]


def sector_spectrum(a, b, parity):
    block = add(a, scale(Q(parity), b))
    require(block[0][0] == block[1][1], "equal block diagonal entries")
    require(block[0][1] == block[1][0], "symmetric parity block")
    return block, (block[0][0] + block[0][1],
                   block[0][0] - block[0][1])


def construct_example():
    a0 = ((Q(21, 40), Q(3, 8)), (Q(3, 8), Q(21, 40)))
    b0 = ((Q(1, 40), Q(3, 40)), (Q(3, 40), Q(1, 40)))
    am = ((Q(99, 200), Q(1, 20)), (Q(1, 20), Q(99, 200)))
    bm = ((Q(79, 200), Q(1, 20)), (Q(1, 20), Q(79, 200)))
    c = ((Q(0), Q(0), Q(1), Q(0)),
         (Q(0), Q(0), Q(0), Q(1)),
         (Q(1), Q(0), Q(0), Q(0)),
         (Q(0), Q(1), Q(0), Q(0)))
    i4 = identity(4)
    zero = scale(Q(0), i4)
    pi_plus = scale(Q(1, 2), add(i4, c))
    pi_minus = scale(Q(1, 2), add(i4, scale(Q(-1), c)))
    require(transpose(c) == c and multiply(c, c) == i4,
            "C is a self-adjoint involution")
    require(all(sum(row) == 1 for row in c), "C is a permutation matrix")
    require(multiply(pi_plus, pi_plus) == pi_plus, "Pi_plus idempotent")
    require(multiply(pi_minus, pi_minus) == pi_minus, "Pi_minus idempotent")
    require(multiply(pi_plus, pi_minus) == zero, "projections orthogonal")
    require(add(pi_plus, pi_minus) == i4, "projections sum to identity")

    models = {}
    for name, a, b in (("0", a0, b0), ("m", am, bm)):
        t = block_transfer(a, b)
        require(transpose(t) == t, "transfer symmetric")
        require(all(x > 0 for row in t for x in row),
                "all transfer entries strictly positive")
        require(multiply(t, c) == multiply(c, t), "transfer commutes with C")
        sector_data = {}
        eigenvectors = []
        for parity, label in ((1, "plus"), (-1, "minus")):
            block, eigenvalues = sector_spectrum(a, b, parity)
            require(all(x > 0 for x in eigenvalues),
                    "strictly positive parity-block eigenvalues")
            for sign, eigenvalue in zip((1, -1), eigenvalues):
                v = tuple(Q(x) for x in (1, sign, parity, parity * sign))
                require(matvec(t, v) == tuple(eigenvalue * x for x in v),
                        "explicit transfer eigenvector")
                require(matvec(c, v) == tuple(parity * x for x in v),
                        "explicit center eigenvector")
                require(dot(v, v) == 4, "eigenvector norm squared")
                eigenvectors.append(v)
            sector_data[label] = {"block": block, "eigenvalues": eigenvalues}
        require(all(dot(v, w) == 0 for j, v in enumerate(eigenvectors)
                    for w in eigenvectors[j + 1:]),
                "four eigenvectors are mutually orthogonal and complete")
        models[name] = {"transfer": t, "sectors": sector_data,
                        "eigenvectors": eigenvectors}

    public = {
        "same_hilbert_dimension": 4,
        "center_C_exact": exact_matrix(c),
        "Pi_plus_exact": exact_matrix(pi_plus),
        "Pi_minus_exact": exact_matrix(pi_minus),
        "center_and_projection_checks_passed": True,
        "models": {},
    }
    for name, model in models.items():
        public["models"][name] = {
            "transfer_exact": exact_matrix(model["transfer"]),
            "minimum_matrix_entry_exact": str(min(x for row in model["transfer"]
                                                   for x in row)),
            "symmetric": True,
            "strictly_positive_entries": True,
            "commutes_with_C": True,
            "strictly_positive_definite": True,
            "PSD_certificate": "Complete orthogonal eigenbasis displayed below; all eigenvalues positive.",
            "eigenvectors_exact": [exact_list(v) for v in model["eigenvectors"]],
            "sectors": {
                label: {"block_A_plus_or_minus_B_exact": exact_matrix(data["block"]),
                        "eigenvalues_exact": exact_list(data["eigenvalues"])}
                for label, data in model["sectors"].items()},
        }
    return c, pi_plus, pi_minus, models, public


def partition_data(model, c, pi_plus, pi_minus, n):
    tn = power(model["transfer"], n)
    plus = trace(multiply(pi_plus, tn))
    minus = trace(multiply(pi_minus, tn))
    total = trace(tn)
    center = trace(multiply(c, tn))
    require(plus == sum(x ** n for x in model["sectors"]["plus"]["eigenvalues"]),
            "projected plus trace agrees with explicit eigenvalues")
    require(minus == sum(x ** n for x in model["sectors"]["minus"]["eigenvalues"]),
            "projected minus trace agrees with explicit eigenvalues")
    require(total == plus + minus, "full trace splits into parity sectors")
    require(center == plus - minus, "inserted trace is parity difference")
    require(plus > minus > 0, "positive sector traces and positive center trace")
    return {"plus": plus, "minus": minus, "total": total, "center": center}


def ordering_and_purity_checks(c, pi_plus, pi_minus, models):
    sorted_spectra = {
        name: sorted(model["sectors"]["plus"]["eigenvalues"]
                     + model["sectors"]["minus"]["eigenvalues"], reverse=True)
        for name, model in models.items()}
    require(all(x <= y for x, y in zip(sorted_spectra["m"], sorted_spectra["0"])),
            "coordinatewise sorted full-spectrum order")

    records = {}
    for n in range(1, 33):
        records[n] = {name: partition_data(model, c, pi_plus, pi_minus, n)
                      for name, model in models.items()}
        require(records[n]["m"]["total"] <= records[n]["0"]["total"],
                "whole trace ordering at each checked power")

    counterexamples = []
    for n in (2, 4):
        data0, datam = records[n]["0"], records[n]["m"]
        require(datam["plus"] > data0["plus"], "projected ordering reversed")
        counterexamples.append({
            "circumference_n": n,
            "Z_0_plus_exact": str(data0["plus"]),
            "Z_m_plus_exact": str(datam["plus"]),
            "Z_m_plus_div_Z_0_plus_exact": str(datam["plus"] / data0["plus"]),
            "Z_m_plus_div_Z_0_plus_float": float(datam["plus"] / data0["plus"]),
            "F_m_plus_float": log(float(data0["plus"] / datam["plus"])),
            "Z_0_full_exact": str(data0["total"]),
            "Z_m_full_exact": str(datam["total"]),
            "Z_m_full_div_Z_0_full_exact": str(datam["total"] / data0["total"]),
            "whole_ordering_holds": True,
            "same_parity_ordering_fails": True,
        })

    purity_records = {}
    for name in models:
        d, d2 = records[2][name], records[4][name]
        r = d["minus"] / d["plus"]
        r2 = d2["minus"] / d2["plus"]
        up = d2["plus"] / d["plus"] ** 2
        um = d2["minus"] / d["minus"] ** 2
        u = d2["total"] / d["total"] ** 2
        require(u == (up + r ** 2 * um) / (1 + r) ** 2,
                "exact parity-mixture purity formula")
        require(u == up * (1 + r2) / (1 + r) ** 2,
                "exact full-to-projected correction")
        require(r2 == r ** 2 * um / up, "R(2t) consistency")
        require(u <= (1 + r ** 2) / (1 + r) ** 2,
                "binary sector-mixing purity upper bound")
        purity_records[name] = {
            "t": 2,
            "R_t_exact": str(r), "R_2t_exact": str(r2),
            "u_plus_exact": str(up), "u_minus_exact": str(um),
            "u_full_exact": str(u),
            "three_exact_purity_identities_passed": True,
        }

    return {
        "sorted_full_spectra_exact": {name: exact_list(s)
                                       for name, s in sorted_spectra.items()},
        "coordinatewise_sorted_spectrum_order_verified": True,
        "all_powers_analytic_proof": {
            "whole_trace": "All eigenvalues are positive. Sorted lambda_m[i] <= lambda_0[i] implies lambda_m[i]^n <= lambda_0[i]^n term by term for every real n>0; summing proves Tr(T_m^n)<=Tr(T_0^n).",
            "center_trace_0": "For every integer n>=1, (4/5)^n+(1/5)^n<=4/5+1/5=1. Thus Tr(C T_0^n)=1+(1/10)^n-(4/5)^n-(1/5)^n >= (1/10)^n>0.",
            "center_trace_m": "For every real n>0, (99/100)^n>(1/10)^n and (79/100)^n>(1/10)^n. Adding proves Tr(C T_m^n)>0.",
        },
        "finite_powers_exact_checks": {
            "integer_n_min": 1, "integer_n_max": 32,
            "all_whole_trace_order_checks_passed": True,
            "all_matrix_trace_equals_spectral_trace_checks_passed": True,
            "all_center_inserted_trace_positivity_checks_passed": True,
            "finite_checks_are_not_the_all_power_proof": True,
        },
        "even_circumference_counterexamples": counterexamples,
        "exact_purity_correction_checks": purity_records,
    }


def negative_correction_example():
    zp = Q(1) + 99 * Q(1, 10)
    zptwo = Q(1) + 99 * Q(1, 10) ** 2
    zm = Q(9, 10)
    zmtwo = zm ** 2
    up = zptwo / zp ** 2
    u = (zptwo + zmtwo) / (zp + zm) ** 2
    require(u > up, "full psi can be below projected psi")
    return {
        "plus_spectrum": [{"eigenvalue_exact": "1", "multiplicity": 1},
                          {"eigenvalue_exact": "1/10", "multiplicity": 99}],
        "minus_spectrum": [{"eigenvalue_exact": "9/10", "multiplicity": 1}],
        "t": 1,
        "u_plus_exact": str(up), "u_full_exact": str(u),
        "u_full_greater_than_u_plus": True,
        "psi_full_minus_psi_plus_is_negative": True,
        "all_integer_powers_center_trace_proof": "1+99*(1/10)^n-(9/10)^n>0 since 1>(9/10)^n for n>=1.",
    }


def threshold_diagnostic():
    epsilon = Q(1, 4097)
    x = expm1(float(epsilon))
    r = x / (1 + sqrt(1 - x * x))
    return {
        "epsilon_exact": str(epsilon),
        "necessary_R_upper_formula": "(exp(epsilon)-1)/(1+sqrt(1-(exp(epsilon)-1)^2))",
        "necessary_R_upper_float": r,
        "necessary_tDelta_in_shifted_two_tower_model_float": -log(r),
        "interval_certificate": False,
        "Wilson_splitting_computed": False,
    }


def main():
    c, pp, pm, models, public = construct_example()
    report = {
        "artifact": "DC01-PROJECTION-CHECKS",
        "arithmetic": "fractions.Fraction for every matrix, trace, ordering and purity identity",
        "countermodel_scope": "Abstract commuting positive transfers; not a Wilson gauge-theory counterexample.",
        "construction": public,
        "ordering": ordering_and_purity_checks(c, pp, pm, models),
        "negative_full_to_projected_correction": negative_correction_example(),
        "threshold_float_diagnostic": threshold_diagnostic(),
        "all_exact_checks_passed": True,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
