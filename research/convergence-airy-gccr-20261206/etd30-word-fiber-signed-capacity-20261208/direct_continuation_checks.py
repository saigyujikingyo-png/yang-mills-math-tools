#!/usr/bin/env python3
"""DS4/DS5: exact rational finite certificate and floating diagnostics.

The rational enclosures are a certificate for the explicitly stated toy
channel. They do not certify any interacting Wilson moments. Smooth Haar
slow-mode lower bounds use proved analytic inequalities plus exact fractions.
"""

from datetime import datetime, timezone
from fractions import Fraction as F
import argparse
import itertools
import json
import math
from pathlib import Path
import platform
import sys

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import roots_legendre


SEED = 20261209
TOL = 3.e-10


def require(x, message):
    if not bool(x):
        raise AssertionError(message)


def norm(a):
    return float(np.linalg.svd(a, compute_uv=False)[0])


def transpose(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def add(a, b, sign=1):
    return [[x+sign*y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def scale(a, s):
    return [[s*x for x in row] for row in a]


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def infinity_norm(a):
    return max(sum((abs(x) for x in row), F(0)) for row in a)


def sqrt_up(x, denominator=10**12):
    require(x >= 0, "negative exact square root input")
    candidate = math.isqrt(x.numerator*denominator**2 // x.denominator)
    if F(candidate**2, denominator**2) < x:
        candidate += 1
    answer = F(candidate, denominator)
    require(answer*answer >= x, "outward square root failed")
    return answer


def rational_norm_upper(a):
    gram = multiply(transpose(a), a)
    frobenius_squared = sum((gram[i][i] for i in range(len(gram))), F(0))
    return sqrt_up(min(infinity_norm(gram), frobenius_squared))


def gershgorin_upper(a):
    return max(a[i][i]+sum((abs(a[i][j]) for j in range(len(a)) if j != i), F(0))
               for i in range(len(a)))


def rounded_up_fraction(x, denominator=10**9):
    k = (x.numerator*denominator+x.denominator-1)//x.denominator
    return F(k, denominator)


def check_exact_uncertain_nonorthogonal_certificate():
    alpha = F(99, 100)
    raw = [[F(0), alpha], [F(0), F(0)]]
    q = [[(1-alpha)/2, alpha+(1-alpha)/2],
         [alpha+(1-alpha)/2, (1-alpha)/2]]
    require(all(q[i][j] > abs(raw[i][j]) for i in range(2) for j in range(2)),
            "strictly positive lifted law not established")
    require(multiply(raw, raw) == [[F(0), F(0)], [F(0), F(0)]],
            "nonnormal exact two-step zero")
    # Under pi=(1/2,1/2), H has exactly orthonormal function columns.
    hadamard = [[F(1), F(1)], [F(1), F(-1)]]
    bs = [[[F(1), F(2+i)], [F(0), F(1)]] for i in range(3)]
    frames = [multiply(hadamard, b) for b in bs]
    preconditioners, normalized_grams, deltas, b_bounds = [], [], [], []
    for i, b in enumerate(bs):
        inverse_b = [[F(1), -b[0][1]], [F(0), F(1)]]
        perturb = [[F(1), F(i+1, 10**6)], [F(0), F(1)]]
        w = multiply(inverse_b, perturb)
        g = scale(multiply(transpose(frames[i]), frames[i]), F(1, 2))
        h = multiply(multiply(transpose(w), g), w)
        delta = infinity_norm(add(h, identity(2), -1))
        require(delta < 1, "true Gram positivity enclosure failed")
        b_bound = sqrt_up(1/(1-delta))
        preconditioners.append(w)
        normalized_grams.append(h)
        deltas.append(delta)
        b_bounds.append(b_bound)
    ahats, rhos = [], []
    records = []
    for i in range(2):
        image = multiply(raw, frames[i+1])
        m = scale(multiply(transpose(frames[i]), image), F(1, 2))
        c = scale(multiply(transpose(image), image), F(1, 2))
        mt = multiply(multiply(transpose(preconditioners[i]), m),
                      preconditioners[i+1])
        ct = multiply(multiply(transpose(preconditioners[i+1]), c),
                      preconditioners[i+1])
        em = [[F(1, 10**8), F(0)], [F(0), F(0)]]
        ec = [[F(1, 10**8), F(0)], [F(0), F(-1, 10**8)]]
        ahat, chat = add(mt, em), add(ct, ec)
        u, v = rational_norm_upper(em), rational_norm_upper(ec)
        an, cn = rational_norm_upper(ahat), rational_norm_upper(chat)
        bb = b_bounds[i]*b_bounds[i+1]
        e = (bb-1)*an+bb*u
        ce = (b_bounds[i+1]**2-1)*cn+b_bounds[i+1]**2*v
        dhat = add(chat, multiply(transpose(ahat), ahat), -1)
        d_error = ce+2*an*e+e*e
        leakage_squared_upper = gershgorin_upper(dhat)+d_error
        require(leakage_squared_upper >= 0, "inconsistent leakage enclosure")
        epsilon = sqrt_up(leakage_squared_upper)
        rho = sqrt_up(epsilon*epsilon+e*e)
        ahats.append(ahat)
        rhos.append(rho)
        records.append({
            "preconditioned_cross_error_upper": str(rounded_up_fraction(e)),
            "full_leakage_upper": str(rounded_up_fraction(epsilon)),
            "whole_defect_upper": str(rounded_up_fraction(rho)),
        })
    whole_product_upper = rational_norm_upper(multiply(ahats[0], ahats[1]))
    suffix_upper = rational_norm_upper(ahats[1])
    certificate = whole_product_upper+rhos[0]*suffix_upper+rhos[1]
    displayed_certificate = rounded_up_fraction(certificate)
    require(displayed_certificate < F(1, 20),
            "uncertain finite certificate not meaningfully contracting")
    scalar_step_bound = alpha*alpha
    require(displayed_certificate < scalar_step_bound,
            "whole matrix certificate did not improve scalar bound")
    # Tiny source coordinates without their actual Gram can manufacture a false norm.
    coordinate_scale = F(1, 10**4)
    naive_cross_norm = alpha*coordinate_scale**2
    require(naive_cross_norm < F(1, 10**7) and alpha > F(9, 10),
            "Gram normalization negative control")
    return {
        "arithmetic": "exact Fraction with integer-certified upward square roots",
        "strict_positive_lifted_channels": 2,
        "true_nonorthogonal_Gram_matrices": 3,
        "delta_enclosures": [str(x) for x in deltas],
        "nonzero_data_uncertainty": "1/100000000 perturbations, norm bounds fully paid",
        "whole_matrix_certificate_upper": str(displayed_certificate),
        "whole_matrix_certificate_upper_decimal": float(displayed_certificate),
        "scalar_single_step_norm_product": str(scalar_step_bound),
        "actual_two_step_operator": "exactly zero",
        "per_step_certificates": records,
        "wrong_Gram_negative_control": {
            "naive_tiny_cross_norm": str(naive_cross_norm),
            "true_normalized_operator_norm": str(alpha),
        },
    }


def invsqrt(a):
    vals, vectors = np.linalg.eigh(a)
    require(vals[0] > 0, "positive definite matrix required")
    return (vectors/np.sqrt(vals)[None, :])@vectors.T


def check_uncertain_sequences(rng):
    worst_e_violation = worst_leakage_violation = worst_sequence_violation = 0.
    worst_orth_error = 0.
    chains = 72
    operators_count = 0
    for case in range(chains):
        r = (2, 3, 5)[case % 3]
        sizes = [int(rng.integers(3, 8)) for _ in range(r+1)]
        pi = rng.uniform(0.05, 1, sizes[0])
        pi /= pi.sum()
        operators = []
        for i in range(r):
            q = rng.uniform(0.01, 1, (sizes[i], sizes[i+1]))
            q /= q.sum(axis=1, keepdims=True)
            next_pi = pi@q
            xi = rng.uniform(-0.98, 0.98, q.shape)
            t = np.sqrt(pi)[:, None]*(q*xi)/np.sqrt(next_pi)[None, :]
            require(norm(t) <= 1+TOL, "actual contraction lost")
            operators.append(t)
            pi = next_pi
            operators_count += 1
        fs, ws, hs, us, bs = [], [], [], [], []
        for n in sizes:
            d = int(rng.integers(1, n+1))
            orth = np.linalg.qr(rng.normal(size=(n, d)))[0]
            triangular = np.diag(np.exp(rng.uniform(-2, 2, d)))
            triangular += np.triu(rng.normal(size=(d, d))*0.1, 1)
            f = orth@triangular
            g = f.T@f
            approximate = invsqrt(g)@(np.eye(d)+rng.normal(size=(d, d))*1.e-5)
            h = approximate.T@g@approximate
            delta = norm(h-np.eye(d))+1.e-12
            require(delta < 1, "preconditioner failed enclosure hypothesis")
            u = f@approximate@invsqrt(h)
            worst_orth_error = max(worst_orth_error, norm(u.T@u-np.eye(d)))
            fs.append(f)
            ws.append(approximate)
            hs.append(h)
            us.append(u)
            bs.append(1/math.sqrt(1-delta))
        ahats, rhos = [], []
        for i, t in enumerate(operators):
            m = fs[i].T@t@fs[i+1]
            c = fs[i+1].T@t.T@t@fs[i+1]
            mt = ws[i].T@m@ws[i+1]
            ct = ws[i+1].T@c@ws[i+1]
            em = rng.normal(size=mt.shape)*1.e-7
            ec0 = rng.normal(size=ct.shape)*1.e-7
            ec = (ec0+ec0.T)/2
            ahat, chat = mt+em, ct+ec
            um, vc = norm(em)+1.e-13, norm(ec)+1.e-13
            e = (bs[i]*bs[i+1]-1)*norm(ahat)+bs[i]*bs[i+1]*um
            ce = (bs[i+1]**2-1)*norm(chat)+bs[i+1]**2*vc
            dhat = chat-ahat.T@ahat
            d_error = ce+2*norm(ahat)*e+e*e
            eps2 = float(np.linalg.eigvalsh(dhat)[-1])+d_error
            require(eps2 >= -TOL, "leakage enclosure negative")
            epsilon = math.sqrt(max(0., eps2))
            a_actual = us[i].T@t@us[i+1]
            actual_residual = t@us[i+1]-us[i]@a_actual
            worst_e_violation = max(worst_e_violation, norm(a_actual-ahat)-e)
            worst_leakage_violation = max(
                worst_leakage_violation, norm(actual_residual)-epsilon)
            require(norm(a_actual-ahat) <= e+TOL, "nonorthogonal cross error bound")
            require(norm(actual_residual) <= epsilon+TOL, "full leakage error bound")
            rho = math.sqrt(epsilon**2+e**2)
            require(norm(t@us[i+1]-us[i]@ahat) <= rho+TOL,
                    "whole one-step defect bound")
            ahats.append(ahat)
            rhos.append(rho)
        suffix = np.eye(ahats[-1].shape[1])
        weighted_errors = 0.
        for i in range(r-1, -1, -1):
            weighted_errors += rhos[i]*norm(suffix)
            suffix = ahats[i]@suffix
        certified = norm(suffix)+weighted_errors
        actual = us[-1]
        for t in reversed(operators):
            actual = t@actual
        worst_sequence_violation = max(worst_sequence_violation, norm(actual)-certified)
        require(norm(actual) <= certified+TOL, "whole suffix sequence certificate")
    return {
        "arithmetic": "float64 diagnostics; no interval claim for these random matrices",
        "consistent_positive_pair_chains": chains,
        "nonorthogonal_uncertain_blocks": operators_count,
        "max_actual_isometry_error": worst_orth_error,
        "max_cross_error_bound_violation": worst_e_violation,
        "max_leakage_bound_violation": worst_leakage_violation,
        "max_sequence_bound_violation": worst_sequence_violation,
    }


def exact_inner(x, y):
    return sum((a*b for a, b in zip(x, y)), F(0))/len(x)


def check_exact_invisible_blocks():
    one = [F(1)]*8
    hidden = [F(1)]*4+[F(-1)]*4
    signs = ([1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1])
    frame = [one]+[[F(x) for x in pattern]+[F(-x) for x in pattern]
                   for pattern in signs]
    for i, f in enumerate(frame):
        require(exact_inner(hidden, f) == 0, "hidden source not orthogonal")
        for j, g in enumerate(frame):
            require(exact_inner(f, g) == F(i == j), "source frame Gram invalid")
    power_equalities = 0
    records = []
    for alpha in (F(999, 1000), F(999999, 1000000)):
        q = [[(1+alpha*hidden[i]*hidden[j])/8 for j in range(8)] for i in range(8)]
        require(all(x > 0 for row in q for x in row), "hidden positive law failed")
        require(all(sum(row, F(0)) == 1 for row in q), "true marginal normalization")
        actual_hidden = [
            sum((q[i][j]*hidden[j] for j in range(8)), F(0)) for i in range(8)
        ]
        require(actual_hidden == [alpha*x for x in hidden], "hidden eigenpair")
        for source in frame:
            v = source
            mean = exact_inner(one, source)
            for n in range(1, 17):
                v = [sum((q[i][j]*v[j] for j in range(8)), F(0))
                     for i in range(8)]
                require(v == [mean]*8, "measured source sees hidden mode")
                power_equalities += 8
        records.append({"odd_norm": str(alpha), "positive_density_floor": str(1-alpha)})
    return {
        "arithmetic": "exact Fraction",
        "law": "continuous SU2 or U1 Haar space split into eight antipodal equal cells",
        "source_dimension_including_constant": len(frame),
        "models": len(records),
        "all_time_source_coordinate_equalities_checked": power_equalities,
        "all_source_Gram_cross_and_squared_image_data_match_complete_mixing": True,
        "records": records,
    }


def angular_tanh_squared(a):
    if a == 0:
        return 0.
    if a <= 40:
        return 2/math.pi*quad(
            lambda phi: math.tanh(a*math.cos(phi))**2,
            0, math.pi/2, epsabs=2.e-13, epsrel=2.e-13, limit=150)[0]
    # The discarded contribution to 1-J is at most 4 exp(-40).
    deficit = 2/(math.pi*a)*quad(
        lambda u: (1/math.cosh(u)**2)/math.sqrt(1-(u/a)**2),
        0, 20., epsabs=1.e-13, epsrel=1.e-13, limit=100)[0]
    return 1-deficit


def smooth_norm_su2(k, n):
    threshold = min(1., (1/k)**(2/n))
    points = [threshold] if 0 < threshold < 1 else None
    value, error = quad(
        lambda t: angular_tanh_squared(k*t**(n/2)),
        0, 1, points=points, epsabs=2.e-10, epsrel=2.e-10, limit=150)
    return value, error


def check_smooth_hidden_modes():
    n, degree = 5, 3
    nodes, weights = roots_legendre(64)
    radial = (nodes+1)/2
    weights = weights/2
    phi = 2*math.pi*(np.arange(2*n*128)+0.25)/(2*n*128)
    worst_overlap = 0.
    overlap_count = 0
    records = []
    for k in (1., 16., 256., 4096.):
        w = np.tanh(k*radial[:, None]**(n/2)*np.cos(n*phi)[None, :])
        for power in range(4):
            for frequency in range(-degree, degree+1):
                angle_average = np.mean(w*np.exp(1j*frequency*phi)[None, :], axis=1)
                overlap = np.sum(weights*radial**power*angle_average)
                worst_overlap = max(worst_overlap, abs(overlap))
                require(abs(overlap) < 1.e-12, "smooth SU2 low source visibility")
                overlap_count += 1
        wu1 = np.tanh(k*np.cos(n*phi))
        for frequency in range(-degree, degree+1):
            overlap = np.mean(wu1*np.exp(1j*frequency*phi))
            worst_overlap = max(worst_overlap, abs(overlap))
            require(abs(overlap) < 1.e-12, "smooth U1 low source visibility")
            overlap_count += 1
        mass_su2, error = smooth_norm_su2(k, n)
        mass_u1 = angular_tanh_squared(k)
        require(0 < mass_su2 < 1 and 0 < mass_u1 < 1, "smooth mass range")
        records.append({
            "K": k, "SU2_w_squared_integral": mass_su2,
            "SU2_adaptive_error_estimate": error,
            "SU2_hidden_eigenvalue_t0_0999": 0.999*mass_su2,
            "U1_w_squared_integral": mass_u1,
            "U1_hidden_eigenvalue_t0_0999": 0.999*mass_u1,
        })
    # A separate exact analytic certificate: no quadrature enters this bound.
    epsilon = F(1, 100)
    delta, eta, t0 = epsilon/8, epsilon/16, 1-epsilon/2
    k_exact = F(10**15)
    x_lower = k_exact*delta**((n+1)//2)*eta
    exponential_upper = 1/(1+2*x_lower)  # exp(2x) >= 1+2x
    require(exponential_upper <= epsilon/16, "analytic K sufficient bound")
    squared_mass_lower = (1-delta)*(1-2*eta)*(1-4*exponential_upper)
    eigenvalue_lower = t0*squared_mass_lower
    require(eigenvalue_lower >= 1-epsilon, "exact smooth hidden slow-mode bound")
    return {
        "arithmetic": "float64 quadrature diagnostics plus a separate exact Fraction lower certificate",
        "odd_frequency_N": n,
        "invisible_source_frequency_cutoff": degree,
        "low_source_overlap_checks": overlap_count,
        "max_low_source_overlap": float(worst_overlap),
        "smooth_integral_records": records,
        "exact_analytic_certificate": {
            "epsilon": str(epsilon), "K": str(k_exact),
            "positive_kernel_floor": str(1-t0),
            "proved_eigenvalue_lower": str(eigenvalue_lower),
            "proved_eigenvalue_lower_decimal": float(eigenvalue_lower),
            "strictly_above": str(1-epsilon),
            "scope": "smooth SU2 Haar rank-one kernel, invisible to every degree<=3 polynomial source",
        },
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    results = {
        "utc_started": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "environment": {
            "python": sys.version, "platform": platform.platform(),
            "numpy": np.__version__, "scipy": scipy.__version__,
        },
        "scope": "DS4/DS5 finite or continuous reference statements; no full Wilson data",
    }
    print("ETD30 DIRECT CONTINUATION CHECKS", flush=True)
    print(json.dumps(results, indent=2), flush=True)
    rng = np.random.default_rng(SEED)
    checks = (
        ("exact_uncertain_nonorthogonal_certificate",
         check_exact_uncertain_nonorthogonal_certificate),
        ("uncertain_nonorthogonal_sequences", lambda: check_uncertain_sequences(rng)),
        ("exact_invisible_continuous_blocks", check_exact_invisible_blocks),
        ("smooth_hidden_modes", check_smooth_hidden_modes),
    )
    for name, function in checks:
        result = function()
        results[name] = result
        print(f"PASS {name}", flush=True)
        print(json.dumps(result, indent=2), flush=True)
    results["status"] = "ALL CHECKS PASS"
    results["utc_finished"] = datetime.now(timezone.utc).isoformat()
    if args.json:
        args.json.write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    print("ALL CHECKS PASS", flush=True)


if __name__ == "__main__":
    main()
