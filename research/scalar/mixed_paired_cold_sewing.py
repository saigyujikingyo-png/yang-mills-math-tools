"""Finite-volume checks for positive Wilson midpoint sewing. Uses no Monte Carlo."""

import json
import math
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.special import ive


def positive_series_bounds(term, ratio, count):
    """Sum through count; bound the tail by a decreasing-ratio geometric sum."""
    value = term
    for j in range(count):
        term *= ratio(j)
        value += term
    next_ratio = ratio(count)
    assert 0 <= next_ratio < 1
    return value, value + term * next_ratio / (1 - next_ratio)


def z_bounds(t, count=44):
    return positive_series_bounds(
        Fraction(1), lambda j: t*t / (4*(j+1)*(j+2)), count
    )


def asin_bounds(c, count=14):
    # The successive ratio increases to c^2, so use c^2 for the tail.
    value = term = c
    for j in range(count):
        term *= c*c*(2*j+1)**2 / ((2*j+2)*(2*j+3))
        value += term
    return value, value + term*c*c/(1-c*c)


def threshold_table(u, exponent):
    thresholds = {"n0_6": ".94636", "n0_to_infinity_reference": ".942305524",
                  "dyadic_reference": ".97703849"}
    bound = u**exponent
    result = {}
    for name, value in thresholds.items():
        seed = Fraction(value)
        ratio = seed/bound
        last = math.isqrt((ratio.numerator-1)//ratio.denominator)
        assert last**2*bound < seed <= (last+1)**2*bound
        result[name] = {
            "threshold": float(seed), "last_equal_library_strictly_excluded": last,
            "mean_weight_sufficient": math.sqrt(float(seed)),
            "mean_squared_staple_sum_sufficient": -16*math.log(float(seed)),
        }
    return result


def round_upper(x, denom):
    return Fraction(-(-x.numerator*denom//x.denominator), denom)


def wilson_rational_certificate():
    beta, c = Fraction("2.299188"), Fraction("0.3")
    kappa = 6*beta
    _, e_upper = positive_series_bounds(Fraction(1), lambda j: kappa/(j+1), 90)
    peak_upper = e_upper / z_bounds(kappa)[0]
    arc_upper = asin_bounds(c)[1]
    root_lower = Fraction("0.95393920")
    assert root_lower**2 < 1-c*c
    # 333/106 < pi. The much older Archimedean 223/71 bound also suffices.
    cap_upper = (arc_upper - c*root_lower) / Fraction(223, 71)
    cap_probability_upper = peak_upper*cap_upper
    b_square_upper = z_bounds(beta*c/2)[1]**2 / z_bounds(beta*c)[0]
    q_simple, b_simple = Fraction(".390"), Fraction(".9855")
    assert cap_probability_upper < q_simple and b_square_upper < b_simple**2
    u = 1 - (1-q_simple)*(1-b_simple)
    assert u == Fraction(".991155")
    vertices = 12**3
    exponent = 4*math.ceil(vertices/2)
    purity_upper = u**exponent
    seed = Fraction(".97703849")
    library_cap = 4_590_000
    assert library_cap**2 * purity_upper < seed
    # A(k)=Z'(k)/Z(k). Z'(k)=k/4 times a positive series.
    zprime_lower = positive_series_bounds(
        kappa/4, lambda j: kappa*kappa / (4*(j+1)*(j+3)), 70
    )[0]
    a_lower = zprime_lower/z_bounds(kappa, 70)[1]
    precision = 10**32
    moment_u = round_upper(1-beta*a_lower/(64*z_bounds(beta)[1]), precision)
    assert beta**2 < 8
    z_lower = z_bounds(beta)[0]
    z_sqrt_lower = Fraction(math.isqrt(z_lower.numerator*precision**2//z_lower.denominator),
                            precision)
    b_upper = z_bounds(beta/2)[1]/z_sqrt_lower
    radial_u = round_upper(1-(1-b_upper)*3*a_lower/kappa, precision)
    assert radial_u < moment_u < u
    return {
        "beta": float(beta), "temporal_period": 6, "spatial_side": 12,
        "cap_parameter": float(c), "proven_peak_upper": float(peak_upper),
        "proven_cap_probability_upper": float(cap_probability_upper),
        "proven_b_squared_upper": float(b_square_upper),
        "simple_u_upper": float(u), "fresh_links_at_least": exponent//4,
        "one_environment_purity_certificate_upper": float(purity_upper),
        "each_equal_library_max_excluded": library_cap,
        "at_library_cap_certificate_upper": float(library_cap**2*purity_upper),
        "ordinary_seed_threshold": float(seed),
        "mean_weight_sufficient": math.sqrt(float(seed)),
        "mean_sum_squared_staple_mismatch_sufficient": -16*math.log(float(seed)),
        "simple_cap_integer_cutoffs": threshold_table(u, exponent),
        "private_link_second_moment_u_upper": str(moment_u),
        "private_link_second_moment_integer_cutoffs": threshold_table(moment_u, exponent),
        "private_link_radial_u_upper": str(radial_u),
        "radial_one_environment_upper": float(radial_u**exponent),
        "radial_integer_cutoffs": threshold_table(radial_u, exponent),
    }


def check_two_spin_circle():
    """Enumerate a stationary six-slice Ising cylinder with two spatial sites."""
    states = np.array(list(product((-1, 1), repeat=2)), dtype=int)
    n, jt, js = 6, .52, .31
    magnetic = js*np.prod(states, axis=1)
    transfer = np.exp(jt*states@states.T + (magnetic[:, None]+magnetic[None, :])/2)
    assert np.min(np.linalg.eigvalsh(transfer)) > 0
    half = np.linalg.matrix_power(transfer, n//2)
    direct = np.linalg.matrix_power(transfer, n)
    roots = np.diag(direct)/np.trace(direct)
    true_purity = np.trace(direct@direct)/np.trace(direct)**2
    midpoint = half**2 / np.diag(direct)[:, None]
    true_affinity = np.sqrt(midpoint)@np.sqrt(midpoint).T
    assert np.allclose(roots@(true_affinity**2)@roots, true_purity)

    # A complete midpoint update needs its two adjacent time slices and
    # the previous value of the second midpoint spin.
    envs = list(product(range(4), range(4), (-1, 1)))
    index = {env: i for i, env in enumerate(envs)}
    weights = np.zeros((4, len(envs)))
    for path in product(range(4), repeat=n):
        path_array = np.array(path)
        mass = np.prod(transfer[path_array, np.roll(path_array, -1)])
        env = (path[2], path[4], states[path[3], 1])
        weights[path[0], index[env]] += mass
    weights /= weights.sum(axis=1, keepdims=True)

    def probability(h, spin):
        return np.exp(h*spin)/(2*np.cosh(h))

    densities = np.zeros((len(envs), 4))
    staples = []
    for i, (left, right, old_second) in enumerate(envs):
        electric = jt*(states[left]+states[right])
        h_first = electric[0]+js*old_second
        h_second = electric[1]+js*states[:, 0]
        densities[i] = probability(h_first, states[:, 0])*probability(h_second, states[:, 1])
        staples.append((h_first, h_second))
    assert np.allclose(densities.sum(axis=1), 1)
    assert np.allclose(weights@densities, midpoint)
    affinities = np.sqrt(densities)@np.sqrt(densities).T
    error = 0.
    for i, (hi, ki) in enumerate(staples):
        for j, (hj, kj) in enumerate(staples):
            hbar, kbar = (hi+hj)/2, (ki+kj)/2
            proposal = probability(hbar, states[:, 0])*probability(kbar, states[:, 1])
            ratio = np.cosh(hbar)/np.sqrt(np.cosh(hi)*np.cosh(hj))
            ratio *= np.cosh(kbar)/np.sqrt(np.cosh(ki)*np.cosh(kj))
            error = max(error, abs(proposal@ratio-affinities[i, j]))
    assert error < 1e-13
    single = weights@affinities@weights.T
    assert np.all(single <= true_affinity+1e-13)
    single_constant = (roots@single@roots)**2
    single_binned = roots@(single**2)@roots

    # Enumerate two independent states of a library conditional on a root.
    # Each library is a genuine mixture of two normalized sweep densities.
    pairs = list(product(range(len(envs)), repeat=2))
    libraries = (densities[[i for i, _ in pairs]] + densities[[j for _, j in pairs]])/2
    weights_2 = weights[:, [i for i, _ in pairs]]*weights[:, [j for _, j in pairs]]
    sqrt_mean = weights_2@np.sqrt(libraries)
    two = sqrt_mean@sqrt_mean.T
    assert np.all(single <= two+1e-13) and np.all(two <= true_affinity+1e-13)
    mixture_binned = roots@(two**2)@roots
    p, q = libraries[3], libraries[-3]
    score = 2*np.sqrt(p*q)/(p+q)
    assert np.allclose(((p+q)/2)@score, np.sum(np.sqrt(p*q)))
    assert 0 < single_constant <= single_binned <= mixture_binned < true_purity < 1
    return {
        "time_steps": n, "closed_paths_enumerated": 4**n,
        "exact_trace_purity": float(true_purity),
        "constant_one_environment_lower": float(single_constant),
        "root_binned_one_environment_lower": float(single_binned),
        "root_binned_two_environment_lower": float(mixture_binned),
        "maximum_geometric_sweep_discrepancy": float(error),
    }


def logz(t):
    t = np.asarray(t, dtype=float)
    result = np.zeros_like(t)
    positive = t > 0
    result[positive] = np.log(2*ive(1,t[positive])/t[positive])+t[positive]
    return result


def gauged_forest(beta=2.299188, degree=100):
    """One spatial edge with Gauss imposed at both vertices has purity one."""
    j = np.arange(1, degree+1)
    theta = np.pi*j/(degree+1)
    weights = 2*np.sin(theta)**2/(degree+1)
    concentration = 2*beta*np.cos(theta/2)
    tilt = np.exp(logz(concentration)-2*logz(beta))
    b = np.exp(logz(concentration/2)-.5*logz(concentration))
    assert abs(weights@tilt - 1) < 3e-14
    mean_affinity = (weights@(tilt*b))**2
    return {
        "exact_physical_purity": 1.0, "tree_gauge_certificate": 1.0,
        "independent_raw_one_edge_mean_affinity": float(mean_affinity),
        "independent_raw_one_edge_purity_certificate": float(mean_affinity**2),
    }


if __name__ == "__main__":
    print(json.dumps({
        "actual_Wilson_independent_unfixed_colour": wilson_rational_certificate(),
        "finite_positive_transfer": check_two_spin_circle(),
        "exact_SU2_spatial_forest": gauged_forest(),
    }, indent=2))
