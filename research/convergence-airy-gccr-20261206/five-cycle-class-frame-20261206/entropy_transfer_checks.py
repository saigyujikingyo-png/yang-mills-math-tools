"""Exact finite checks for cycles 2 and 3.

All acceptance arithmetic uses Fraction. Logarithms use a positive atanh
series with a rational tail. Formal prime-log coefficients verify the
stated identities exactly on these rational examples; no floating
eigenvalue, optimizer, Wilson simulation, or external package is used.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run without -O; assertions are part of these checks.")

BASELINE = "52a56fa0f82c8cab32da432da231fa4862b282c2"


@lru_cache(None)
def factor_integer(n):
    if n < 1:
        raise ValueError("factorization requires a positive integer")
    factors = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return tuple(sorted(factors.items()))


def log_sig(terms):
    """Represent sum c*log(x) by exact rational coefficients of log primes."""
    result = defaultdict(F)
    for coeff, x in terms:
        coeff, x = F(coeff), F(x)
        if x <= 0:
            raise ValueError("positive logarithm arguments required")
        for prime, exponent in factor_integer(x.numerator):
            result[prime] += coeff*exponent
        for prime, exponent in factor_integer(x.denominator):
            result[prime] -= coeff*exponent
    return {k: v for k, v in result.items() if v}


def sig_add(*signed_signatures):
    result = defaultdict(F)
    for coeff, sig in signed_signatures:
        for p, a in sig.items():
            result[p] += F(coeff)*a
    return {k: v for k, v in result.items() if v}


def probability(p):
    p = tuple(map(F, p))
    if not p or any(x <= 0 for x in p) or sum(p) != 1:
        raise ValueError("require strictly positive normalized probabilities")
    return p


def feasible(p, rows, targets):
    p = probability(p)
    if len(rows) != len(targets) or any(len(a) != len(p) for a in rows):
        raise ValueError("incompatible affine dimensions")
    if any(sum((F(a)*x for a, x in zip(row, p)), F()) != F(target)
           for row, target in zip(rows, targets)):
        raise ValueError("actual law fails an exact affine constraint")
    return p


def d_sig(q, p):
    q, p = probability(q), probability(p)
    if len(q) != len(p):
        raise ValueError("support mismatch")
    return log_sig((a, a/b) for a, b in zip(q, p))


def free_sig(p, weights):
    p = probability(p)
    if len(p) != len(weights) or any(F(w) <= 0 for w in weights):
        raise ValueError("positive compatible weights required")
    return log_sig((a, F(w)/a) for a, w in zip(p, weights))


@lru_cache(None)
def atanh_log_interval(r, terms=40):
    r = F(r)
    if not 1 <= r <= 2 or terms < 1:
        raise ValueError("require 1<=r<=2 and terms>=1")
    z = (r-1)/(r+1)
    lower = 2*sum((z**(2*j+1)/(2*j+1) for j in range(terms)), F())
    tail = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return lower, lower+tail


@lru_cache(None)
def log_interval(x, terms=40):
    x = F(x)
    if x <= 0:
        raise ValueError("positive logarithm argument required")
    k = x.numerator.bit_length()-x.denominator.bit_length()
    scale = F(2**k) if k >= 0 else F(1, 2**(-k))
    r = x/scale
    if r < 1:
        r *= 2
        k -= 1
    if r >= 2:
        r /= 2
        k += 1
    lo, hi = atanh_log_interval(r, terms)
    l2, h2 = atanh_log_interval(F(2), terms)
    return ((lo+k*l2, hi+k*h2) if k >= 0
            else (lo+k*h2, hi+k*l2))


def sig_interval(sig):
    lo = hi = F()
    for prime, coeff in sig.items():
        a, b = log_interval(F(prime))
        if coeff < 0:
            a, b = b, a
        lo += coeff*a
        hi += coeff*b
    return lo, hi


def outward(interval, digits=36):
    """Small report fields with proven outward rounding; not test inputs."""
    den = 10**digits
    lo, hi = interval
    low = F((lo*den).numerator // (lo*den).denominator, den)
    x = hi*den
    high = F(-((-x.numerator) // x.denominator), den)
    assert low <= lo <= hi <= high
    return {"lower": str(low), "upper": str(high),
            "display_midpoint": float((low+high)/2)}


def signature_report(sig):
    return {str(k): str(v) for k, v in sorted(sig.items())}


def binary_sig(a, b):
    return d_sig((F(a), 1-F(a)), (F(b), 1-F(b)))


def conditional_mean(p, event, signs):
    mass = sum((p[i] for i in event), F())
    return sum((p[i]*signs[i] for i in event), F())/mass


def cycle2_checks():
    q = (F(1, 4),)*4
    p = (F(1, 3), F(1, 6), F(1, 6), F(1, 3))
    row = (0, 0, 1, 1)
    weights = tuple(x*F(3)**a for x, a in zip(p, row))
    feasible(q, [row], [F(1, 2)])
    feasible(p, [row], [F(1, 2)])
    # Exact multiplicative KKT certificate, including the normalization row.
    assert all(w/x == F(3)**a for w, x, a in zip(weights, p, row))
    gap = sig_add((1, free_sig(p, weights)), (-1, free_sig(q, weights)))
    divergence = d_sig(q, p)
    assert gap == divergence == log_sig([(F(1, 2), F(9, 8))])
    signs = (1, -1, -1, 1)
    assert conditional_mean(q, range(4), signs) == 0
    assert conditional_mean(p, range(4), signs) == F(1, 3)
    rho_lo, rho_hi = log_interval(F(2))
    quadratic = rho_hi*rho_hi/8
    B = F(7, 20)
    threshold = sig_interval(log_sig([(-F(1, 2), 1-B*B)]))
    assert quadratic < threshold[0]
    constrained_record = {
        "weights": list(map(str, weights)),
        "q": list(map(str, q)), "constrained_optimizer": list(map(str, p)),
        "kkt_factor_for_first_bit": "3",
        "exact_free_energy_gap_equals_reverse_KL": True,
        "reverse_KL_prime_log_signature": signature_report(divergence),
        "reverse_KL": outward(sig_interval(divergence)),
        "quadratic_residual_budget": outward((rho_lo*rho_lo/8, quadratic)),
        "conditioned_bias": "1/3", "certified_target": "7/20",
    }
    # Wrong constraints would make the residual zero for the wrong law.
    rejected = []
    for name, law, rows, targets in [
        ("false_physical_marginal", (F(3, 4), F(1, 4)), [(1, 0)], [F(1, 2)]),
        ("zero_reference_support", (F(1), F(0)), [], []),
        ("incorrect_normalization", (F(1, 3), F(1, 3)), [], []),
    ]:
        try:
            feasible(law, rows, targets)
        except ValueError:
            rejected.append(name)
        else:
            raise AssertionError("invalid input accepted: "+name)
    # Symbolic multiplier log(3) exactly removes the wrong constrained gradient.
    w_bad = (F(3), F(1))
    q_bad = (F(1, 2), F(1, 2))
    gradient_difference = log_sig([(1, w_bad[0]/q_bad[0]),
                                   (-1, w_bad[1]/q_bad[1])])
    assert gradient_difference == log_sig([(1, F(3))])

    rare = []
    t = F(3, 5)
    for alpha in (F(1, 2), F(1, 10), F(1, 1000)):
        qq = (alpha/2, alpha/2, 1-alpha)
        pp = (alpha*(1+t)/2, alpha*(1-t)/2, 1-alpha)
        ds = d_sig(qq, pp)
        sharp = log_sig([(-alpha/2, 1-t*t)])
        assert ds == sharp
        assert conditional_mean(pp, (0, 1), (1, -1, 0)) == t
        rare.append({"alpha": str(alpha), "conditional_bias": str(t),
                     "reverse_KL": outward(sig_interval(ds)),
                     "conditioning_bound_is_exact": True})

    # Nonbalanced reference: certified trial endpoints for binary inversion.
    a, p_plus = F(2, 3), F(3, 4)
    delta = sig_interval(binary_sig(a, p_plus))
    left, right = F(1, 2), F(4, 5)
    assert sig_interval(binary_sig(a, left))[0] > delta[1]
    assert sig_interval(binary_sig(a, right))[0] > delta[1]
    assert left < a < p_plus < right

    # Six-bit, H-conditioned Gibbs calibration. Bit 5 is the target.
    eta, target = F(1, 50000), F(1, 40000)
    H = tuple(u for u in range(64) if ((u >> 3) & 3) == 0)
    ss = tuple(1 if not (u & 32) else -1 for u in range(64))
    qq = (F(1, 64),)*64
    ww = tuple(1+eta*ss[u] if u in H else F(1) for u in range(64))
    assert sum(ww) == 64
    pp = tuple(w/64 for w in ww)
    rows = [tuple((u >> j) & 1 for u in range(64)) for j in range(5)]
    feasible(qq, rows, [F(1, 2)]*5)
    feasible(pp, rows, [F(1, 2)]*5)
    alpha = sum(qq[u] for u in H)
    assert alpha == F(1, 4)
    assert conditional_mean(qq, H, ss) == 0
    assert conditional_mean(pp, H, ss) == eta
    # exp(r)=w, E_q exp(r)=1. The complete residual log-moment is -E_q log(w).
    moment_sig = log_sig((-qq[u], ww[u]) for u in range(64))
    exact_sig = log_sig([(-alpha/2, 1-eta*eta)])
    assert moment_sig == exact_sig == d_sig(qq, pp)
    assert sig_add((1, free_sig(pp, ww)), (-1, free_sig(qq, ww))) == exact_sig
    delta_iv = sig_interval(exact_sig)
    threshold_iv = sig_interval(log_sig([(-alpha/2, 1-target*target)]))
    assert delta_iv[1] < threshold_iv[0]
    lo, hi = log_interval((1+eta)/(1-eta))
    oscillation_iv = (lo*lo/8, hi*hi/8)
    assert oscillation_iv[0] > threshold_iv[1]
    sixbit = {
        "support_size": 64, "H_cardinality": len(H), "alpha": str(alpha),
        "eta_actual_bias": str(eta), "accepted_target": str(target),
        "exact_log_moment_budget": outward(delta_iv),
        "target_reverse_KL_budget": outward(threshold_iv),
        "coarser_oscillation_budget": outward(oscillation_iv),
        "full_log_moment_passes": True,
        "oscillation_budget_fails_target": True,
        "scope": "invented positive Gibbs calibration, not SU(2) Wilson data",
    }
    return {
        "status": "PASS", "cycle": 2, "baseline": BASELINE,
        "arithmetic": "Fraction, exact prime-log identities, rational log intervals",
        "affine_extremizer": constrained_record,
        "invalid_inputs_rejected": rejected,
        "sharp_rare_conditioning": rare,
        "nonbalanced_binary_certificate": {
            "reference_plus": str(a), "actual_plus": str(p_plus),
            "certified_plus_interval": [str(left), str(right)],
            "reverse_KL": outward(delta)},
        "six_bit_localized_certificate": sixbit,
        "physical_mass_gap": "OPEN",
    }


def sqrt_fraction(x):
    x = F(x)
    n, d = isqrt(x.numerator), isqrt(x.denominator)
    if n*n != x.numerator or d*d != x.denominator:
        raise ValueError("this exact check requires a rational square root")
    return F(n, d)


def matmul(A, B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))), F())
             for j in range(len(B[0]))] for i in range(len(A))]


def transpose(A):
    return list(map(list, zip(*A)))


def power(A, n):
    out = [[F(int(i == j)) for j in range(len(A))] for i in range(len(A))]
    for _ in range(n):
        out = matmul(A, out)
    return out


def cycle3_checks():
    sharp = []
    for t in (F(3, 5), F(4, 5), F(5, 13), F(8, 17)):
        pi = ((1+t)/2, (1-t)/2)
        s0 = (F(1, 2), F(1, 2))
        affinity = 2*sqrt_fraction(pi[0]*pi[1])
        assert affinity*affinity == 1-t*t
        assert d_sig(s0, pi) == log_sig([(-1, affinity)])
        T = [[pi[0], pi[1]], [pi[1], pi[0]]]
        results = []
        for n in range(1, 5):
            S = power(T, n)
            K = matmul(transpose(S), S)
            z0, z1 = K[0][0]+K[1][1], K[0][1]+K[1][0]
            bias = (z0-z1)/(z0+z1)
            assert bias == t**(2*n)
            results.append(str(bias))
        sharp.append({"t": str(t), "affinity": str(affinity),
                      "reverse_KL": outward(sig_interval(d_sig(s0, pi))),
                      "rho_squared": str(t*t),
                      "EP4_is_exact": True,
                      "reflected_biases_n_1_to_4": results})

    pair_tests = []
    for n in (2, 4, 8):
        Z = sum(k*k for k in range(1, n+1))
        pi = tuple(F((i+1)**2, Z) for i in range(n))
        J = tuple(i ^ 1 for i in range(n))
        roots = tuple(sqrt_fraction(pi[i]*pi[J[i]]) for i in range(n))
        affinity = sum(roots)
        geometric = tuple(x/affinity for x in roots)
        s0 = (F(1, n),)*n
        assert all(geometric[J[i]] == geometric[i] for i in range(n))
        assert d_sig(geometric, pi) == log_sig([(-1, affinity)])
        assert d_sig(s0, pi) == sig_add((1, d_sig(s0, geometric)),
                                       (-1, log_sig([(1, affinity)])))
        tv = sum(abs(pi[i]-pi[J[i]]) for i in range(n))/2
        assert tv*tv <= 1-affinity*affinity
        eigenvalues = [
            sum((pi[a]*(-1 if (gamma & a).bit_count() % 2 else 1)
                 for a in range(n)), F())
            for gamma in range(n) if gamma & 1]
        rho = max(map(abs, eigenvalues))
        assert rho <= tv
        pair_tests.append({"translation_state_count": n,
                           "affinity": str(affinity), "TV": str(tv),
                           "all_odd_eigenvalues": list(map(str, eigenvalues)),
                           "rho": str(rho), "symmetric_identity_exact": True})

    # Non-diagonal odd Gram: affine shears and their actual center partners.
    d, t = 3, F(3, 5)
    N, D = 2**d, 2**(d-1)
    T = [[F() for _ in range(N)] for _ in range(N)]
    pi = []
    for a in range(D):
        for s in (0, 1):
            weight = (1+(-1)**s*t)/(2*D)
            pi.append(weight)
            for u in range(N):
                shear = (a & (u >> 1)).bit_count() % 2
                v = u ^ shear ^ s
                T[u][v] += weight
    assert all(sum(row) == 1 for row in T)
    assert all(sum(T[u][v] for u in range(N)) == 1 for v in range(N))
    odd = [gamma for gamma in range(N) if gamma & 1]
    chi = lambda a, u: -1 if (a & u).bit_count() % 2 else 1
    C = [[sum((F(chi(a, u))*T[u][v]*chi(b, v)/N
               for u in range(N) for v in range(N)), F())
          for b in odd] for a in odd]
    assert all(x == t/D for row in C for x in row)
    G = matmul(transpose(C), C)
    assert all(x == t*t/D for row in G for x in row)
    assert all(sum(row) == t*t for row in G)
    rare_vector = [F(2*chi(1, u)) if u >> 1 == 0 else F() for u in range(N)]
    assert sum(x*x for x in rare_vector)/N == 1
    assert all(sum((T[u][v]*rare_vector[v] for v in range(N)), F()) == t*rare_vector[u]
               for u in range(N))
    assert d_sig((F(1, 2*D),)*(2*D), pi) == log_sig([(-1, F(4, 5))])

    # Wrong-prior normalization: an exact reflected trace counterexample.
    bad_delta_sig = log_sig([(1, F(5, 4))])
    bad_delta_iv = sig_interval(bad_delta_sig)
    wrong_prior = []
    for s in (F(1, 10), F(1, 100), F(1, 1000), F(1, 10000)):
        c_bad = 1/s
        Q_bad = s*c_bad*c_bad/(1-s+s*c_bad*c_bad)
        z0 = (1-s)+s*c_bad*c_bad*(1+t*t)
        z1 = (1-s)+s*c_bad*c_bad*(1-t*t)
        bias = (z0-z1)/(z0+z1)
        assert Q_bad == 1/(1+s*(1-s))
        assert bias == Q_bad*t*t
        # The false prior-based EP8 RHS is <= 2 E_nu delta.
        assert bias > 2*s*bad_delta_iv[1]
        wrong_prior.append({
            "bare_bad_mass": str(s), "actual_Q_bad_mass": str(Q_bad),
            "actual_reflected_bias": str(bias),
            "bare_average_reverse_KL": outward((s*bad_delta_iv[0], s*bad_delta_iv[1])),
            "actual_Q_average_reverse_KL": outward((Q_bad*bad_delta_iv[0],
                                                   Q_bad*bad_delta_iv[1])),
            "prior_based_bound_refuted": True})

    s, n = F(1, 100), 4
    actual = s*t**(2*n)
    incorrect = (s*t*t)**n
    assert actual > incorrect
    assert actual/incorrect == 1000000

    # Whole actual joint certificate, with even a different reference x marginal.
    Q_bad = F(1, 10)
    Q_good = 1-Q_bad
    mu = (Q_good/2, Q_good/2, Q_bad*(1+t)/2, Q_bad*(1-t)/2)
    sigma_same = (Q_good/2, Q_good/2, Q_bad/2, Q_bad/2)
    roots = tuple(sqrt_fraction(mu[i]*mu[i ^ 1]) for i in range(4))
    affinity = sum(roots)
    sigma_opt = tuple(x/affinity for x in roots)
    assert d_sig(sigma_same, mu) == log_sig([(Q_bad, F(5, 4))])
    assert d_sig(sigma_opt, mu) == log_sig([(-1, affinity)])
    assert sigma_opt[2]+sigma_opt[3] != Q_bad
    assert Q_bad*t*t <= 1-affinity*affinity
    return {
        "status": "PASS", "cycle": 3, "baseline": BASELINE,
        "arithmetic": "Fraction; exact affinities and Walsh matrices; exact prime-log identities",
        "sharp_phase_cases": sharp,
        "paired_translation_cases": pair_tests,
        "rare_collective_odd_mode": {
            "boundary_states": N, "odd_dimension": D,
            "odd_Gram_entry": str(t*t/D), "full_odd_norm_squared": str(t*t),
            "rare_mode_support_probability": str(F(1, D)),
            "entropy_certificate_does_not_use_diagonals": True},
        "wrong_prior_counterexamples": wrong_prior,
        "shared_skeleton_counterexample": {
            "bad_mass": str(s), "blocks": n, "conditional_bad_odd_norm": str(t),
            "actual_bias": str(actual), "incorrect_product_of_means": str(incorrect),
            "underestimate_factor": str(actual/incorrect)},
        "actual_joint_entropy_certificate": {
            "Q_bad": str(Q_bad), "joint_affinity": str(affinity),
            "joint_optimal_reference_bad_mass": str(sigma_opt[2]+sigma_opt[3]),
            "mean_conditional_odd_norm_squared": str(Q_bad*t*t),
            "joint_certificate_bound": str(1-affinity*affinity),
            "reverse_KL": outward(sig_interval(d_sig(sigma_opt, mu)))},
        "physical_mass_gap": "OPEN",
    }


if __name__ == "__main__":
    results = (cycle2_checks(), cycle3_checks())
    directory = Path(__file__).resolve().parent
    paths = ("ENTROPY-CONDITIONED-CHECKS.json", "ENTROPY-PHASE-CHECKS.json")
    for result, name in zip(results, paths):
        (directory/name).write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({
        "cycles": [r["cycle"] for r in results], "statuses": [r["status"] for r in results],
        "six_bit_bias": results[0]["six_bit_localized_certificate"]["eta_actual_bias"],
        "six_bit_certified_target": results[0]["six_bit_localized_certificate"]["accepted_target"],
        "wrong_prior_controls": len(results[1]["wrong_prior_counterexamples"]),
        "shared_skeleton_underestimate_factor":
            results[1]["shared_skeleton_counterexample"]["underestimate_factor"],
        "outputs": [str(directory/name) for name in paths],
    }, indent=2))
