#!/usr/bin/env python3
"""ETD34 MC1--MC5: exact finite identities and deterministic quadrature.

No MCMC, interval certification, continuum acceptance, or external-model review.
Run from any directory. Writes checks.json beside this script and prints JSON.
"""
from __future__ import annotations
import hashlib
import itertools
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh, solve_triangular
from scipy.special import (digamma, eval_genlaguerre, eval_legendre, gammaln,
                           logsumexp, roots_genlaguerre, roots_jacobi)

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(340812)


def c_l(degree):
    return max(float(roots_genlaguerre(degree-ell+1, ell+0.5)[0][-1])
               for ell in range(degree+1))


def basis(x, degree, alpha, h):
    if h <= 4:
        return np.column_stack([eval_legendre(k, 1-x) for k in range(degree+1)])
    return np.column_stack([eval_genlaguerre(k, alpha, h*x)
                            for k in range(degree+1)])


def sector(h, ell, degree, nodes=256):
    alpha = ell+0.5
    t, w = roots_jacobi(nodes, alpha, alpha)
    x = 1-t
    logw = np.log(w)-h*x
    logz = logsumexp(logw)
    wn = np.exp(logw-logz)
    b = basis(x, degree, alpha, h)
    orth, tri = np.linalg.qr(np.sqrt(wn)[:, None]*b, mode="reduced")
    return x, wn, orth, tri, logz


def thermal_check():
    cases, mgf_cases = 0, 0
    max_mean_ratio, max_mgf_ratio = 0.0, 0.0
    constants = []
    for degree in range(7):
        ceiling = c_l(degree)
        assert ceiling <= 4*degree+3+1e-12
        constants.append(ceiling)
        for ell in range(degree+1):
            for h in [0.01, 0.1, 1, 4, 16, 64, 256]:
                x, weights, orth, tri, _ = sector(h, ell, degree-ell)
                r = h*x
                energy = float(eigh(orth.T@(r[:, None]*orth), eigvals_only=True)[-1])
                assert energy <= ceiling*(1+2e-9)
                max_mean_ratio = max(max_mean_ratio, energy/ceiling)
                cases += 1
                # Re-evaluate the orthonormal polynomials before changing the
                # weight. Raw QR tail rows contain absolute roundoff of order
                # machine epsilon; exponentially amplifying those rows would
                # magnify numerical noise instead of the underlying polynomial.
                unweighted = solve_triangular(tri.T,
                    basis(x, degree-ell, ell+0.5, h).T, lower=True).T
                for theta in [0.2, 0.5, 0.75]:
                    gram = unweighted.T@((weights*np.exp(theta*r))[:, None]*unweighted)
                    ratio = float(eigh(gram, eigvals_only=True)[-1]) * (1-theta)**ceiling
                    assert ratio <= 1+2e-8
                    max_mgf_ratio = max(max_mgf_ratio, ratio)
                    mgf_cases += 1
    # An independent higher quadrature count resolves the largest h,L case.
    results = []
    for nodes in [256, 512]:
        x, _, orth, _, _ = sector(256, 0, 6, nodes)
        results.append(float(eigh(orth.T@((256*x)[:, None]*orth), eigvals_only=True)[-1]))
    assert abs(results[0]-results[1]) < 1e-8
    return dict(status="PASS", kind="NUMERICAL-DIAGNOSTIC", mean_cases=cases,
                all_coefficient_mgf_matrix_cases=mgf_cases,
                largest_mean_to_ceiling_ratio=max_mean_ratio,
                largest_mgf_to_bound_ratio=max_mgf_ratio,
                laguerre_constants_degree_0_to_6=constants,
                quadrature_doubling_absolute_difference=abs(results[0]-results[1]))


def original_faces(periods):
    vertices = list(itertools.product(*[range(n) for n in periods]))
    def shift(x, mu, amount=1):
        y = list(x)
        y[mu] = (y[mu]+amount) % periods[mu]
        return tuple(y)
    faces = []
    for x in vertices:
        for mu in range(4):
            for nu in range(mu+1, 4):
                edges = ((x, mu), (shift(x, mu), nu),
                         (shift(x, nu), mu), (x, nu))
                faces.append((x, mu, nu, edges))
    return vertices, faces, shift


def degree_one_gram(h, theta):
    t, w = roots_jacobi(256, 0.5, 0.5)
    r = h*(1-t)
    wn = np.exp(np.log(w)-r-logsumexp(np.log(w)-r))
    weight = wn*np.exp(theta*r)
    g = np.zeros((5, 5))
    g[0, 0] = weight.sum()
    g[0, 1] = g[1, 0] = weight@r
    g[1, 1] = weight@(r*r)
    for i in range(2, 5):
        g[i, i] = weight@(h*(1-t*t)/3)
    return g


def colors_and_interference():
    geometry = []
    for periods in [(4, 4, 4, 4), (4, 4, 6, 4)]:
        vertices, faces, _ = original_faces(periods)
        color = {(x, mu): 2*mu+sum(x)%2 for x in vertices for mu in range(4)}
        assert all(len({color[e] for e in f[3]}) == 4 for f in faces)
        geometry.append(dict(periods=periods, faces=len(faces), colors_used=len(set(color.values()))))
    vertices, faces, _ = original_faces((5, 5, 5, 5))
    adj = {(x, mu): set() for x in vertices for mu in range(4)}
    for *_, edges in faces:
        for e in edges:
            adj[e].update(other for other in edges if other != e)
    assert max(map(len, adj.values())) <= 18
    color = {}
    for e, neighbors in adj.items():
        used = {color[f] for f in neighbors if f in color}
        color[e] = next(i for i in range(19) if i not in used)
    assert all(len({color[e] for e in f[3]}) == 4 for f in faces)
    geometry.append(dict(periods=[5]*4, faces=len(faces), colors_used=len(set(color.values())),
                         maximum_face_incidence_degree=max(map(len, adj.values()))))
    matrix_cases, cross_cases, maxratio = 0, 0, 0.0
    for h1, h2 in [(0.2, 3), (1, 1), (4, 32), (16, 128), (128, 256)]:
        denominator = np.kron(degree_one_gram(h1, 0), degree_one_gram(h2, 0))
        for theta in [0.2, 0.5, 0.75]:
            numerator = np.kron(degree_one_gram(h1, theta), degree_one_gram(h2, theta))
            bound = (1-theta)**(-2*c_l(1))
            ratio = float(eigh(numerator, denominator, eigvals_only=True)[-1])/bound
            assert ratio < 1+2e-8
            maxratio = max(maxratio, ratio)
            matrix_cases += 1
            for _ in range(12):
                coefficient = RNG.normal(size=25)+1j*RNG.normal(size=25)
                value = np.vdot(coefficient, numerator@coefficient).real
                norm = np.vdot(coefficient, denominator@coefficient).real
                assert value <= bound*norm*(1+2e-8)
                cross_cases += 1
    return dict(status="PASS", geometry_kind="EXACT-FINITE-INCIDENCE",
                geometry=geometry, conditional_matrix_kind="NUMERICAL-DIAGNOSTIC",
                two_private_link_generalized_eigenvalue_cases=matrix_cases,
                complex_nonfactorized_source_cases=cross_cases,
                largest_tensor_mgf_to_bound_ratio=maxratio,
                unconditional_Wilson_independence_claimed=False)


def rational_sphere_point():
    t = [Q(int(x), 4) for x in RNG.integers(-5, 6, size=3)]
    norm = sum(x*x for x in t)
    return [(1-norm)/(1+norm)]+[2*x/(1+norm) for x in t]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def action_gram_identities():
    for _ in range(96):
        u = rational_sphere_point()
        staples = [rational_sphere_point() for _ in range(6)]
        deficit = sum(1-dot(u, v) for v in staples)
        mismatch = sum(1-dot(staples[i], staples[j]) for i in range(6) for j in range(i+1, 6))
        residual = [sum(v[k] for v in staples)-6*u[k] for k in range(4)]
        assert 6*deficit-mismatch == dot(residual, residual)/2
        assert 0 <= mismatch <= 6*deficit
    # Compare the two independent expressions for the inherited partition price.
    maxerror = 0.0
    for volume, beta, minus_log_prior in itertools.product([256, 4096], [1, 32, 1024], [0, math.log(64), 256]):
        n, m, p = 3*volume+1, 3*volume-3, 6*volume
        small_c, big_c = 8/(3*math.pi**3), math.sqrt(2/math.pi)
        a = (12*math.log(beta)+m*math.log(16/math.pi)-2*n*math.log(small_c)
             +16*p+2*minus_log_prior)
        direct = (m*math.log(big_c)-1.5*m*math.log(beta/2)
                  -n*math.log(small_c)+1.5*n*math.log(beta)+8*p+minus_log_prior)
        maxerror = max(maxerror, abs(a/2-direct))
        assert abs(a/2-direct) < 1e-8
    return dict(status="PASS", rational_six_star_identity_cases=96,
                rational_kind="EXACT-FINITE-IDENTITY", partition_constant_cases=18,
                partition_constant_max_absolute_difference=maxerror,
                probability_tail_or_full_Gibbs_sampling=False)


def qmul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qinv(a):
    return a*np.array([1, -1, -1, -1])


def star_realization():
    vertices, faces, shift = original_faces((4, 4, 4, 4))
    eye = np.array([1.0, 0, 0, 0])
    links = {(x, mu): eye.copy() for x in vertices for mu in range(4)}
    x, mu = (0, 0, 3, 3), 2
    e = (x, mu)
    incident = [f for f in faces if e in f[3]]
    target = next(f for f in incident if f[0] == x and f[1:3] == (2, 3))
    others = [f for f in incident if f != target]
    prescribed = [(target, eye)] + [(f, np.array([math.cos(2*math.pi*j/5),
                    math.sin(2*math.pi*j/5), 0, 0])) for j, f in enumerate(others)]
    opposites = []
    for face, v in prescribed:
        opp = [edge for edge in face[3] if edge[1] == mu and edge != e]
        assert len(opp) == 1
        opposites.append(opp[0])
        links[opp[0]] = v.copy()
    assert len(set(opposites)) == 6
    assert all(sum(opp in f[3] for f in incident) == 1 for opp in opposites)

    def trace(face):
        a, b, c, d = [links[k] for k in face[3]]
        return qmul(qmul(qmul(a, b), qinv(c)), qinv(d))[0]
    def marked(face):
        base, a, b, _ = face
        return (a, b) == (2, 3) and base[2] == 3 and base[3] == 3
    assert sum(marked(f) for f in incident) == 1
    error = 0.0
    for sign in [-1, 1]:
        field = []
        for u in np.eye(4):
            links[e] = u
            field.append(sum((sign if marked(f) else 1)*trace(f) for f in incident))
        error = max(error, float(np.max(np.abs(np.array(field)-sign*eye))))
    # Recompute the full original action at two central-link values; all other
    # original plaquettes, including other marked faces, remain in the scalar.
    total_checks = 0
    for sign in [-1, 1]:
        links[e] = eye
        base = sum((sign if marked(f) else 1)*trace(f) for f in faces)
        for _ in range(4):
            u = RNG.normal(size=4)
            u /= np.linalg.norm(u)
            links[e] = u
            value = sum((sign if marked(f) else 1)*trace(f) for f in faces)
            error = max(error, abs(value-base-sign*(u[0]-1)))
            assert abs(trace(others[0])-u[0]) < 2e-12
            total_checks += 1
    assert error < 2e-10
    return dict(status="PASS", original_lattice_periods=[4]*4,
                original_faces=len(faces), incident_faces=len(incident),
                distinct_independent_opposite_links=len(set(opposites)),
                full_action_comparison_cases=total_checks,
                maximum_absolute_action_error=error,
                kind="EXACT-INCIDENCE-AND-FLOATING-SU2-ACTION")


def entropy_mixture():
    t, w = roots_jacobi(512, 0.5, 0.5)
    x = 1-t
    rows, maxchain, maxmass = [], 0.0, 0.0
    for degree in [1, 2, 3]:
        limit = 2*degree*digamma(2*degree+1.5)-(gammaln(2*degree+1.5)-gammaln(1.5))
        for h in [1, 4, 16, 64, 256, 1024]:
            logps = [np.log(w)+s*h*t for s in [1, -1]]
            logps = [a-logsumexp(a) for a in logps]
            logf = 2*degree*np.log(x)
            logab = [float(logsumexp(a+logf)) for a in logps]
            logsum = logsumexp(logab)
            logq, logoneq = logab[0]-logsum, logab[1]-logsum
            logprior = [logoneq, logq]
            normalizer = logsumexp(np.array(logprior)+logab)
            source_prob = [np.exp(lp+pr+logf-normalizer) for lp, pr in zip(logps, logprior)]
            maxmass = max(maxmass, *(abs(p.sum()-0.5) for p in source_prob))
            label_kl = -math.log(2)-(logq+logoneq)/2
            conditional_kl = [float(np.exp(lp+logf-la)@(logf-la)) for lp, la in zip(logps, logab)]
            direct_kl = sum(float(p@(logf-normalizer)) for p in source_prob)
            chain = label_kl+sum(conditional_kl)/2
            maxchain = max(maxchain, abs(direct_kl-chain))
            assert abs(direct_kl-chain) < 2e-10
            assert maxmass < 2e-10
            assert conditional_kl[0] < limit+0.1
            if h == 1024:
                rows.append(dict(degree=degree, h=h, rare_log_probability=logq,
                    label_KL=label_kl, label_KL_over_L_log_h=label_kl/(degree*math.log(h)),
                    plus_conditional_KL=conditional_kl[0], plus_conditional_KL_limit=limit,
                    minus_conditional_KL=conditional_kl[1]))
    return dict(status="PASS", kind="NUMERICAL-DIAGNOSTIC",
                continuous_mixture_cases=18, largest_chain_rule_error=maxchain,
                largest_source_tilt_label_half_error=maxmass, large_h_rows=rows,
                fixed_project_prior_counterexample_claimed=False)


def cap_sector(h, ell, degree, delta):
    x, _, _, tri, logz = sector(h, ell, degree, 384)
    alpha = ell+0.5
    z, w = roots_jacobi(384, alpha, 0)
    scale = (2-delta)/2
    xc = delta+scale*(1+z)
    logwc = np.log(w)+(alpha+1)*math.log(scale)+alpha*np.log(xc)-h*xc-logz
    bc = basis(xc, degree, alpha, h)
    qcap = solve_triangular(tri.T, bc.T, lower=True).T
    capgram = qcap.T@(np.exp(logwc)[:, None]*qcap)
    largest = float(eigh(capgram, eigvals_only=True)[-1])
    return largest


def monomial_failure(h, c, delta, alpha):
    degree = math.ceil(c*h)
    z, w = roots_jacobi(512, alpha, alpha)
    x = 1-z
    logden = logsumexp(np.log(w)-h*x+2*degree*np.log(x))
    # Integration on [0,delta] with its x^alpha endpoint weight built in.
    z, w = roots_jacobi(512, 0, alpha)
    scale = delta/2
    x = scale*(1+z)
    lognum = logsumexp(np.log(w)+(alpha+1)*math.log(scale)
                       +alpha*np.log(2-x)-h*x+2*degree*np.log(x))
    return float(lognum-logden), degree


def concentration_capacity():
    cases, maxratio = 0, 0.0
    fixed_rows = []
    delta = 0.75
    for h in [1, 4, 16, 64, 256]:
        for degree in range(7):
            capacity = max(cap_sector(h, ell, degree-ell, delta) for ell in range(degree+1))
            ceiling, cutoff = c_l(degree), h*delta
            bound = 1.0 if cutoff <= ceiling else math.exp(-cutoff+ceiling+ceiling*math.log(cutoff/ceiling))
            ratio = capacity/bound
            maxratio = max(maxratio, ratio)
            assert ratio <= 1+2e-7
            cases += 1
            if degree in [0, 2, 6] and h in [16, 64, 256]:
                fixed_rows.append(dict(h=h, degree=degree, capacity=capacity, analytic_bound=bound))
    matched = []
    for alpha, name in [(0.5, "SU2"), (-0.5, "U1_control")]:
        for h in [16, 64, 256, 512]:
            failure, degree = monomial_failure(h, 0.5, 0.5, alpha)
            rate = -failure/h
            target = 0.5-1-math.log(0.5)
            assert failure < 0
            if h == 512:
                assert abs(rate-target) < 0.03
            matched.append(dict(group=name, h=h, degree=degree,
                                log_failure=failure, negative_log_failure_over_h=rate,
                                proven_limit=target))
    return dict(status="PASS", kind="NUMERICAL-DIAGNOSTIC",
                actual_full_polynomial_concentration_eigenvalue_cases=cases,
                largest_capacity_to_analytic_bound_ratio=maxratio,
                fixed_degree_rows=fixed_rows, matching_degree_rows=matched,
                U1_control_uses_only_matching_Laplace_construction=True,
                generic_U1_MC1_bound_claimed=False)


def main():
    report = dict(status="PASS", packet="ETD34-message-capacity",
        baseline="258468b8b26108fbc62546e775164deda46e52c3",
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        numpy_version=np.__version__, scipy_version=scipy.__version__,
        seed=340812, thermal=thermal_check(), color_and_sources=colors_and_interference(),
        action_gram=action_gram_identities(), original_star=star_realization(),
        entropy=entropy_mixture(), capacity=concentration_capacity(),
        full_interacting_Wilson_Gibbs_sampling=False, Lean=False,
        rigorous_interval_bounds=False, external_independent_review=False)
    result = json.dumps(report, indent=2, ensure_ascii=False)+"\n"
    (HERE/"checks.json").write_text(result)
    print(result, end="")


if __name__ == "__main__":
    main()
