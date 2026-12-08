"""PG exact geometry / rational bridge checks / continuous quadratures.

No Gibbs sampling. Finite state controls verify identities, not the Wilson
occupation claim. The 4D incidence and action checks use exact quaternions.
Continuous diagnostics use floating point with analytic series-tail envelopes.
"""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json
import math
import random

import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parent
RNG = random.Random(2026120857)
COUNTS = {}


def check(ok, label):
    if not ok:
        raise AssertionError(label)
    COUNTS[label] = COUNTS.get(label, 0) + 1


I = (F(1), F(0), F(0), F(0))
MINUS = tuple(-x for x in I)
VP = (F(-1, 2), F(1, 2), F(1, 2), F(1, 2))
VM = (F(-1, 2), F(-1, 2), F(-1, 2), F(-1, 2))


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def qmul(a, b):
    if a == I:
        return b
    if b == I:
        return a
    x, y, z, t = a
    w, p, q, r = b
    return (x*w-y*p-z*q-t*r, x*p+y*w+z*r-t*q,
            x*q-y*r+z*w+t*p, x*r+y*q-z*p+t*w)


def qdot(a, b):
    return sum((x*y for x, y in zip(a, b)), F(0))


def rational_unit():
    v = [RNG.randint(-3, 3) for _ in range(3)]
    n = sum(x*x for x in v)
    return (F(1-n, 1+n), *(F(2*x, 1+n) for x in v))


def shift(x, axis, amount, shape):
    y = list(x)
    y[axis] = (y[axis] + amount) % shape[axis]
    return tuple(y)


def face_edges(x, mu, nu, shape):
    return [((x, mu), False),
            ((shift(x, mu, 1, shape), nu), False),
            ((shift(x, nu, 1, shape), mu), True),
            ((x, nu), True)]


def real_face(edges, field):
    value = I
    for edge, inverse in edges:
        u = field.get(edge, I)
        value = qmul(value, qconj(u) if inverse else u)
    return value[0]


def geometry_checks():
    reports = []
    centers4 = [(0, 0), (4, 0), (0, 4), (4, 4)]
    for w, n0, centers in [(1, 4, centers4[:1]), (2, 8, centers4[:2]),
                           (3, 8, centers4), (6, 16, centers4),
                           (8, 16, centers4)]:
        shape = (n0, 8, 4, 8)
        retained = {((t, a, 0, b), 2): (j, t)
                    for j, (a, b) in enumerate(centers) for t in range(w+1)}
        fixed = {}
        for (x, axis), (_, t) in retained.items():
            neighbors = [I, MINUS, I, MINUS] if 0 < t < w else [I, MINUS, VP, VM]
            for (transverse, sign), value in zip([(1, 1), (1, -1), (3, 1), (3, -1)], neighbors):
                edge = (shift(x, transverse, sign, shape), 2)
                check(edge not in retained and edge not in fixed, "disjoint_frozen_side_stencils")
                fixed[edge] = value
            check(sum((v[0] for v in neighbors), F(0)) == (0 if 0 < t < w else -1),
                  "interior_or_cap_scalar_cancellation")
            check(all(sum((v[i] for v in neighbors), F(0)) == 0 for i in range(1, 4)),
                  "interior_or_cap_vector_cancellation")
        affected, side, frozen = [], [], set()
        total = 0
        incidence = {e: 0 for e in retained}
        shared = 0
        for x in product(*(range(n) for n in shape)):
            for mu, nu in combinations(range(4), 2):
                total += 1
                edges = face_edges(x, mu, nu, shape)
                private = [e for e, _ in edges if e in retained]
                if not private:
                    continue
                check(len(private) <= 2, "all_original_face_retained_incidence")
                affected.append(edges)
                for e in private:
                    incidence[e] += 1
                frozen.update(e for e, _ in edges if e not in retained)
                if len(private) == 2:
                    shared += 1
                    p, q = [retained[e] for e in private]
                    check((mu, nu) == (0, 2) and p[0] == q[0] and abs(p[1]-q[1]) == 1,
                          "shared_faces_are_exact_chain_faces")
                if (mu, nu) in [(1, 2), (2, 3)] and 0 < retained[private[0]][1] < w:
                    side.append(edges)
        m = len(centers)
        check(all(n == 6 for n in incidence.values()), "all_six_faces_retained")
        check(len(affected) == m*(5*w+6), "exact_affected_face_count")
        check(shared == m*w, "exact_two_variable_face_count")
        check(len(side) == 4*m*(w-1), "distinct_interior_energy_faces")
        check(len(frozen) <= m*(14*w+18), "frozen_link_occurrence_price")
        for trial in range(8):
            field = dict(fixed)
            field.update({e: rational_unit() for e in retained})
            check(all(qdot(u, u) == 1 for u in field.values()), "exact_unit_quaternions")
            action = sum((real_face(edges, field) for edges in affected), F(0))
            chain = sum((qdot(field[((t, a, 0, b), 2)], field[((t+1, a, 0, b), 2)])
                         for a, b in centers for t in range(w)), F(0))
            check(action == chain, "full_original_conditional_action_equals_rotor")
            check(sum((1-real_face(e, field) for e in side), F(0)) == 4*m*(w-1),
                  "invariant_side_energy_cost_exact")
            if trial == 0:
                vertices = {v for edges in affected for (v, _), _ in edges}
                vertices.update(shift(v, axis, 1, shape)
                                for edges in affected for (v, axis), _ in edges)
                gauge = {v: rational_unit() for v in vertices}
                gauged = {}
                for edges in affected:
                    for e, _ in edges:
                        v, axis = e
                        gauged[e] = qmul(qmul(gauge[v], field.get(e, I)),
                                         qconj(gauge[shift(v, axis, 1, shape)]))
                for edges in affected:
                    check(real_face(edges, gauged) == real_face(edges, field),
                          "exact_original_face_gauge_invariance")
        reports.append({"shape": shape, "w": w, "M": m,
                        "all_original_faces_enumerated": total,
                        "affected_faces": len(affected), "frozen_links_L": len(frozen)})
    return reports


def mm(a, b):
    return [[sum((a[i][h]*b[h][j] for h in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def mpow(a, k):
    b = [[F(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(k):
        b = mm(b, a)
    return b


def det(a):
    if not a:
        return F(1)
    a = [row[:] for row in a]
    value = F(1)
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            value = -value
        p = a[j][j]
        value *= p
        for i in range(j+1, len(a)):
            ratio = a[i][j]/p
            for h in range(j+1, len(a)):
                a[i][h] -= ratio*a[j][h]
    return value


def build(joint):
    nx, ny = len(joint), len(joint[0])
    pxy = [[sum(joint[x][y]) for y in range(ny)] for x in range(nx)]
    signed = [[joint[x][y][0]-joint[x][y][1] for y in range(ny)] for x in range(nx)]
    px = [sum(row) for row in pxy]
    py = [sum(pxy[x][y] for x in range(nx)) for y in range(ny)]
    q = [[pxy[x][y]/px[x] for y in range(ny)] for x in range(nx)]
    t = [[signed[x][y]/px[x] for y in range(ny)] for x in range(nx)]
    qa = [[pxy[x][y]/py[y] for x in range(nx)] for y in range(ny)]
    ta = [[signed[x][y]/py[y] for x in range(nx)] for y in range(ny)]
    return px, py, mm(qa, q), mm(ta, t)


def cycle_data(pi, dmat, bmat, k, enumerate_paths=True):
    n = len(pi)
    c = [[abs(v) for v in row] for row in bmat]
    a = [[c[i][j]/dmat[i][j] for j in range(n)] for i in range(n)]
    sig = [[1 if bmat[i][j] >= 0 else -1 for j in range(n)] for i in range(n)]
    loss = [1-sum(row) for row in c]
    dk, bk, ck = mpow(dmat, k), mpow(bmat, k), mpow(c, k)
    amps = [sum((ck[i][z]**2/dk[i][z] for z in range(n)), F(0)) for i in range(n)]
    signed = [sum((bk[i][z]**2/dk[i][z] for z in range(n)), F(0)) for i in range(n)]
    kappas = [(x-y)/2 for x, y in zip(amps, signed)]
    paths = 0
    if enumerate_paths:
        root = [F(0)]*n
        negatives = [F(0)]*n
        marg = [[[F(0)]*n for _ in range(n)] for _ in range(2*k)]
        weighted = [[[F(0)]*n for _ in range(n)] for _ in range(2*k)]
        for vertices in product(range(n), repeat=2*k):
            paths += 1
            i, z = vertices[0], vertices[k]
            forward = vertices[:k+1]
            backward = (vertices[0], *reversed(vertices[k:]))
            nu = pi[i]/dk[i][z]
            for path in (forward, backward):
                for x, y in zip(path[:-1], path[1:]):
                    nu *= dmat[x][y]
            root[i] += nu
            edges = list(zip(vertices, (*vertices[1:], vertices[0])))
            amplitude, phase = nu, 1
            for x, y in edges:
                amplitude *= a[x][y]
                phase *= sig[x][y]
            neg = amplitude if phase < 0 else F(0)
            negatives[i] += neg
            for h, (x, y) in enumerate(edges):
                marg[h][x][y] += nu
                weighted[h][x][y] += neg
        for i in range(n):
            check(root[i] == pi[i], "long_cycle_exact_root_normalization")
            check(negatives[i]/pi[i] == kappas[i], "cycle_signed_endpoint_square_identity")
        for h, i, j in product(range(2*k), range(n), range(n)):
            check(marg[h][i][j] == pi[i]*dmat[i][j], "long_cycle_actual_edge_marginal")
            check(weighted[h][i][j] <= pi[i]*c[i][j], "long_cycle_weighted_congestion")
    check(sum(pi[i]*kappas[i] for i in range(n)) >=
          (1-2*k*sum(pi[i]*loss[i] for i in range(n))-sum(pi[i]*signed[i] for i in range(n)))/2,
          "averaged_cycle_occupation_lower_bound")
    ell = [loss[i]+kappas[i]/(2*k*k) for i in range(n)]
    residual = [[pi[i]*(F(i == j)-bmat[i][j]-(ell[i] if i == j else 0))
                 for j in range(n)] for i in range(n)]
    for sz in range(1, n+1):
        for subset in combinations(range(n), sz):
            check(det([[residual[i][j] for j in subset] for i in subset]) >= 0,
                  "long_cycle_coercivity_exact_PSD_minors")
    return kappas, paths


def finite_cycle_checks():
    total_paths = 0
    for case in range(18):
        entries = [[[RNG.randrange(1, 12) for _ in range(2)] for _ in range(3)]
                   for _ in range(3+(case % 2))]
        z = sum(sum(sum(v) for v in row) for row in entries)
        joint = [[[F(v, z) for v in pair] for pair in row] for row in entries]
        _, pi, d, b = build(joint)
        for k in [2, 3]:
            _, paths = cycle_data(pi, d, b, k)
            total_paths += paths
    eps = F(1, 100)
    q0 = [[F(1, 2), F(1, 2), 0], [0, F(1, 2), F(1, 2)], [F(1, 2), 0, F(1, 2)]]
    t0 = [[F(1, 2), F(1, 2), 0], [0, F(1, 2), F(1, 2)], [F(1, 2), 0, -F(1, 2)]]
    base = [[[(F((1-eps)*q0[i][j]+eps/3)+s*(1-eps)*t0[i][j])/6
              for s in [1, -1]] for j in range(3)] for i in range(3)]
    _, pi0, d0, b0 = build(base)
    g0 = 1-F(3, 4)*(1-eps)**2
    controls = []
    for k in [2, 3, 4]:
        kap, paths = cycle_data(pi0, d0, b0, k)
        total_paths += paths
        controls.append({"k": k, "kappa": [str(x) for x in kap]})
    for case in range(12):
        weights = [[[1+F(RNG.randrange(1, 20), 10000) for _ in range(2)]
                    for _ in range(3)] for _ in range(3)]
        z = sum(base[i][j][s]*weights[i][j][s] for i, j, s in product(range(3), range(3), range(2)))
        joint = [[[base[i][j][s]*weights[i][j][s]/z for s in range(2)]
                  for j in range(3)] for i in range(3)]
        ratio = max(v for row in weights for pair in row for v in pair)/min(
            v for row in weights for pair in row for v in pair)
        _, pi, d, b = build(joint)
        for i, j in product(range(3), repeat=2):
            check(ratio**-4*d0[i][j] <= d[i][j] <= ratio**4*d0[i][j],
                  "actual_marginal_transition_perturbation")
            check(abs(b[i][j]/d[i][j]-b0[i][j]/d0[i][j]) <= 2*ratio**3*(ratio**3-1),
                  "actual_phase_ratio_perturbation")
        for k in [2, 3, 4]:
            kp, _ = cycle_data(pi, d, b, k, False)
            k0, _ = cycle_data(pi0, d0, b0, k, False)
            for i in range(3):
                check(kp[i] >= ratio**(-12*k)*k0[i]-4*k*ratio**3*(ratio**3-1),
                      "phase_occupation_perturbation_exact")
        residual = [[pi[i]*(F(i == j)*(1-g0/ratio)-b[i][j])
                     for j in range(3)] for i in range(3)]
        for sz in range(1, 4):
            for subset in combinations(range(3), sz):
                check(det([[residual[i][j] for j in subset] for i in subset]) >= 0,
                      "conditional_gap_variational_perturbation_PSD")
    return {"random_positive_joint_laws": 18, "cycle_lengths": [4, 6, 8],
            "exact_enumerated_cycle_states": total_paths, "positive_phase_controls": controls,
            "positive_joint_reweightings": 12}


def haar_nodes(n):
    angles = np.arange(1, n+1)*math.pi/(n+1)
    return np.cos(angles), 2*np.sin(angles)**2/(n+1)


def kernel(beta, steps, c, cutoff=256):
    c = np.asarray(c)
    result = np.ones_like(c, dtype=float)
    older, old = np.ones_like(c), 2*c
    for n in range(2, cutoff+1):
        char = old
        coefficient = n*(ive(n, beta)/ive(1, beta))**steps
        result += coefficient*char
        older, old = old, 2*c*old-older
    return result


def heat(time, c, cutoff=128):
    c = np.asarray(c)
    result = np.ones_like(c, dtype=float)
    older, old = np.ones_like(c), 2*c
    for n in range(2, cutoff+1):
        result += n*math.exp(-(n*n-1)*time)*old
        older, old = old, 2*c*old-older
    return result


def tail_bound(beta, steps, cutoff):
    z = (beta/(beta+1.5))**steps
    # sum_{n=cutoff+1}^∞ n² z^(n-1), exact geometric upper envelope.
    n = cutoff+1
    return z**cutoff*(n*n/(1-z)+2*n*z/(1-z)**2+z*(1+z)/(1-z)**3)


def continuous_checks():
    c, weights = haar_nodes(512)
    normal_errors, convolution_errors = [], []
    for beta in [0.5, 1., 2., 4., 8., 16., 32.]:
        actual_z = 2*ive(1, beta)/beta
        quad_z = float(weights @ np.exp(beta*(c-1)))
        normal_errors.append(abs(actual_z-quad_z))
        check(abs(actual_z-quad_z) < 3e-14, "continuous_Haar_normalizer_quadrature")
    grid = np.linspace(-1, 1, 801)
    for beta in [1., 2., 8., 32., 128.]:
        w = max(1, int(beta/4))
        vals = kernel(beta, 2*w, grid)
        check(np.min(np.diff(vals)) > -2e-12, "full_Wilson_kernel_monotonicity_diagnostic")
        den = kernel(beta, 2*w, c)
        check(abs(float(weights @ den)-1) < 5e-12, "Wilson_kernel_probability_Haar_normalization")
        a2 = ive(2, beta)/ive(1, beta)
        check(abs(float(weights @ (den*c))-a2**(2*w)) < 5e-12,
              "Wilson_kernel_fundamental_mean_quadrature")
        h = float(weights @ np.sqrt(np.maximum(den*den[::-1], 0)))
        check(h <= math.sqrt(1-a2**(4*w))+2e-11, "continuous_affinity_bound")
    u, wu = haar_nodes(120)
    v, wv = leggauss(100)
    for beta, n, m, cosine in [(1., 1, 2, .3), (4., 2, 3, -.2), (8., 3, 4, .6),
                              (16., 4, 4, .1), (32., 8, 16, -.7), (64., 16, 16, .8)]:
        shifted = cosine*u[:, None]+math.sqrt(1-cosine*cosine)*np.sqrt(1-u*u)[:, None]*v
        integrated = float(wu @ (kernel(beta, n, u)* (kernel(beta, m, shifted) @ (wv/2))))
        exact_series = float(kernel(beta, n+m, cosine))
        err = abs(integrated-exact_series)
        convolution_errors.append(err)
        check(err < 3e-11, "continuous_exact_convolution_quadrature")
    heat_errors = []
    for beta in [16, 32, 64, 128, 256, 512]:
        w = beta//4
        err = float(np.max(np.abs(kernel(beta, w, grid)-heat(1/8, grid))))
        heat_errors.append({"beta": beta, "w": w, "sup_error": err,
                            "all_spin_tail_bound": tail_bound(beta, w, 256)})
    check(all(heat_errors[i+1]["sup_error"] < heat_errors[i]["sup_error"]
              for i in range(len(heat_errors)-1)), "Wilson_to_heat_uniform_limit_diagnostic")
    r = math.pi/32
    vr = 4/math.pi*(r/2-math.sin(2*r)/4)
    cr = math.cos(math.pi/4+2*r)
    cap_results = []
    for beta, w in [(4, 1), (16, 4), (64, 16), (256, 64)]:
        b = float((kernel(beta, 2*w, cr)-kernel(beta, 2*w, -cr))/2)
        lower = vr**3*b**4/float(kernel(beta, 4*w, 1.))
        check(lower > 0, "continuous_projective_cap_bound_positive")
        cap_results.append({"beta": beta, "w": w, "r": r, "row_lower_bound": lower})
    long_controls = []
    for beta, w, m in [(8, 2, 256), (32, 8, 256), (32, 8, 1024), (128, 32, 1024)]:
        a2 = float(ive(2, beta)/ive(1, beta))
        k = max(2, math.ceil(math.log(64*m)/(2*w*math.log1p(1.5/beta))))
        delta = math.exp(m/2*math.log1p(-a2**(4*w)))
        four = math.exp(m/2*math.log1p(-a2**(8*w)))
        z = (beta/(beta+1.5))**(2*w*k)
        e = (1+z)/(1-z)**3-1
        jstar = math.tanh(8/63)**2
        lower = (1-2*k*delta-jstar)/2
        check(z <= 1/(64*m)*(1+1e-12) and e <= 1/(8*m), "long_cycle_all_spin_endpoint_envelope")
        check(2*k*delta <= .25 and lower > 1/3, "actual_product_long_cycle_repair_parameters")
        long_controls.append({"beta": beta, "w": w, "M": m, "k": k,
                              "true_signed_gap": 1-a2**(2*w), "d_upper": delta,
                              "four_cycle_upper": four, "long_cycle_lower": lower,
                              "certified_row_loss": 1/(6*k*k),
                              "admitted_Omega": 1/(400*k),
                              "stable_neighborhood_row_loss": 1/(8*k*k)})
    return {"max_Haar_normalizer_absolute_error": max(normal_errors),
            "max_convolution_absolute_error": max(convolution_errors),
            "heat_limit_diagnostics": heat_errors, "projective_cap_lower_bounds": cap_results,
            "long_cycle_actual_conditional_controls": long_controls}


def main():
    geometry = geometry_checks()
    finite = finite_cycle_checks()
    continuous = continuous_checks()
    result = {"status": "PASS", "seed": 2026120857,
              "geometry": geometry, "finite_positive_joint_controls": finite,
              "continuous_diagnostics": continuous, "checks_by_kind": COUNTS,
              "total_assertions": sum(COUNTS.values()),
              "scope": "Exact rational 4D conditional geometry and finite bridge identities; continuous numerical quadratures; no interacting Wilson Gibbs simulation, no interval certificate, no Lean, no global magnetic-sector matching."}
    (ROOT / "checks.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
