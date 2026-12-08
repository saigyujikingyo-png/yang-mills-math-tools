#!/usr/bin/env python3
"""Reproducible finite checks for TD2--TD6; NOT a Wilson Gibbs simulation.

The analytic proofs are in the adjacent manuscripts. These checks probe
geometry, noncommutative ordering, quotient topology and full 2D normalizers.
"""
from __future__ import annotations

import itertools as it
import json
import math
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path
import platform
import time

import mpmath as mp
import numpy as np
import scipy
from scipy.special import ive, logsumexp

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261208034)
I = np.array([1.0, 0.0, 0.0, 0.0])
RESULTS = {}


def qm(a, b):
    return np.r_[a[0] * b[0] - a[1:] @ b[1:],
                 a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def qi(a):
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def qp(seq):
    out = I.copy()
    for q in seq:
        out = qm(out, q)
    return out


def qu():
    q = RNG.normal(size=4)
    return q / np.linalg.norm(q)


def qe(scale):
    v = RNG.normal(size=3)
    v *= scale / max(np.linalg.norm(v), 1e-300)
    return np.r_[np.cos(scale), np.sinc(scale / np.pi) * v]


def distance(q, r=I):
    # atan2 is stable near both central points, unlike bare arccos.
    z = qm(q, qi(r))
    return float(np.arctan2(np.linalg.norm(z[1:]), z[0]))


class Lattice:
    def __init__(self, dims):
        self.dims = tuple(dims)
        self.d = len(dims)
        self.sites = list(it.product(*(range(n) for n in dims)))
        self.links = [(x, mu) for x in self.sites for mu in range(self.d)]
        self.faces = [(x, mu, nu) for x in self.sites
                      for mu, nu in it.combinations(range(self.d), 2)]
        self.fi = {p: j for j, p in enumerate(self.faces)}

    def shift(self, x, mu, step=1):
        y = list(x)
        y[mu] = (y[mu] + step) % self.dims[mu]
        return tuple(y)

    def boundary(self, p):
        x, mu, nu = p
        return [(x, mu), (self.shift(x, mu), nu),
                (self.shift(x, nu), mu), (x, nu)]

    def hol(self, u, p):
        e = self.boundary(p)
        return qp([u[e[0]], u[e[1]], qi(u[e[2]]), qi(u[e[3]])])

    def cube_faces(self, x, abc):
        out = []
        for a, b in it.combinations(abc, 2):
            c = next(v for v in abc if v != a and v != b)
            out += [(x, a, b), (self.shift(x, c), a, b)]
        return out


def run(name, f):
    start = time.perf_counter()
    value = f()
    value['elapsed_seconds'] = round(time.perf_counter() - start, 4)
    RESULTS[name] = value
    print(name + ': PASS ' + json.dumps(value, sort_keys=True), flush=True)


def stack_and_nested_geometry():
    faces = loops = compared_links = 0
    for dims in [(4, 4, 4, 4), (4, 6, 8, 10), (6, 4, 12, 14)]:
        lat = Lattice(dims)
        stack = [(x, 2, 3) for x in lat.sites
                 if x[2] == dims[2] - 1 and x[3] == dims[3] - 1]
        edges = [e for p in stack for e in lat.boundary(p)]
        assert len(edges) == len(set(edges)) == 4 * dims[0] * dims[1]
        faces += len(stack)
        all_boundary = set()
        R = (min(dims[2:]) - 2) // 2
        for y in it.product(range(dims[0]), range(dims[1])):
            for r in range(R + 1):
                lo, hi = -r - 1, r
                bd = []
                def vertex(a, b):
                    return (*y, a % dims[2], b % dims[3])
                for a in range(lo, hi):
                    bd += [(vertex(a, lo), 2), (vertex(a, hi), 2)]
                for b in range(lo, hi):
                    bd += [(vertex(lo, b), 3), (vertex(hi, b), 3)]
                assert len(bd) == 4 * (2 * r + 1)
                assert len(set(bd)) == len(bd)
                assert all_boundary.isdisjoint(bd)
                all_boundary.update(bd)
                interior = [vertex(a, b) for a in range(lo, hi)
                            for b in range(lo, hi)]
                assert len(set(interior)) == (2 * r + 1) ** 2
                assert sum(x[2:] == (dims[2] - 1, dims[3] - 1)
                           for x in interior) == 1
                loops += 1
        compared_links += len(all_boundary)
    return dict(lattices=3, disjoint_stack_faces=faces,
                nested_loops=loops, disjoint_loop_edges=compared_links)


def quaternion_face_bound():
    minimum_slack = 1e100
    max_gauge_error = 0.0
    for _ in range(1200):
        u = [qu() for _ in range(4)]
        v = [qu() for _ in range(4)]
        up = qp([u[0], u[1], qi(u[2]), qi(u[3])])
        vp = qp([v[0], v[1], qi(v[2]), qi(v[3])])
        du, dv = 1 - up[0], 1 + vp[0]
        cost = sum(float(np.sum((x - y) ** 2)) for x, y in zip(u, v))
        slack = cost - (1 - du - dv)
        assert slack >= -1e-12
        assert np.sum((up - vp) ** 2) <= 4 * cost + 1e-12
        minimum_slack = min(minimum_slack, slack)
        gauges = [qu() for _ in range(4)]
        ug = [qm(qm(gauges[0], u[0]), qi(gauges[1])),
              qm(qm(gauges[1], u[1]), qi(gauges[2])),
              qm(qm(gauges[3], u[2]), qi(gauges[2])),
              qm(qm(gauges[0], u[3]), qi(gauges[3]))]
        upg = qp([ug[0], ug[1], qi(ug[2]), qi(ug[3])])
        max_gauge_error = max(max_gauge_error,
                              float(np.linalg.norm(upg - qm(qm(gauges[0], up), qi(gauges[0])))))
    assert max_gauge_error < 2e-13
    return dict(pairs=1200, minimum_slack=minimum_slack,
                maximum_gauge_covariance_error=max_gauge_error)


def ordered_stokes():
    error = 0.0
    count = 0
    for L in range(1, 8):
        for scale in [0.001, 0.08, 1.1]:
            u = {((x, y), mu): qe(scale) for x in range(L + 1)
                 for y in range(L + 1) for mu in [0, 1]
                 if (mu == 0 and x < L) or (mu == 1 and y < L)}
            def path(word):
                x = y = 0
                product = I.copy()
                for mu in word:
                    product = qm(product, u[((x, y), mu)])
                    x += mu == 0
                    y += mu == 1
                return product
            word = [0] * L + [1] * L
            old = path(word)
            conjugates = []
            visited = []
            while any(word[j:j + 2] == [0, 1] for j in range(len(word) - 1)):
                j = next(j for j in range(len(word) - 1)
                         if word[j:j + 2] == [0, 1])
                prefix = path(word[:j])
                x, y = word[:j].count(0), word[:j].count(1)
                plaquette = qp([u[((x, y), 0)], u[((x + 1, y), 1)],
                                qi(u[((x, y + 1), 0)]), qi(u[((x, y), 1)])])
                conjugates.append(qm(qm(prefix, plaquette), qi(prefix)))
                visited.append((x, y))
                word[j:j + 2] = [1, 0]
            boundary = qm(old, qi(path(word)))
            exact = qp(conjugates)
            error = max(error, float(np.linalg.norm(boundary - exact)))
            assert len(set(visited)) == len(visited) == L * L
            assert distance(boundary) <= sum(map(distance, conjugates)) + 1e-11
            # Arbitrary central face signs commute through the exact ordering.
            signs = RNG.choice([-1, 1], len(conjugates))
            corrected = qp([s * q for s, q in zip(signs, conjugates)])
            error = max(error, float(np.linalg.norm(corrected - np.prod(signs) * boundary)))
            assert distance(corrected) <= sum(distance(s * q) for s, q in zip(signs, conjugates)) + 1e-11
            count += L * L
    assert error < 2e-12
    return dict(rectangles=21, exact_plaquette_swaps=count,
                maximum_ordered_identity_error=error)


def flat_twist_quotient_control():
    lat = Lattice((4, 4, 8, 8))
    M = 16
    u = {e: I.copy() for e in lat.links}
    v = {e: (np.array([0., 1., 0., 0.]) if e[1] == 2 and e[0][2] == 7
             else np.array([0., 0., 1., 0.]) if e[1] == 3 and e[0][3] == 7
             else I.copy()) for e in lat.links}
    for p in lat.faces:
        sign = -1 if p[1:] == (2, 3) and p[0][2:] == (7, 7) else 1
        assert np.linalg.norm(sign * lat.hol(v, p) - I) < 1e-13
    # Four independent endpoint site gauges test covariance of actual flat pairs.
    min_projected_cost = float('inf')
    for _ in range(4):
        gu = {x: qu() for x in lat.sites}
        gv = {x: qu() for x in lat.sites}
        cost = 0.0
        for e in lat.links:
            x, mu = e
            a = qm(qm(gu[x], u[e]), qi(gu[lat.shift(x, mu)]))
            b = qm(qm(gv[x], v[e]), qi(gv[lat.shift(x, mu)]))
            d = distance(a, b)
            cost += min(d, math.pi - d) ** 2
        min_projected_cost = min(min_projected_cost, cost)
        assert cost >= math.pi ** 2 * M / 768 - 1e-10
    return dict(original_4d_corrected_flat_faces=len(lat.faces),
                independent_endpoint_gauge_pairs=4,
                minimum_sampled_projected_cost=min_projected_cost,
                theorem_intrinsic_lower_bound=math.pi ** 2 * M / 768,
                scope='No numerical minimization over gauges; deterministic theorem covers the infimum.')


def closed_cochain_components():
    lat = Lattice((4, 4, 4, 4))
    cubes = [list(map(lat.fi.__getitem__, lat.cube_faces(x, abc)))
             for x in lat.sites for abc in it.combinations(range(4), 3)]
    adj = [set() for _ in lat.faces]
    for faces in cubes:
        for a in faces:
            adj[a].update(b for b in faces if b != a)
    assert max(map(len, adj)) <= 20
    stack = np.array([p[1:] == (2, 3) and p[0][2:] == (3, 3)
                      for p in lat.faces], dtype=int)
    tested_components = target_components = 0
    for density in [0.0, 0.003, 0.02, 0.1, 0.5]:
        for _ in range(8):
            lam = {e: int(RNG.random() < density) for e in lat.links}
            alpha = np.array([(int(stack[j]) + sum(lam[e] for e in lat.boundary(p))) % 2
                              for j, p in enumerate(lat.faces)])
            assert all(sum(alpha[j] for j in c) % 2 == 0 for c in cubes)
            todo = set(np.flatnonzero(alpha).tolist())
            found_target = False
            while todo:
                root = min(todo)
                todo.remove(root)
                component = {root}
                queue = deque([root])
                while queue:
                    p = queue.popleft()
                    for q in adj[p] & todo:
                        todo.remove(q)
                        component.add(q)
                        queue.append(q)
                assert all(sum(j in component for j in c) % 2 == 0 for c in cubes)
                flux = defaultdict(int)
                for j in component:
                    x, mu, nu = lat.faces[j]
                    if (mu, nu) == (2, 3):
                        flux[x[:2]] ^= 1
                values = [flux[y] for y in it.product(range(4), repeat=2)]
                assert len(set(values)) == 1
                if values[0] == 1:
                    found_target = True
                    target_components += 1
                    assert len(component) >= 16
                tested_components += 1
            assert found_target
    return dict(cohomologous_backgrounds=40, tested_closed_components=tested_components,
                target_components=target_components, target_systole=16,
                maximum_dual_adjacency_degree=max(map(len, adj)))


def finite_entropy_and_subcoupling():
    min_slack = float('inf')
    for _ in range(160):
        # Intentionally interacting finite feature arrays, not a Wilson sample.
        mu = RNG.random(64) + 0.01
        mu /= mu.sum()
        source = np.exp(RNG.normal(size=64))
        rho = mu * source
        rho /= rho.sum()
        deficits = RNG.random((64, 9))
        X = deficits.sum(axis=1) * 1.7
        H = float(np.sum(rho * np.log(rho / mu)))
        logmgf = float(logsumexp(np.log(mu) + X))
        slack = H + logmgf - float(rho @ X)
        assert slack >= -1e-13
        min_slack = min(min_slack, slack)
    mass_checks = 0
    c0 = [Fraction(1, 7), Fraction(2, 7), Fraction(4, 7)]
    c1 = [Fraction(2, 5), Fraction(3, 5)]
    for numerator in range(1, 30):
        p0 = Fraction(numerator, 30)
        p1 = 1 - p0
        pmin = min(p0, p1)
        marginal0 = [sum(pmin * x * y for y in c1) for x in c0]
        marginal1 = [sum(pmin * y * x for x in c0) for y in c1]
        assert all(x <= p0 * z for x, z in zip(marginal0, c0))
        assert all(x <= p1 * z for x, z in zip(marginal1, c1))
        mass = sum(marginal0) + sum(marginal1)
        assert mass == 2 * pmin == 1 - abs(p0 - p1)
        mass_checks += 1
    return dict(nonproduct_entropy_examples=160, minimum_variational_slack=min_slack,
                exact_rational_maximal_subcouplings=mass_checks,
                scope='Finite algebra checks; no Gibbs or original-law probability estimate inferred.')


def exact_haar_characters_and_bias():
    mp.mp.dps = 70
    x, weights = np.polynomial.legendre.leggauss(350)
    theta = (x + 1) * np.pi / 2
    weights = weights * np.pi / 2
    maximum_coef_error = maximum_handle_error = maximum_ward_error = 0.0
    coefficient_checks = handle_checks = 0
    for n in range(1, 31):
        chi = np.sin(n * theta) / np.sin(theta)
        moment = float(weights @ (chi * (np.pi - theta) * np.sin(theta) / np.pi))
        maximum_handle_error = max(maximum_handle_error, abs(moment - 1 / n))
        handle_checks += 1
        for beta in [0.2, 1.0, 5.0, 25.0, 64.0]:
            scaled_w = np.exp(beta * (np.cos(theta) - 1))
            observed = float(weights @ (2 / np.pi * np.sin(theta) ** 2 * scaled_w * chi))
            expected = 2 * n * float(ive(n, beta)) / beta
            maximum_coef_error = max(maximum_coef_error, abs(observed - expected))
            coefficient_checks += 1
    assert maximum_coef_error < 1e-12
    assert maximum_handle_error < 1e-12
    for beta in [0.2, 1.0, 5.0, 25.0, 64.0]:
        density = weights * 2 / np.pi * np.sin(theta) ** 2 * np.exp(beta * (np.cos(theta) - 1))
        density /= density.sum()
        mean = float(density @ np.cos(theta))
        ward = 3 * mean - beta * float(density @ np.sin(theta) ** 2)
        maximum_ward_error = max(maximum_ward_error, abs(ward))
    assert maximum_ward_error < 2e-11
    turan_checks = 0
    for beta in [mp.mpf('0.2'), mp.mpf(1), mp.mpf(8), mp.mpf(64), mp.mpf(512)]:
        r = mp.besseli(2, beta) / mp.besseli(1, beta)
        assert r < mp.exp(-mp.asinh(3 / (2 * beta)))
        for n in range(1, 41):
            assert mp.besseli(n, beta) ** 2 > mp.besseli(n - 1, beta) * mp.besseli(n + 1, beta)
            a = mp.besseli(n, beta) / mp.besseli(1, beta)
            assert a <= r ** (n - 1) * (1 + mp.mpf('1e-65'))
            turan_checks += 1
    one_cell = []
    for beta in [mp.mpf('0.5'), mp.mpf(2), mp.mpf(8)]:
        r = mp.besseli(2, beta) / mp.besseli(1, beta)
        J = max(16, int(mp.ceil(150 / -mp.log(r))))
        coeff = [mp.besseli(n, beta) / mp.besseli(1, beta) for n in range(1, J + 1)]
        f0 = 2 * mp.besseli(1, beta) / beta
        plus = mp.fsum(coeff)
        minus = mp.fsum(((-1) ** (n - 1)) * a for n, a in enumerate(coeff, 1))
        tail = r ** J / (1 - r)
        expected_plus = (mp.exp(beta) - mp.besseli(0, beta)) / (beta * f0)
        expected_minus = (mp.besseli(0, beta) - mp.exp(-beta)) / (beta * f0)
        assert abs(plus - expected_plus) <= tail + mp.mpf('1e-65')
        assert abs(minus - expected_minus) <= tail + mp.mpf('1e-65')
        one_cell.append(dict(beta=float(beta), terms=J, geometric_tail=str(tail)))
    rows = []
    for beta in [mp.mpf(4), mp.mpf(8), mp.mpf(16), mp.mpf(32), mp.mpf(128), mp.mpf(512)]:
        N, A = int(beta), int(beta) ** 2
        r = mp.besseli(2, beta) / mp.besseli(1, beta)
        J = max(16, int(mp.ceil(150 / (-A * mp.log(r)))))
        coeff = [(mp.besseli(n, beta) / mp.besseli(1, beta)) ** A for n in range(1, J + 1)]
        numerator = mp.fsum(a for n, a in enumerate(coeff, 1) if n % 2 == 0)
        denominator = mp.fsum(a for n, a in enumerate(coeff, 1) if n % 2 == 1)
        bias = numerator / denominator
        tail = r ** (A * J) / (1 - r ** A)
        upper = r ** A / (1 - r ** (2 * A))
        universal = mp.exp(-A * mp.asinh(3 / (2 * beta))) / (1 - mp.exp(-2 * A * mp.asinh(3 / (2 * beta))))
        assert bias <= upper * (1 + mp.mpf('1e-60'))
        assert upper < universal
        rows.append(dict(beta=float(beta), N=N, faces=A,
                         log10_bias=mp.nstr(mp.log10(bias), 18),
                         log10_universal_upper=mp.nstr(mp.log10(universal), 18),
                         truncation_tail=mp.nstr(tail, 5), terms=J))
    return dict(character_coefficient_quadratures=coefficient_checks,
                handle_moment_quadratures=handle_checks,
                maximum_character_absolute_error=maximum_coef_error,
                maximum_handle_absolute_error=maximum_handle_error,
                maximum_sphere_Ward_residual=maximum_ward_error,
                high_precision_turan_checks=turan_checks,
                one_cell_handle_normalizer_controls=one_cell,
                full_torus_bias_controls=rows,
                note='One-cell handles check sewing only; main original tori have N>=4. Tails are analytic bounds evaluated with 70-digit arithmetic, not interval certificates.')


def explicit_asymptotic_radius():
    c = 8 / (3 * math.pi ** 3)
    rows = []
    for beta in [1e4, 1e6, 1e8, 1e10, 1e12]:
        area = beta ** 2
        epsilon = (6 * math.log(beta) + (area - 1) * math.log(16 / math.pi)
                   - 2 * (area + 1) * math.log(c) + 16 * area + 2 * math.log(2)) / (beta * area)
        accepted_mass_floor = 0.99
        max_side = int((accepted_mass_floor / (8 * epsilon)) ** 0.25)
        R = max(0, (max_side - 1) // 2)
        assert (2 * R + 1) ** 4 * epsilon <= accepted_mass_floor / 8
        bound = math.pi ** 2 * accepted_mass_floor / 32 * math.log(2 * R + 3)
        rows.append(dict(beta=beta, actual_R1_epsilon_upper=epsilon,
                         admissible_radius=R, canonical_geodesic_lower_bound=bound))
    assert all(rows[j + 1]['canonical_geodesic_lower_bound'] > rows[j]['canonical_geodesic_lower_bound']
               for j in range(len(rows) - 1))
    return dict(rows=rows, interpretation='Exact finite constants substituted; no high-beta lattice was generated.')


if __name__ == '__main__':
    started = time.perf_counter()
    run('stack_and_nested_geometry', stack_and_nested_geometry)
    run('quaternion_face_bound', quaternion_face_bound)
    run('ordered_stokes', ordered_stokes)
    run('flat_twist_quotient_control', flat_twist_quotient_control)
    run('closed_cochain_components', closed_cochain_components)
    run('finite_entropy_and_subcoupling', finite_entropy_and_subcoupling)
    run('exact_haar_characters_and_bias', exact_haar_characters_and_bias)
    run('explicit_asymptotic_radius', explicit_asymptotic_radius)
    report = dict(status='PASS', seed=20261208034, actual_wilson_gibbs_sampling=False,
                  formal_verification=False, external_model_review=False,
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  mpmath=mp.__version__, elapsed_seconds=round(time.perf_counter() - started, 4),
                  checks=RESULTS)
    path = ROOT / 'checks.json'
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print('ALL CHECKS PASS; wrote ' + str(path), flush=True)
