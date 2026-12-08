#!/usr/bin/env python3
"""Deterministic ETD28 hidden-band geometry checks; not Wilson sampling."""
from __future__ import annotations

from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import math
import numpy as np


def qmul(a, b):
    return np.concatenate(([a[0]*b[0]-np.dot(a[1:], b[1:])],
                           a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])))


def qinv(a):
    return a * np.array([1., -1., -1., -1.])


def qprod(qs):
    q = np.array([1., 0., 0., 0.])
    for p in qs:
        q = qmul(q, p)
    return q


def run_case(N, l, w, seed):
    N = tuple(N)
    b = l+w
    assert min(N) >= 4 and N[0] % 2 == N[1] % 2 == 0
    assert 1 <= l < b <= N[3]-2 and w >= 2
    vertices = list(product(*(range(n) for n in N)))
    pairs = list(combinations(range(4), 2))
    triples = list(combinations(range(4), 3))
    M = N[0]*N[1]
    I = np.array([1., 0., 0., 0.])
    axis = np.array([2., -3., 4.])
    axis /= np.linalg.norm(axis)

    def step(x, mu):
        y = list(x)
        y[mu] = (y[mu]+1) % N[mu]
        return tuple(y)

    def edges(x, mu, nu):
        return [(x, mu), (step(x, mu), nu), (step(x, nu), mu), (x, nu)]

    def hidden(e):
        x, mu = e
        return mu == 2 and x[2] == N[2]-1 and l < x[3] < b

    def sigma(e):
        x, mu = e
        return int(mu == 2 and x[2] == N[2]-1 and x[3] >= b)

    def target(x, mu, nu):
        return int((mu, nu) == (2, 3) and x[2] == N[2]-1 and x[3] == N[3]-1)

    def cval(x, mu, nu):
        return target(x, mu, nu) ^ (sum(sigma(e) for e in edges(x, mu, nu)) % 2)

    U = {}
    for x in vertices:
        for mu in range(4):
            if mu == 2 and x[2] == N[2]-1:
                theta = math.pi*min(w, max(0, x[3]-l))/w
                U[x, mu] = np.concatenate(([math.cos(theta)], axis*math.sin(theta)))
            else:
                U[x, mu] = I.copy()

    counts = dict(cochain_faces=0, cubes=0, planes=0, retained_links=0,
                  floating_faces=0, gauge_orbit_links=0)
    support = 0
    for x in vertices:
        for mu, nu in pairs:
            c = cval(x, mu, nu)
            expected = int((mu, nu) == (2, 3) and x[2] == N[2]-1 and x[3] == b-1)
            assert c == expected
            assert not c or any(hidden(e) for e in edges(x, mu, nu))
            support += c
            counts['cochain_faces'] += 1
        for a, d, e in triples:
            dc = (cval(x, d, e)+cval(step(x, a), d, e)
                  +cval(x, a, e)+cval(step(x, d), a, e)
                  +cval(x, a, d)+cval(step(x, e), a, d)) % 2
            assert dc == 0
            counts['cubes'] += 1
    assert support == M
    for mu, nu in pairs:
        comp = [j for j in range(4) if j not in (mu, nu)]
        for z in product(*(range(N[j]) for j in comp)):
            parity = 0
            for a in range(N[mu]):
                for d in range(N[nu]):
                    x = [0]*4
                    x[mu], x[nu] = a, d
                    for j, val in zip(comp, z):
                        x[j] = val
                    parity ^= cval(tuple(x), mu, nu)
            assert parity == int((mu, nu) == (2, 3))
            counts['planes'] += 1

    for e, q in U.items():
        if not hidden(e):
            assert np.max(np.abs(q - (-1)**sigma(e)*I)) < 2e-15
            assert np.max(np.abs(np.outer(q, q)-np.outer(I, I))) < 2e-15
            counts['retained_links'] += 1

    def face_trace(F, x, mu, nu, m):
        q = qprod([F[x, mu], F[step(x, mu), nu],
                   qinv(F[step(x, nu), mu]), qinv(F[x, nu])])
        return (-1)**(m*target(x, mu, nu))*q[0]

    # Independent common local gauge change preserves orbit relation and traces.
    rng = np.random.default_rng(seed)
    G = {}
    for x in vertices:
        g = rng.normal(size=4)
        G[x] = g/np.linalg.norm(g)
    Ug, I_g = {}, {}
    for x in vertices:
        for mu in range(4):
            Ug[x, mu] = qprod([G[x], U[x, mu], qinv(G[step(x, mu)])])
            I_g[x, mu] = qprod([G[x], qinv(G[step(x, mu)])])
            if not hidden((x, mu)):
                assert np.max(np.abs(Ug[x, mu] - (-1)**sigma((x, mu))*I_g[x, mu])) < 2e-15
                counts['gauge_orbit_links'] += 1

    cos_step = math.cos(math.pi/w)
    total_deficit = 0.
    nonzero_faces = 0
    maximum_error = 0.
    for x in vertices:
        for mu, nu in pairs:
            in_band = (mu, nu) == (2, 3) and x[2] == N[2]-1 and l <= x[3] < b
            expected = cos_step if in_band else 1.
            raw = face_trace(U, x, mu, nu, 1)
            gauged = face_trace(Ug, x, mu, nu, 1)
            zero = face_trace(I_g, x, mu, nu, 0)
            err = max(abs(raw-expected), abs(gauged-expected), abs(zero-1.))
            assert err < 4e-14
            maximum_error = max(maximum_error, err)
            total_deficit += 1.-raw
            nonzero_faces += int(in_band)
            counts['floating_faces'] += 3
    assert nonzero_faces == M*w
    target_sum = M*w*(1.-cos_step)
    assert abs(total_deficit-target_sum) < 1e-10
    assert 2*M/w <= target_sum+1e-12 <= math.pi**2*M/(2*w)+1e-12
    return dict(periods=N, lower=l, width=w, counts=counts,
                nonzero_faces=nonzero_faces, cochain_support=support,
                maximum_deficit=1.-cos_step, total_deficit=target_sum,
                max_quaternion_face_error=maximum_error)


def spectral_identity(seed=20261208, n=300):
    rng = np.random.default_rng(seed)
    max_error = 0.
    for _ in range(n):
        u, v, a, b = rng.normal(size=(4, 4))
        u, v, a, b = [q/np.linalg.norm(q) for q in (u, v, a, b)]
        R = np.column_stack([qprod([a, np.eye(4)[:, j], b]) for j in range(4)])
        X = 2/math.sqrt(3)*(np.outer(u, u)-np.eye(4)/4)
        Y = 2/math.sqrt(3)*(np.outer(v, v)-np.eye(4)/4)
        W = u @ R @ v
        left = np.sum((X-R @ Y @ R.T)**2)
        right = 8/3*(1.-W*W)
        assert abs(left-right) < 1e-13
        assert right <= 16/3*(1.-W)+1e-13
        max_error = max(max_error, abs(left-right))
    return dict(cases=n, max_error=max_error)


def main():
    cases = [((4, 4, 4, 8), 1, 2), ((4, 4, 4, 8), 1, 4),
             ((4, 6, 5, 12), 1, 3), ((4, 6, 5, 12), 1, 8),
             ((6, 4, 6, 16), 1, 5), ((6, 4, 6, 16), 1, 12)]
    results = [run_case(*case, seed=92831+i) for i, case in enumerate(cases)]
    totals = {k: sum(r['counts'][k] for r in results) for k in results[0]['counts']}
    summary = dict(status='PASS', baseline='09a6e00cb4e0a00bf80f17fb86662e703b468a88',
                   scope='Exact binary incidence; floating continuous SU2 geometry; no Gibbs sample.',
                   totals=totals, cases=results, spectral_identity=spectral_identity())
    here = Path(__file__).resolve().parent
    summary['script_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    output = json.dumps(summary, indent=2)
    (here/'topology_checks.json').write_text(output+'\n')
    print(output)


if __name__ == '__main__':
    main()
