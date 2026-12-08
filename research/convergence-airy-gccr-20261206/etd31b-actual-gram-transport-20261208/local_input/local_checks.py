#!/usr/bin/env python3
"""Deterministic diagnostics for LOCAL-NONCOMMUTATION.md; no Wilson Gibbs sampler."""
from __future__ import annotations
import itertools
import json
import math
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.special import ive, roots_jacobi, roots_legendre

RNG = np.random.default_rng(2026120831)


def unit(n=1):
    q = RNG.normal(size=(n, 4))
    return q / np.linalg.norm(q, axis=1)[:, None]


def mul(a, b):
    a, b = np.asarray(a), np.asarray(b)
    real = a[..., 0]*b[..., 0] - np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    imag = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([real[..., None], imag], axis=-1)


def inv(a):
    return np.asarray(a)*np.array([1., -1., -1., -1.])


def comm(a, b):
    return mul(mul(mul(a, b), inv(a)), inv(b))


def coeff(h):
    if h == 0:
        return 1/4, 0., 1/24, 0., 0.
    r = np.array([ive(k, h)/ive(1, h) for k in range(2, 6)])
    return r[0]/h, r[1], r[1]/h**2, r[2]/h, r[3]


def moment(K, n, h):
    a, b, c0, c1, c2 = coeff(h)
    t = np.trace(K)
    u = n @ K @ n
    v = n @ K @ K @ n
    return a*t+b*u, c0*(t*t+2*np.trace(K@K))+2*c1*(t*u+2*v)+c2*u*u


def quad_moment(K, n, h):
    # Independent product quadrature: radial S3 Haar times S2 polar quadrature.
    mat = np.column_stack([n, np.eye(4)[:, :3]])
    if abs(np.linalg.det(mat)) < 1e-7:
        mat = np.column_stack([n, RNG.normal(size=(4, 3))])
    Q, _ = np.linalg.qr(mat)
    if Q[:, 0] @ n < 0:
        Q[:, 0] *= -1
    t, wt = roots_jacobi(256, .5, .5)
    z, wz = roots_legendre(8)
    phi = np.arange(12)*2*np.pi/12
    sphere = np.array([[np.sqrt(1-z0*z0)*np.cos(p), np.sqrt(1-z0*z0)*np.sin(p), z0]
                       for z0 in z for p in phi])
    wa = np.repeat(wz/24, 12)
    coords = np.concatenate([np.broadcast_to(t[:, None, None], (len(t), len(sphere), 1)),
                             np.sqrt(1-t*t)[:, None, None]*sphere[None, :, :]], axis=2)
    points = coords @ Q.T
    values = np.einsum('tai,ij,taj->ta', points, K, points)
    weights = wt*np.exp(h*(t-1))
    weights /= weights.sum()
    return np.array([weights @ (values @ wa), weights @ ((values*values) @ wa)])


def plaq_links(x, mu, nu, dims):
    def shift(y, d):
        z = list(y); z[d] = (z[d]+1) % dims[d]; return tuple(z)
    return [(x, mu, False), (shift(x, mu), nu, False),
            (shift(x, nu), mu, True), (x, nu, True)]


def private(x, dims):
    xa, xb = list(x), list(x)
    xa[1] = (xa[1]+1) % dims[1]
    xb[3] = (xb[3]+1) % dims[3]
    return (tuple(xa), 0), (tuple(xb), 2)


def geometry():
    report = []
    for dims in [(4,)*4, (5, 6, 7, 8), (8,)*4, (9, 10, 11, 12)]:
        xs = list(itertools.product(*(range(0, 4*(d//4), 4) for d in dims)))
        owners = {e: j for j, x in enumerate(xs) for e in private(x, dims)}
        assert len(owners) == 2*len(xs)
        degrees = {e: 0 for e in owners}
        faces = 0
        for x in itertools.product(*(range(d) for d in dims)):
            for mu in range(4):
                for nu in range(mu+1, 4):
                    links = [(y, d) for y, d, _ in plaq_links(x, mu, nu, dims)]
                    hit = [e for e in links if e in owners]
                    assert len(hit) <= 1
                    for e in hit:
                        degrees[e] += 1
                    faces += 1
        assert set(degrees.values()) == {6}
        for j, x in enumerate(xs):
            for mu, nu in [(0, 1), (2, 3)]:
                hit = [owners[(y, d)] for y, d, _ in plaq_links(x, mu, nu, dims) if (y, d) in owners]
                assert hit == [j]
        report.append(dict(dims=dims, cells=len(xs), original_faces_checked=faces,
                           private_links=len(owners), private_link_degree=6))
    return report


def conditional_action():
    # Original plaquette action, random exterior and arbitrary center corrections.
    dims = (4,)*4
    sites = list(itertools.product(range(4), repeat=4))
    links = {(x, d): q for (x, d), q in zip(itertools.product(sites, range(4)), unit(4*len(sites)))}
    x = (0, 0, 0, 0)
    ea, eb = private(x, dims)
    incident = []
    for y in sites:
        for mu in range(4):
            for nu in range(mu+1, 4):
                p = plaq_links(y, mu, nu, dims)
                keys = {(v, d) for v, d, _ in p}
                if ea in keys or eb in keys:
                    assert not (ea in keys and eb in keys)
                    incident.append((p, RNG.choice([-1, 1])*RNG.uniform(0., 7.)))
    def action(a, b):
        ll = dict(links); ll[ea] = a; ll[eb] = b
        total = 0.
        for p, weight in incident:
            q = np.array([1., 0., 0., 0.])
            for y, d, inverted in p:
                u = ll[(y, d)]
                q = mul(q, inv(u) if inverted else u)
            total += weight*q[0]
        return total
    identity = np.array([1., 0., 0., 0.])
    ha = np.array([(action(e, identity)-action(-e, identity))/2 for e in np.eye(4)])
    hb = np.array([(action(identity, e)-action(identity, -e))/2 for e in np.eye(4)])
    maxerr = 0.
    for a, b in zip(unit(100), unit(100)):
        maxerr = max(maxerr, abs(action(a, b)-ha@a-hb@b))
    assert maxerr < 1e-11
    assert np.linalg.norm(ha) <=42+1e-12 and np.linalg.norm(hb) <=42+1e-12
    return dict(samples=100, incident_original_faces=len(incident), max_factorization_error=maxerr,
                beta_max=7., staple_norms=[float(np.linalg.norm(ha)), float(np.linalg.norm(hb))])


def adjoint(q):
    basis = np.column_stack([np.zeros(3), np.eye(3)])
    return np.stack([mul(mul(q, v), inv(q))[1:] for v in basis], axis=1)


def main():
    hs = np.r_[0., np.geomspace(1e-6, 1e6, 300)]
    cs = np.array([coeff(h) for h in hs])
    a, b, c0, c1, c2 = cs.T
    assert np.all(np.diff(a) <= 2e-14)
    assert np.all(c0 <= a*a+2e-14)
    assert np.all(c1 <= a*b+2e-14)
    assert np.all(c2 <= b*b+2e-14)
    assert np.max(abs(4*a+b-1)) < 2e-13
    quadratic_ratio = 0.
    for _ in range(3000):
        h = 10**RNG.uniform(-5, 5)
        n = unit()[0]
        V = RNG.normal(size=(4, RNG.integers(1, 5)))
        K = V @ V.T
        m1, m2 = moment(K, n, h)
        quadratic_ratio = max(quadratic_ratio, m2/m1**2)
        assert m2 <= 3*m1*m1*(1+2e-12)
    quad_err = 0.
    quad_count = 0
    for h in [0., .01, .3, 2., 12., 100., 1000.]:
        for _ in range(3):
            n = unit()[0]
            V = RNG.normal(size=(4, 3)); K = V @ V.T
            expected = np.array(moment(K, n, h))
            observed = quad_moment(K, n, h)
            error = np.max(abs(observed-expected)/(1+abs(expected)))
            quad_err = max(quad_err, error); quad_count += 1
            assert error < 2e-10
    comm_err = anchor_err = gauge_err = 0.
    for a_q, b_q, g in zip(unit(2000), unit(2000), unit(2000)):
        aa, bb = a_q[1:], b_q[1:]
        N = 2*np.linalg.norm(np.cross(aa, bb))**2
        comm_err = max(comm_err, abs(N-(1-comm(a_q, b_q)[0])))
        A, B = adjoint(a_q), adjoint(b_q)
        H = (np.eye(3)-A).T@(np.eye(3)-A)+(np.eye(3)-B).T@(np.eye(3)-B)
        L = aa@aa+bb@bb
        kappa = 4*N/(L+np.sqrt(max(0., L*L-2*N)))
        anchor_err = max(anchor_err, abs(np.linalg.eigvalsh(H)[0]-kappa))
        assert kappa+2e-12 >= N
        ag, bg = mul(mul(g, a_q), inv(g)), mul(mul(g, b_q), inv(g))
        gauge_err = max(gauge_err, abs(N-(1-comm(ag, bg)[0])),
                        abs(N-(1-comm(-a_q, b_q)[0])), abs(N-(1-comm(a_q, -b_q)[0])))
    assert max(comm_err, anchor_err, gauge_err) < 1e-10
    gaussian = []
    for h in [10., 100., 1000., 10000., 1000000.]:
        ah, _, c0h, _, _ = coeff(h)
        gaussian.append(dict(h=h, h2_mean=12*(h*ah)**2,
                             h4_second_moment=480*(h*h*c0h)**2))
    assert abs(gaussian[-1]['h2_mean']-12) < 1e-4
    assert abs(gaussian[-1]['h4_second_moment']-480) < .01
    # Chernoff constant check independent of any simulation.
    assert (1-math.log(2))/2 > 1/8
    result = dict(status='PASS', seed=2026120831,
                  scope='Analytic geometry, continuous-Haar quadrature and algebra; no full Wilson Gibbs sampling',
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  geometry=geometry(), actual_conditional_action=conditional_action(),
                  bessel_concentrations_checked=len(hs), psd_quadratic_cases=3000,
                  max_quadratic_second_mean_square_ratio=quadratic_ratio,
                  independent_Haar_quadratures=quad_count, max_quadrature_normalized_error=quad_err,
                  quaternion_cases=2000, max_commutator_error=comm_err,
                  max_adjoint_anchor_error=anchor_err, max_gauge_center_invariance_error=gauge_err,
                  gaussian_control=gaussian)
    dest = Path(__file__).with_name('local_results.json')
    dest.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
