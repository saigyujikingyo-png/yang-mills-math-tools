#!/usr/bin/env python3
"""GI7 actual SU(2) coefficient diagnostics; no Gibbs or Sobolev proof claim."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import sympy as sp


def cross(x):
    return sp.Matrix([[0, -x[2], x[1]], [x[2], 0, -x[0]], [-x[1], x[0], 0]])


def stereo(t):
    t = sp.Matrix(t)
    r = (t.T*t)[0]
    return sp.Matrix([(1-r)/(1+r), *list(2*t/(1+r))])


def rotation(q):
    z, v = q[0], sp.Matrix(q[1:])
    return (z*z-(v.T*v)[0])*sp.eye(3)+2*v*v.T+2*z*cross(v)


def qmul(a, b):
    return np.r_[a[0]*b[0]-np.dot(a[1:], b[1:]),
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def raw(qs, ridge):
    def rot(q):
        v = q[1:]
        c = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        return (q[0]**2-np.dot(v, v))*np.eye(3)+2*np.outer(v, v)+2*q[0]*c
    b = np.hstack([np.eye(3)-rot(q) for q in qs])
    return b.T@np.linalg.solve(b@b.T+ridge*np.eye(3), qs[0, 1:])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', default='checks_gi7.json')
    args = parser.parse_args()
    exact = finite_difference = ridge_bounds = gauge = 0
    max_fd = max_bound_fraction = 0.0
    epsilons = [sp.Rational(0), sp.Rational(1, 7), sp.Rational(1, 1000)]
    for fixture in range(8):
        # Rational unit quaternions, including increasingly near-common axes.
        scale = fixture+2
        qs = [stereo([sp.Rational(j+1, scale+2),
                      sp.Rational((-1)**j, (j+2)*scale),
                      sp.Rational(j-1, (j+3)*scale)]) for j in range(4)]
        rs = [rotation(q) for q in qs]
        B = sp.Matrix.hstack(*[sp.eye(3)-r for r in rs])
        G = B*B.T
        assert G.det() > 0
        b = sp.Matrix(qs[0][1:])
        R0 = G.inv()
        V0 = B.T*R0
        v0 = V0*b
        assert B*v0 == b
        exact += 1
        qfloat = np.array(qs, dtype=float).reshape(4, 4)
        w = 1/np.linalg.eigvalsh(np.array(G, dtype=float))[0]
        derivs = []
        vectors = []
        for eps in epsilons:
            R = (G+eps*sp.eye(3)).inv()
            VV = B.T*R
            v = VV*b
            ds = []
            for i in range(4):
                for j in range(3):
                    e = sp.eye(3)[:, j]
                    dB = sp.zeros(3, 12)
                    dB[:, 3*i:3*i+3] = -2*cross(e)*rs[i]
                    db = qs[0][0]*e+cross(e)*sp.Matrix(qs[0][1:]) if i == 0 else sp.zeros(3, 1)
                    direct = dB.T*R*b-B.T*R*(dB*B.T+B*dB.T)*R*b+VV*db
                    stable = (sp.eye(12)-VV*B)*dB.T*R*b-VV*dB*v+VV*db
                    assert direct == stable
                    exact += 1
                    d = np.array(direct, dtype=float).ravel()
                    ds.append(d)
                    step = 2e-6
                    ep = np.r_[np.cos(step), np.sin(step)*np.eye(3)[j]]
                    em = ep.copy(); em[1:] *= -1
                    qp = qfloat.copy(); qm = qfloat.copy()
                    qp[i] = qmul(ep, qfloat[i]); qm[i] = qmul(em, qfloat[i])
                    fd = (raw(qp, float(eps))-raw(qm, float(eps)))/(2*step)
                    err = float(np.linalg.norm(fd-d)/(1+np.linalg.norm(d)))
                    max_fd = max(max_fd, err)
                    assert err < 2e-8
                    finite_difference += 1
            derivs.append(np.array(ds))
            vectors.append(np.array(v, dtype=float).ravel())
            norm = float(np.sum(derivs[-1]**2))
            cap = 384*w*w+6*w
            max_bound_fraction = max(max_bound_fraction, norm/cap)
            assert norm <= cap*(1+1e-12)
            ridge_bounds += 1
        for index in [1, 2]:
            eps = float(epsilons[index]); m = min(1., eps*w)
            assert np.sum((vectors[index]-vectors[0])**2) <= w*m*m*(1+1e-11)
            assert np.sum((derivs[index]-derivs[0])**2) <= 1632*w*w*m*m*(1+1e-11)
            ridge_bounds += 2
        # Exact common-root gauge covariance, with a nontrivial rational rotation.
        Q = rotation(stereo([sp.Rational(1, 3), sp.Rational(1, 5), sp.Rational(1, 7)]))
        Bt = sp.Matrix.hstack(*[sp.eye(3)-Q*r*Q.T for r in rs])
        vt = Bt.T*(Bt*Bt.T).inv()*Q*b
        assert vt == sp.diag(Q, Q, Q, Q)*v0
        gauge += 1
    out = {'status': 'PASS', 'scope': 'Exact rational SU(2) coefficient identities plus independent group finite differences; not an integral, Gibbs run, interval certificate or proof of weak convergence.',
           'rational_fixtures': 8, 'exact_identity_cases': exact,
           'exact_gauge_covariance_cases': gauge,
           'independent_group_finite_differences': finite_difference,
           'numerical_derivative_and_ridge_bounds': ridge_bounds,
           'maximum_relative_finite_difference_error': max_fd,
           'maximum_derivative_bound_fraction': max_bound_fraction,
           'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    Path(args.output).write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
