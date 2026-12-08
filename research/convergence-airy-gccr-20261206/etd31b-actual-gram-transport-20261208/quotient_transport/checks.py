#!/usr/bin/env python3
"""Finite diagnostic checks for ETD31B QT1--QT5; no Wilson Gibbs samples.

Random quaternions below only exercise identities. They are deliberately NOT
described as samples of the interacting Wilson measure. Fixed seed, no network.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120831)
RESULTS = {"seed": 2026120831, "gibbs_sampling": False,
           "external_review": False, "interval_or_lean_proof": False,
           "local_new_cycles": 4, "inherited_reproduction_sections": ["QT3"]}
I = np.array([1.0, 0.0, 0.0, 0.0])
QI = np.array([0.0, 1.0, 0.0, 0.0])
QJ = np.array([0.0, 0.0, 1.0, 0.0])


def qm(a, b):
    a, b = np.broadcast_arrays(np.asarray(a), np.asarray(b))
    scalar = a[..., :1] * b[..., :1] - np.sum(a[..., 1:] * b[..., 1:], axis=-1, keepdims=True)
    vector = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((scalar, vector), axis=-1)


def qc(a):
    return np.asarray(a) * np.array([1.0, -1.0, -1.0, -1.0])


def haar(shape=()):
    z = RNG.normal(size=tuple(shape) + (4,))
    return z / np.linalg.norm(z, axis=-1, keepdims=True)


def ad(a):
    return np.stack([qm(qm(a, np.eye(4)[j]), qc(a))[1:] for j in range(1, 4)], axis=1)


def comm(a, b):
    return qm(qm(qm(a, b), qc(a)), qc(b))


def word(v):
    w = I.copy()
    for a, b in v:
        w = qm(w, comm(a, b))
    return w


def K(t):
    return 2.0 * float(t) * np.arctanh(float(t))


def check_qt1():
    max_kl_error = 0.0
    for _ in range(90):
        raw = RNG.integers(1, 30, size=(3, 2, 3))
        total = int(raw.sum())
        p = np.empty(raw.shape, dtype=object)
        for ix in np.ndindex(raw.shape):
            p[ix] = Fraction(int(raw[ix]), total)
        nu = np.empty(p.shape, dtype=object)
        predicted_tv = Fraction(0)
        predicted_kl = 0.0
        accepted = Fraction(0)
        accepted_signed = Fraction(0)
        for h in range(3):
            masses = [sum(p[h, s, :]) for s in range(2)]
            mh = sum(masses)
            bh = (masses[0] - masses[1]) / mh
            predicted_tv += abs(masses[0] - masses[1])
            predicted_kl += float(mh) * K(bh)
            for s in range(2):
                for x in range(3):
                    nu[h, s, x] = masses[1-s] * p[h, s, x] / masses[s]
                    for y in range(3):
                        forward = p[h, s, x] * p[h, 1-s, y] / masses[1-s]
                        backward = p[h, 1-s, y] * p[h, s, x] / masses[s]
                        flux = min(forward, backward)
                        accepted += flux
                        accepted_signed += (1 if s == 0 else -1) * flux
        exact_tv = sum(abs(a-b) for a, b in zip(p.flat, nu.flat)) / 2
        assert exact_tv == predicted_tv
        assert accepted_signed == 0
        b = sum(p[:, 0, :].flat) - sum(p[:, 1, :].flat)
        assert abs(b) <= 1 - accepted
        assert abs(b) <= predicted_tv
        kl = sum(float(a) * math.log(float(a/bb)) for a, bb in zip(p.flat, nu.flat))
        max_kl_error = max(max_kl_error, abs(kl-predicted_kl))
        assert kl + 1e-12 >= K(b)
    assert max_kl_error < 2e-14
    RESULTS["QT1"] = {"rational_instances": 90, "max_kl_error": max_kl_error,
                       "tv_flux_and_signed_identity": "exact Fractions"}


N = 4
SHAPE = (N,) * 4
SITES = list(np.ndindex(SHAPE))
PAIRS = [(d, e) for d in range(4) for e in range(d+1, 4)]
GRIDS = np.indices(SHAPE)
XMASK = GRIDS[2] == N-1
YMASK = GRIDS[3] == N-1


def shift_site(x, d):
    y = list(x)
    y[d] = (y[d] + 1) % N
    return tuple(y)


def plaquettes(U):
    out = []
    for d, e in PAIRS:
        ud, ue = U[..., d, :], U[..., e, :]
        out.append(qm(qm(qm(ud, np.roll(ue, -1, axis=d)),
                         qc(np.roll(ud, -1, axis=e))), qc(ue)))
    return out


def signs(bits):
    out = []
    for bit, (d, e) in zip(bits, PAIRS):
        s = np.ones(SHAPE)
        if bit:
            s[(GRIDS[d] == N-1) & (GRIDS[e] == N-1)] = -1.0
        out.append(s)
    return out


def action(U, s, other, beta):
    bits = list(other) + [int(s == -1)]
    return sum(beta * np.sum(sig * p[..., 0]) for sig, p in zip(signs(bits), plaquettes(U)))


def tree_frame(U):
    P = np.zeros(SHAPE + (4,))
    P[(0,)*4] = I
    for x in sorted(SITES, key=sum):
        if not any(x):
            continue
        d = next(d for d in range(4) if x[d] > 0)
        parent = list(x)
        parent[d] -= 1
        parent = tuple(parent)
        P[x] = qm(P[parent], U[parent + (d,)])
    q = np.empty_like(U)
    for d in range(4):
        q[..., d, :] = qm(qm(P, U[..., d, :]), qc(np.roll(P, -1, axis=d)))
    return P, q


def toron(U, h, inverse=False):
    P, q = tree_frame(U)
    a, b = qm(qm(h, QI), qc(h)), qm(qm(h, QJ), qc(h))
    if inverse:
        a, b = qc(a), qc(b)
    out = U.copy()
    for d, mask, rot in [(2, XMASK, a), (3, YMASK, b)]:
        qp = q[..., d, :].copy()
        qp[mask] = qm(rot, qp[mask])
        original = qm(qm(qc(P), qp), np.roll(P, -1, axis=d))
        out[..., d, :][mask] = original[mask]
    return out


def gauge(U, G):
    out = np.empty_like(U)
    for d in range(4):
        out[..., d, :] = qm(qm(G, U[..., d, :]), qc(np.roll(G, -1, axis=d)))
    return out


def action_ledger(U, h, s, other, beta):
    _, q = tree_frame(U)
    a, b = qm(qm(h, QI), qc(h)), qm(qm(h, QJ), qc(h))
    mats = {2: np.zeros((3, 3)), 3: np.zeros((3, 3))}
    sigmas = signs(list(other) + [0])
    for pidx, (d, e) in enumerate(PAIRS):
        for x in SITES:
            present = [j for j in (2, 3) if j in (d, e) and x[j] == N-1]
            if len(present) != 1:
                continue
            j = present[0]
            xd, xe = shift_site(x, d), shift_site(x, e)
            if j == d:
                C = qm(qm(q[x+(d,)], q[xd+(e,)]), qc(q[xe+(d,)]))
                D = q[x+(e,)]
            else:
                C = qm(qm(q[xd+(e,)], qc(q[xe+(d,)])), qc(q[x+(e,)]))
                D = qc(q[x+(d,)])
            mats[j] += beta * sigmas[pidx][x] * np.outer(C[1:], D[1:])
    up = toron(U, h)
    mask = XMASK & YMASK
    corner = -s * beta * np.sum((plaquettes(U)[5][..., 0] + plaquettes(up)[5][..., 0])[mask])
    return np.trace((ad(a)-np.eye(3)) @ mats[2]) + np.trace((ad(b)-np.eye(3)) @ mats[3]) + corner


def check_qt2():
    errors = dict(involution=0.0, gauge_covariance=0.0, action_ledger=0.0,
                  exterior_unchanged=0.0, flat_corrected_faces=0.0)
    movable = np.zeros(SHAPE + (4,), dtype=bool)
    movable[..., 2] = XMASK
    movable[..., 3] = YMASK
    for j in range(16):
        U, h = haar(SHAPE + (4,)), haar()
        s = 1 if j % 2 else -1
        out = toron(U, h, inverse=s == -1)
        back = toron(out, h, inverse=s == 1)
        errors["involution"] = max(errors["involution"], float(np.max(abs(back-U))))
        errors["exterior_unchanged"] = max(errors["exterior_unchanged"], float(np.max(abs(out[~movable]-U[~movable]))))
        G = haar(SHAPE)
        gauged_out = toron(gauge(U, G), qm(G[(0,)*4], h), inverse=s == -1)
        errors["gauge_covariance"] = max(errors["gauge_covariance"], float(np.max(abs(gauged_out-gauge(out, G)))))
        other, beta = RNG.integers(0, 2, size=5), [0.2, 1.3][j % 2]
        direct = action(out, -s, other, beta) - action(U, s, other, beta)
        errors["action_ledger"] = max(errors["action_ledger"], abs(direct-action_ledger(U, h, s, other, beta)))
    flat = np.broadcast_to(I, SHAPE + (4, 4)).copy()
    for _ in range(12):
        out = toron(flat, haar())
        for sig, p in zip(signs([0]*5 + [1]), plaquettes(out)):
            errors["flat_corrected_faces"] = max(errors["flat_corrected_faces"], float(np.max(abs(sig[..., None]*p-I))))
    assert errors["exterior_unchanged"] == 0.0
    assert max(errors.values()) < 2e-10, errors
    RESULTS["QT2"] = {"lattice": [4]*4, "random_identity_checks": 16,
                       "flat_twist_eater_checks": 12, "max_errors": errors}


def check_qt3():
    err = dict(gram_word=0.0, reflection=0.0, two_sided_orientation=0.0)
    for _ in range(1200):
        V = haar((4,))
        a, b, c, d = V
        gram = V @ V.T
        det = np.linalg.det(V.T)
        rhs = gram[0,1]*gram[2,3] - gram[0,2]*gram[1,3] + gram[0,3]*gram[1,2] - det
        lhs = qm(qm(qm(a, qc(b)), c), qc(d))[0]
        reflected = qc(V)
        rword = qm(qm(qm(reflected[0], qc(reflected[1])), reflected[2]), qc(reflected[3]))[0]
        err["gram_word"] = max(err["gram_word"], abs(lhs-rhs))
        err["reflection"] = max(err["reflection"], abs(rword-lhs-2*det))
        l, r = haar(), haar()
        vv = qm(qm(l, V), qc(r))
        err["two_sided_orientation"] = max(err["two_sided_orientation"], abs(np.linalg.det(vv.T)-det))
        assert np.max(abs(reflected @ reflected.T - gram)) < 1e-14
        assert abs(np.linalg.det((-V).T)-det) < 1e-14
    assert max(err.values()) < 3e-14
    V = np.eye(4)
    a,b,c,d = V
    assert qm(qm(qm(a,qc(b)),c),qc(d))[0] == -1.0
    a,b,c,d = qc(V)
    assert qm(qm(qm(a,qc(b)),c),qc(d))[0] == 1.0
    RESULTS["QT3"] = {"random_quadruples": 1200, "max_errors": err,
                       "basis_reflection_trace_pair": [-1, 1]}


def p1(t):
    return (np.pi-t)/(2*np.sin(t))


def p2(t):
    return t*(np.pi-t)*(2*np.pi-t)/(12*np.sin(t))


def check_qt4():
    norms = [quad(lambda t: 2/np.pi*np.sin(t)**2*p(t), 0, np.pi, epsabs=2e-13)[0] for p in (p1,p2)]
    assert max(abs(n-1) for n in norms) < 2e-13
    theta = np.linspace(1e-5, np.pi-1e-5, 2000)
    ratio = p2(np.pi-theta)/p2(theta)
    expected = (np.pi+theta)/(2*np.pi-theta)
    ratio_error = float(np.max(abs(ratio-expected)))
    assert ratio_error < 2e-10
    assert np.min(ratio) >= 0.5 and np.max(ratio) <= 2.0
    caps = []
    for eps in (0.1,0.01,0.001,0.0001):
        cplus = quad(lambda t: (np.pi-t)*np.sin(t)/np.pi, 0, eps, epsabs=1e-20)[0]
        cminus = quad(lambda z: z*np.sin(z)/np.pi, 0, eps, epsabs=1e-20)[0]
        caps.append({"epsilon": eps, "near_I": cplus, "near_minus_I": cminus,
                     "cap_ratio": cplus/cminus,
                     "I_asymptotic_ratio": cplus/(eps**2/2),
                     "minus_I_asymptotic_ratio": cminus/(eps**3/(3*np.pi))})
    assert abs(caps[-1]["I_asymptotic_ratio"]-1) < 3e-5
    assert abs(caps[-1]["minus_I_asymptotic_ratio"]-1) < 2e-8
    max_bias_error, max_kl_error = 0.0, 0.0
    # Exact finite-space analogues of actual residual compression, not SU(2) draws.
    for _ in range(80):
        H = RNG.uniform(0.1, 2, size=(6,3)); H /= H.sum()
        pg = H.sum(axis=1)
        residual = RNG.uniform(0.1, 3, size=(2,6,3))
        W = RNG.uniform(0.1, 2, size=6)
        mu = np.empty((2,6,3))
        for s in range(2):
            for c in range(6):
                u = c if s == 0 else c ^ 1
                mu[s,c,:] = H[c,:] * residual[s,c,:] * W[u]
        mu /= mu.sum()
        predicted_num = predicted_den = 0.0
        for u in range(6):
            rp = np.sum(H[u,:]*residual[0,u,:])/pg[u]
            rm = np.sum(H[u^1,:]*residual[1,u^1,:])/pg[u^1]
            predicted_num += W[u]*(pg[u]*rp - pg[u^1]*rm)
            predicted_den += W[u]*(pg[u]*rp + pg[u^1]*rm)
        max_bias_error = max(max_bias_error, abs(mu[0].sum()-mu[1].sum()-predicted_num/predicted_den))
        out = np.zeros_like(mu)
        predicted_kl = 0.0
        for u in range(6):
            masses = [mu[0,u,:].sum(), mu[1,u^1,:].sum()]
            total = sum(masses)
            predicted_kl += total*K((masses[0]-masses[1])/total)
            for s in range(2):
                c = u if s == 0 else u ^ 1
                out[s,c,:] = masses[1-s]*mu[s,c,:]/masses[s]
        kl = np.sum(mu*np.log(mu/out))
        max_kl_error = max(max_kl_error, abs(kl-predicted_kl))
    assert max(max_bias_error,max_kl_error) < 2e-13
    RESULTS["QT4"] = {"reference_density_norms": norms, "density_ratio_grid_points": len(theta),
                       "max_ratio_error": ratio_error, "one_commutator_caps": caps,
                       "finite_actual_residual_examples": 80,
                       "max_bias_error": max_bias_error,"max_kl_error":max_kl_error}


def differential(v):
    blocks, prefix = [], I.copy()
    for a,b in v:
        c = comm(a,b)
        blocks.extend([ad(prefix)@(np.eye(3)-ad(qm(c,b))), ad(prefix)@(ad(a)-ad(c))])
        prefix = qm(prefix,c)
    return np.concatenate(blocks,axis=1)


def perturb(v,i,coordinate,t):
    out = v.copy()
    q = np.zeros(4); q[0] = np.cos(t); q[coordinate+1] = np.sin(t)
    out[i//2,i%2] = qm(q,out[i//2,i%2])
    return out


def check_qt5():
    epsilon=2e-6
    max_error=0.0
    rank_cases=[]
    for g in range(1,5):
        for _ in range(35):
            v = haar((g,2))
            D = differential(v)
            c = word(v)
            finite = np.empty_like(D)
            for i in range(2*g):
                for coord in range(3):
                    delta=(word(perturb(v,i,coord,epsilon))-word(perturb(v,i,coord,-epsilon)))/(2*epsilon)
                    finite[:,3*i+coord]=qm(delta,qc(c))[1:]
            max_error=max(max_error,float(np.max(abs(D-finite))))
            centralizer=np.concatenate([np.eye(3)-ad(q) for q in v.reshape(-1,4)],axis=0)
            assert np.linalg.matrix_rank(D,tol=1e-8)==np.linalg.matrix_rank(centralizer,tol=1e-8)
        v0=np.broadcast_to(I,(g,2,4)).copy()
        assert np.linalg.matrix_rank(differential(v0),tol=1e-10)==0
        vtorus=v0.copy()
        for i in range(g):
            for j in range(2):
                t=0.2+0.31*i+0.17*j
                vtorus[i,j]=[np.cos(t),np.sin(t),0,0]
        assert np.max(abs(word(vtorus)-I))<1e-13
        assert np.linalg.matrix_rank(differential(vtorus),tol=1e-10)==2
        vminus=v0.copy();vminus[0,0]=QI;vminus[0,1]=QJ
        assert np.max(abs(word(vminus)+I))<1e-13
        assert np.linalg.matrix_rank(differential(vminus),tol=1e-10)==3
        rank_cases.append({"g":g,"identity_rank":0,"common_torus_rank":2,"minus_I_rank":3})
    assert max_error<3e-9,max_error
    RESULTS["QT5"]={"random_differential_points":140,"max_finite_difference_error":max_error,
                    "rank_controls":rank_cases}


if __name__ == "__main__":
    for check in (check_qt1,check_qt2,check_qt3,check_qt4,check_qt5):
        check()
    RESULTS["status"]="PASS"
    (ROOT/"results.json").write_text(json.dumps(RESULTS,indent=2)+"\n")
    print(json.dumps(RESULTS,indent=2))
