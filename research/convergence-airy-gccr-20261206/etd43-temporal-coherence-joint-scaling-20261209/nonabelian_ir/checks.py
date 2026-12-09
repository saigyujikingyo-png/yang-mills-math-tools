#!/usr/bin/env python3
"""Finite arithmetic/analytic diagnostics for NI1--NI4. No Gibbs or 4D spectrum claim."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ive

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(430904)
OUT = {"seed": 430904, "scope": "finite Wilson geometry and harmonic/measure inequalities; not a full Wilson spectral certificate"}


def qmul(a, b):
    return np.r_[a[0] * b[0] - a[1:] @ b[1:], a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def qinv(a):
    return np.r_[a[0], -a[1:]]


def qexp(v):
    r = np.linalg.norm(v)
    return np.r_[np.cos(r), np.sinc(r / np.pi) * v]


def ad(a, v):
    return qmul(qmul(a, np.r_[0., v]), qinv(a))[1:]


def deficit(q):
    # Stable unit-quaternion 1-Re(q), avoiding subtraction at the identity.
    return .5 * ((q[0] - 1.) ** 2 + q[1:] @ q[1:])


def torus(L):
    pts = list(product(range(L), repeat=3))
    ix = {x: k for k, x in enumerate(pts)}
    nbr = np.array([[ix[tuple((x[j] + (j == i)) % L for j in range(3))] for i in range(3)] for x in pts])
    return pts, nbr


def dense_curvature(L, theta, charge):
    pts, nbr = torus(L)
    N = len(pts)
    D = []
    for i in range(3):
        mat = -np.eye(N, dtype=complex)
        mat[np.arange(N), nbr[:, i]] += np.exp(2j * charge * theta[i] / L)
        D.append(mat)
    Z = np.zeros_like(D[0])
    C = np.block([[-D[1], D[0], Z], [-D[2], Z, D[0]], [Z, -D[2], D[1]]])
    gauge = np.vstack(D)
    bianchi = np.hstack([D[2], -D[1], D[0]])
    exp_eigs = []
    for k in pts:
        mu = 4 * np.sum(np.sin((2*np.pi*np.asarray(k)+2*charge*theta)/(2*L)) ** 2)
        exp_eigs.extend([0., mu, mu])
    err = np.max(np.abs(np.linalg.eigvalsh(C.conj().T @ C)-np.sort(exp_eigs)))
    return float(err), float(np.linalg.norm(C @ gauge)), float(np.linalg.norm(bianchi @ C)), int(np.sum(np.asarray(exp_eigs) > 1e-10))


matrix_rows = []
for L in [2, 3, 4]:
    for name, th in [("identity", np.zeros(3)), ("generic", np.array([.31, .57, 1.12])), ("center", np.array([np.pi, 0., np.pi]))]:
        rank = 0
        for charge in [-1, 0, 1]:
            e, g, b, rk = dense_curvature(L, th, charge)
            assert max(e, g, b) < 2e-10
            rank += rk
            matrix_rows.append({"L": L, "background": name, "charge": charge, "eigen_error": e, "gauge_error": g, "bianchi_error": b})
        expected = 6*L**3-(2 if name == "generic" else 6)
        assert rank == expected
OUT["NI1_dense_covariant_curvature"] = matrix_rows


fd_rows = []
for L in [2, 3]:
    pts, nbr = torus(L)
    for _ in range(4):
        th = RNG.uniform(-1., 1., 3)
        B = np.array([qexp(np.eye(3)[2] * t / L) for t in th])
        X = RNG.normal(size=(L**3, 3, 3)) / 3
        quadform = 0.
        for x in range(L**3):
            for i in range(3):
                for j in range(i+1, 3):
                    F = ad(B[i], X[nbr[x, i], j])-X[x, j] - ad(B[j], X[nbr[x, j], i])+X[x, i]
                    quadform += .5*(F@F)
        vals = []
        for t in [1e-4, 5e-5]:
            U = np.array([[qmul(qexp(t*X[x, i]), B[i]) for i in range(3)] for x in range(L**3)])
            V = 0.
            for x in range(L**3):
                for i in range(3):
                    for j in range(i+1, 3):
                        p = qmul(qmul(qmul(U[x, i], U[nbr[x, i], j]), qinv(U[nbr[x, j], i])), qinv(U[x, j]))
                        V += deficit(p)
            vals.append(V/t**2)
        err = abs(2*vals[1]-vals[0]-quadform)/max(1., quadform)
        assert err < 2e-7
        fd_rows.append({"L": L, "relative_Richardson_error": err})
OUT["NI1_original_plaquette_finite_differences"] = fd_rows


def eps(s):
    return 2*np.arcsinh(np.sqrt(s)/2)


sub_rows = []
for s in np.geomspace(1e-3, 100, 12):
    val, er = quad(lambda t: -np.expm1(-s*t)*ive(0, 2*t)/t if t else s, 0, np.inf, epsabs=2e-10, epsrel=2e-10, limit=500)
    err = abs(val-eps(s))
    assert err < 1e-8
    sub_rows.append({"s": float(s), "absolute_error": float(err), "quad_error_estimate": float(er)})
OUT["NI2_epsilon_subordination"] = sub_rows

heat_rows = []
for L in [2, 3, 5]:
    pts = np.array(list(product(range(L), repeat=3)))
    th = np.array([.31, .57, 1.12])
    for t in [.05, .4, 2.]:
        q = (2*np.pi*pts+2*th)/L
        direct = np.exp(-4*t*np.sum(np.sin(q/2)**2, axis=1)).sum()
        # Product of absolutely convergent one-dimensional winding sums.
        w = np.arange(-30, 31)
        product_sum = L**3*np.prod([np.sum(ive(np.abs(L*w), 2*t)*np.exp(2j*w*th[i])) for i in range(3)])
        err = abs(direct-product_sum)
        assert err < 2e-11
        heat_rows.append({"L": L, "t": t, "absolute_error": float(err)})
OUT["NI2_heat_winding_identity"] = heat_rows


def harmonic_potential(L, theta):
    k = np.array(list(product(range(L), repeat=3)), dtype=float)
    s0 = 4*np.sum(np.sin(np.pi*k/L)**2, axis=1)
    st = 4*np.sum(np.sin((np.pi*k+theta)/L)**2, axis=1)
    return float(2*np.sum(eps(st)-eps(s0)))


pot_rows = []
for L in [2, 4, 8, 16, 32]:
    for th in [np.array([.31, .57, 1.12]), np.ones(3)*np.pi/2, np.array([.2, 0., 0.])]:
        v = harmonic_potential(L, th)
        ve = harmonic_potential(L, -th)
        vp = harmonic_potential(L, th+np.array([np.pi, 0., np.pi]))
        assert v > 0 and abs(v-ve) < 2e-9 and abs(v-vp) < 2e-9
        pot_rows.append({"L": L, "theta": th.tolist(), "V": v, "L_V": L*v, "Weyl_error": abs(v-ve), "center_error": abs(v-vp)})
    assert abs(harmonic_potential(L, np.array([np.pi, 0., np.pi]))) < 2e-9
OUT["NI2_full_normal_potential"] = pot_rows

coef_rows = []
for L in [2, 4, 8, 16, 32]:
    for w in [(1,0,0), (1,1,0), (1,1,1)]:
        def integrand(t):
            if t == 0:
                return 0.
            return L**3*ive(0, 2*t)*np.prod([ive(abs(L*n), 2*t) for n in w])/t
        c, err = quad(integrand, 0, np.inf, epsabs=2e-12, epsrel=2e-10, limit=500)
        assert c > 0
        limit = 1/(np.pi**2*sum(n*n for n in w)**2)
        coef_rows.append({"L": L, "w": w, "L_c": L*c, "continuum_limit": limit, "quad_error_estimate": err})
OUT["NI2_positive_winding_coefficients"] = coef_rows

constant_rows = []
for L in [1, 2, 4, 16]:
    for _ in range(5):
        a = RNG.normal(size=(3,3))*.4
        U = np.array([qexp(v/L) for v in a])
        V = L**3*sum(deficit(qmul(qmul(qmul(U[i], U[j]), qinv(U[i])), qinv(U[j]))) for i in range(3) for j in range(i+1,3))
        leading = (2/L)*sum(np.dot(np.cross(a[i],a[j]),np.cross(a[i],a[j])) for i in range(3) for j in range(i+1,3))
        exact = (2/L)*sum(np.dot(np.cross(a[i],a[j]),np.cross(a[i],a[j]))*np.sinc(np.linalg.norm(a[i])/(L*np.pi))**2*np.sinc(np.linalg.norm(a[j])/(L*np.pi))**2 for i in range(3) for j in range(i+1,3))
        assert abs(V-exact) < 2e-12
        assert V <= leading+2e-12
        v = RNG.normal(size=3)
        ai = a[0]; r = np.linalg.norm(ai); ar = ai/r
        analytic = L*((ar@v)**2+np.sinc(r/(L*np.pi))**2*(v@v-(ar@v)**2))
        step = 1e-6
        dq = (qexp((ai+step*v)/L)-qexp((ai-step*v)/L))/(2*step)
        measured = L**3*(dq@dq)
        metricerr = abs(measured-analytic)/max(1.,analytic)
        assert metricerr < 2e-9
        constant_rows.append({"L":L,"potential_error":abs(V-exact),"relative_metric_error":metricerr})
OUT["NI3_actual_constant_link_geometry"] = constant_rows

# Independent exact moment calculation: four independent N(0,s^2), determinant squared 2s^4.
assert Fraction(2)*Fraction(1,4)**2*2 == Fraction(1,4)
assert Fraction(1,4)/4 == Fraction(1,16)
delta_power = Fraction(7,30)
assert 2-9*delta_power == -Fraction(1,10)
assert -Fraction(1,3)+delta_power == -Fraction(1,10)
OUT["NI3_NI4_exact_rational_identities"] = {"quartic_over_harmonic_coefficient":"1/16", "delta_power":"7/30", "TV_and_fidelity_power":"1/10"}

angle_mass = (2/np.pi)*quad(lambda t: np.sin(t)**2, np.pi/4, np.pi/3)[0]
assert angle_mass > 1/12
cz = math.exp(-.75)/(12**3*256*np.pi**4)
tube_max = 0.
for beta in [1., 4., 16., 64., 256.]:
    alpha = 1/(4*np.sqrt(beta))
    assert (1-np.cos(alpha))/2 >= alpha**2/np.pi**2
    for _ in range(20):
        directions = [np.array([0.,0.,1.])]
        for j in range(2):
            r = RNG.uniform(0,alpha); phi = RNG.uniform(0,2*np.pi)
            directions.append(np.array([np.sin(r)*np.cos(phi),np.sin(r)*np.sin(phi),np.cos(r)]))
        angle = RNG.uniform(np.pi/4,np.pi/3,3)
        U = np.array([np.r_[np.cos(t),np.sin(t)*n] for t,n in zip(angle,directions)])
        V = sum(deficit(qmul(qmul(qmul(U[i],U[j]),qinv(U[i])),qinv(U[j]))) for i in range(3) for j in range(i+1,3))
        tube_max = max(tube_max,beta*V)
        assert beta*V <= .75+1e-12
cap_max_ratio = 0.
for delta in np.geomspace(1e-6,.5,40):
    cap = (4/np.pi)*quad(lambda t: np.sin(t)**2,0,np.arcsin(delta),epsabs=1e-30)[0]
    cap_max_ratio = max(cap_max_ratio,cap/delta**3)
    assert cap <= 4*delta**3
OUT["NI4_compact_Haar_tube_and_caps"] = {"tube_configurations":100,"Haar_caps":40,"angle_mass":angle_mass,"angle_mass_lower_bound":1/12,"Z_lower_bound_coefficient":cz,"max_beta_V_in_tube":tube_max,"max_Haar_cap_over_delta_cubed":cap_max_ratio}

CF = np.pi**2.5/2**2.5
d = .25
pd = 8*d**3*np.exp(-d*d/2)/(3*np.pi**3*CF)
kinetic_rows = []
for beta in np.geomspace(1.,1e6,30):
    alpha = d/np.sqrt(beta)
    norm_scaled = 2*ive(1,beta)/beta
    ball_scaled = (2/np.pi)*quad(lambda t: np.exp(-2*beta*np.sin(t/2)**2)*np.sin(t)**2,0,alpha,epsabs=1e-30)[0]
    prob = ball_scaled/norm_scaled
    assert norm_scaled <= CF*beta**(-1.5)
    assert prob >= pd
    kinetic_rows.append({"beta":float(beta),"actual_probability":prob,"proved_lower_bound":pd})
assert 12+16/(np.sqrt(3)*np.pi**3) < 13
cvol = 1/(12**3*256*np.pi**4)
c0 = cvol*np.exp(-27/4)*pd**3/13
new_tube_max = 0.
for beta in [1.,4.,16.,64.,256.]:
    alpha = 1/(4*np.sqrt(beta))
    for _ in range(10):
        axes=[np.array([0.,0.,1.])]
        for j in range(2):
            r=RNG.uniform(0,alpha); phi=RNG.uniform(0,2*np.pi)
            axes.append(np.array([np.sin(r)*np.cos(phi),np.sin(r)*np.sin(phi),np.cos(r)]))
        angles=RNG.uniform(np.pi/4,np.pi/3,3)
        U=np.array([np.r_[np.cos(t),np.sin(t)*n] for t,n in zip(angles,axes)])
        W=[]
        for j in range(3):
            axis=RNG.normal(size=3); axis/=np.linalg.norm(axis)
            step=RNG.uniform(0,d/np.sqrt(beta))
            W.append(qmul(U[j],qexp(step*axis)))
        W=np.array(W)
        V=sum(deficit(qmul(qmul(qmul(W[i],W[j]),qinv(W[i])),qinv(W[j]))) for i in range(3) for j in range(i+1,3))
        new_tube_max=max(new_tube_max,beta*V)
        assert beta*V <= 6+1e-12
OUT["NI4_actual_kinetic_increment_depth_strengthening"]={"continuous_ball_integrals":kinetic_rows,"incremented_tube_configurations":50,"max_beta_V_after_increments":new_tube_max,"Z_upper_bound_coefficient":13,"explicit_seed_Rayleigh_lower_bound":c0}

OUT["status"]="all diagnostic assertions passed"
(ROOT / "checks.json").write_text(json.dumps(OUT,indent=2)+"\n")
print(json.dumps({"status":OUT["status"],"matrix_cases":len(matrix_rows),"original_plaquette_FD":len(fd_rows),"subordination_integrals":len(sub_rows),"heat_identities":len(heat_rows),"full_potential_points":len(pot_rows),"winding_integrals":len(coef_rows),"constant_link_cases":len(constant_rows),"Haar_tube_configurations":100,"Haar_cap_integrals":40,"actual_kinetic_ball_integrals":30,"incremented_tube_configurations":50,"output":"checks.json"},indent=2))
