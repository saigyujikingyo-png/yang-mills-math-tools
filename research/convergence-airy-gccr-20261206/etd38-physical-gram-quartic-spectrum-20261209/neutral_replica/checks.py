#!/usr/bin/env python3
"""Finite exact algebra and continuous controls for NR1--NR2.

No finite group substitutes for SU(2), no Gibbs run, no interval spectrum.
The theorem on the target Wilson lattice is analytical, not certified by
the finite algebra controls. Run: python checks.py --output checks.json
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
import math
import platform

import numpy as np
import scipy
from scipy import special


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def weighted(a, weights):
    return [[a[i][j] * weights[j] for j in range(len(weights))]
            for i in range(len(a))]


def exchange(p, pi):
    pairs = [(i, j) for i in range(len(pi)) for j in range(i, len(pi))]
    eta = [pi[i] * pi[j] * (1 if i == j else 2) for i, j in pairs]
    q, s = [], []
    for i, j in pairs:
        qr, sr = [], []
        for k, l in pairs:
            a, b = p[i][k] * p[j][l], p[i][l] * p[j][k]
            qr.append((a + b) / 2)
            sr.append((a - b) / 2)
        q.append(qr)
        s.append(sr)
    return pairs, eta, q, s


def exact_exchange():
    pi = [F(i, 10) for i in range(1, 5)]
    raw1, raw2 = [-2, -1, 1, 2], [0, 1, -1, 0]
    u = [F(v) - sum(pi[j] * raw1[j] for j in range(4)) for v in raw1]
    v = [F(w) - sum(pi[j] * raw2[j] for j in range(4)) for w in raw2]
    tests, spectral_error = 0, 0.0
    for rho in [F(1, 10), F(1, 5), F(1, 3)]:
        for eps in [F(1, 40), F(1, 30), F(1, 20), F(1, 15)]:
            p = [[1-rho + rho * int(i == j) / pi[j]
                  + eps*u[i]*u[j] + F(1, 25)*v[i]*v[j]
                  for j in range(4)] for i in range(4)]
            assert all(x > 0 for row in p for x in row)
            assert all(sum(p[i][j]*pi[j] for j in range(4)) == 1
                       for i in range(4))
            pairs, eta, q, s = exchange(p, pi)
            assert sum(eta) == 1
            assert all(sum(q[i][j]*eta[j] for j in range(len(eta))) == 1
                       for i in range(len(eta)))
            assert all(abs(s[i][j]) <= q[i][j]
                       for i in range(len(eta)) for j in range(len(eta)))
            pop, qop, sop = weighted(p, pi), weighted(q, eta), weighted(s, eta)
            p2op = matmul(pop, pop)
            p2 = [[p2op[i][j]/pi[j] for j in range(4)] for i in range(4)]
            _, _, q2, s2 = exchange(p2, pi)
            assert matmul(qop, qop) == weighted(q2, eta)
            assert matmul(sop, sop) == weighted(s2, eta)
            # Exact source intertwining, including diagonal pair atoms.
            f = [[u[i]-u[j]] for i, j in pairs]
            pf = [sum(p[i][j]*pi[j]*u[j] for j in range(4)) for i in range(4)]
            assert matmul(sop, f) == [[pf[i]-pf[j]] for i, j in pairs]
            # Compare the full finite exterior spectrum in its true weights.
            pin = np.array(p, float); ew = np.sqrt(np.array(pi, float))
            one = np.linalg.eigvalsh(pin*ew[:, None]*ew[None, :])
            en = np.sqrt(np.array(eta, float))
            two = np.linalg.eigvalsh(np.array(s, float)*en[:, None]*en[None, :])
            expected = sorted([0.0]*4+[one[i]*one[j] for i in range(4) for j in range(i+1, 4)])
            spectral_error = max(spectral_error, float(np.max(np.abs(two-expected))))
            tests += 1
    assert spectral_error < 1e-12
    return {"label": "EXACT-FINITE-CERTIFICATE plus floating spectrum diagnostic",
            "rational_cases": tests, "diagonal_atoms_retained": True,
            "max_spectral_error": spectral_error}


def sinhc(x):
    return 1.0 if abs(x) < 1e-14 else math.sinh(x)/x


def su2_controls():
    # e^2 > sum through degree 4 = 7; degree 5 makes it strict.
    partial = sum(F(2**j, math.factorial(j)) for j in range(6))
    assert partial > 7
    xg, wg = special.roots_legendre(96)
    cases = [(0.1, -1., .4), (.5, -.8, .7), (1., -.4, -.2),
             (4., .5, -1.), (4., .5, -.5), (4., 1., -.5),
             (4., -.5, .5), (4., .25, .6), (8., -.3, -.7),
             (16., -.1, .8), (16., 1., 1.), (16., -.9, -.8)]
    err = 0.0
    for beta, x, y in cases:
        f0 = 2*special.iv(1, beta)/beta
        z = beta*math.sqrt(max(0., 1-x*x))*math.sqrt(max(0., 1-y*y))
        direct = float(np.dot(wg, np.exp(beta*x*y+z*xg))/2/f0)
        closed = math.exp(beta*x*y)*sinhc(z)/f0
        err = max(err, abs(direct-closed))
    assert err < 2e-12
    beta = 4.
    ab = math.exp(-beta)-math.exp(-5*beta/4)*sinhc(3*beta/4)
    ac = sinhc(3*beta/4)*(math.exp(beta/4)-math.exp(-beta/4))
    assert ab < 0 < ac and ab*ac*ac < 0
    # These radial integrals are normalized continuous SU(2) Haar integrals.
    xu, wu = special.roots_chebyu(128)
    bridge_err, bridge_cases = 0., 0
    for beta in [.1, 1., 4., 16.]:
        f0 = 2*special.iv(1, beta)/beta
        for n in [0, 2, 4, 6]:
            num = (2/math.pi)*np.dot(wu, np.exp(beta*xu)*special.eval_chebyu(n, xu))/(n+1)/f0
            exact = special.iv(n+1, beta)/special.iv(1, beta)
            bridge_err = max(bridge_err, abs(float(num)-exact)); bridge_cases += 1
    assert bridge_err < 2e-12
    return {"label": "NUMERICAL-DIAGNOSTIC; elementary sign certificate exact",
            "axis_haar_cases": len(cases), "max_axis_abs_error": err,
            "negative_triangle_unnormalized_minors": [ab, ac, ac],
            "exp2_rational_lower": str(partial),
            "bridge_character_haar_cases": bridge_cases,
            "max_bridge_character_abs_error": bridge_err}


def gaussian_theta(d, q, k, order):
    r = q**(2*k); sig2 = 1-r*r
    gx, gw = special.roots_genlaguerre(order, d/2-1)
    gw = gw/gw.sum()
    hz, hw = special.roots_hermite(order)
    hz = math.sqrt(2)*hz; hw = hw/math.sqrt(math.pi)
    radius2 = 2*gx
    t = r*np.sqrt(radius2/sig2)
    # Actual Gaussian binary-posterior square, integrated under forward law.
    j = np.tanh(t[:, None]**2+t[:, None]*hz[None, :])**2 @ hw
    return float(np.dot(gw, j*(r*r*radius2/d+sig2)))


def gaussian_controls():
    records = []
    max_change = 0.
    for q in [.3, .5, .7]:
        for d in [1, 2, 10, 100]:
            for k in [1, 2, 4]:
                r = q**(2*k); sig2 = 1-r*r
                lower = 1-2*(1-r**4)*sig2**(d/2)
                upper = min(1., r*r*(d+2*r*r)/sig2)
                th = gaussian_theta(d, q, k, 144)
                coarse = gaussian_theta(d, q, k, 96)
                max_change = max(max_change, abs(th-coarse))
                assert lower-2e-7 <= th <= upper+2e-7, (d,q,k,lower,th,upper)
                records.append({"d":d,"q":q,"k":k,"theta":th,
                                "lower":lower,"upper":upper})
    # The dimension cost is analytical; these values show its magnitude.
    high_dim = [{"d":d, "q":.5, "k":1,
                 "source_theta_lower":1-2*(1-.25**4)*(1-.25**2)**(d/2)}
                for d in [10,100,1000,10000]]
    return {"label":"NUMERICAL-DIAGNOSTIC, not interval-certified",
            "cases":len(records), "max_order_96_144_change":max_change,
            "cases_detail":records,"analytical_high_dimension_lower":high_dim}


def u1_sector_control():
    records = []
    for beta in [.5, 1., 4., 16.]:
        for length in [1, 4]:
            a1 = (special.iv(1,beta)/special.iv(0,beta))**length
            a2 = (special.iv(2,beta)/special.iv(0,beta))**length
            assert a1*a1 > a2 > 0
            records.append({"beta":beta,"L":length,
                            "true_one_body_neutral":a2,
                            "diagonal_neutral_wedge":a1*a1})
    return {"label":"NUMERICAL-DIAGNOSTIC of exact sector formulas",
            "cases":len(records), "cases_detail":records}


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--output", default="checks.json")
    args = parser.parse_args()
    result = {"python":platform.python_version(), "numpy":np.__version__,
              "scipy":scipy.__version__, "scope":"No full 4D Gibbs or interval spectrum",
              "exact_exchange":exact_exchange(), "su2":su2_controls(),
              "gaussian":gaussian_controls(), "u1":u1_sector_control(), "status":"PASS"}
    with open(args.output,"w",encoding="utf-8") as f:
        json.dump(result,f,indent=2,sort_keys=True); f.write("\n")
    print("PASS: 12 rational exchange cases; 12 axis-Haar and 16 bridge-Haar cases;")
    print("36 Gaussian whole-source comparisons; 8 U(1) sector guards.")
    print("Continuous integrals are ordinary quadrature, not interval certificates.")


if __name__ == "__main__":
    main()
