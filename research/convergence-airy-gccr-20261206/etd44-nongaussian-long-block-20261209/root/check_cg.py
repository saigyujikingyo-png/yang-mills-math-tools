#!/usr/bin/env python3
"""Independent checks for the all-covariance Gaussian obstruction.

Exact rational Gaussian pairings test the candidate-adapted Wick witness.
The numerical part integrates the actual SU(2) character matrix and the
global Haar coordinate, not samples from a Gaussian replacement law.
Floating results are diagnostics, not interval spectral certificates.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
import scipy
from scipy import linalg, optimize, special
from threadpoolctl import threadpool_limits


def add(p, q):
    out = dict(p)
    for a, c in q.items():
        out[a] = out.get(a, F(0)) + c
        if out[a] == 0:
            del out[a]
    return out


def scale(p, t):
    return {a: c*t for a, c in p.items() if c*t}


def mul(p, q):
    out = {}
    for a, c in p.items():
        for b, d in q.items():
            k = tuple(x+y for x, y in zip(a, b))
            out[k] = out.get(k, F(0)) + c*d
    return {a: c for a, c in out.items() if c}


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def matmul(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def trans(a):
    return list(map(list, zip(*a)))


def frob2(a):
    return sum(x*x for row in a for x in row)


def wick_poly(v, dim, start):
    one = {(0,)*dim: F(1)}
    radius = {}
    quadratic = {}
    for i in range(3):
        a = [0]*dim
        a[start+i] = 2
        radius[tuple(a)] = F(1)
        for j in range(3):
            a = [0]*dim
            a[start+i] += 1
            a[start+j] += 1
            a = tuple(a)
            quadratic[a] = quadratic.get(a, F(0)) + v[i][j]
    out = mul(radius, radius)
    out = add(out, scale(radius, -2*trace(v)))
    out = add(out, scale(quadratic, -4))
    return add(out, scale(one, trace(v)**2+2*frob2(v)))


def gaussian_expectation(cov):
    dim = len(cov)

    @lru_cache(None)
    def moment(a):
        degree = sum(a)
        if degree == 0:
            return F(1)
        if degree % 2:
            return F(0)
        i = next(i for i, k in enumerate(a) if k)
        left = list(a)
        left[i] -= 1
        ans = F(0)
        for j in range(dim):
            if left[j]:
                count = left[j]
                left[j] -= 1
                ans += count*cov[i][j]*moment(tuple(left))
                left[j] += 1
        return ans

    def expect(poly):
        return sum(c*moment(a) for a, c in poly.items())
    return expect


def rational_checks():
    rng = np.random.default_rng(2026120943)
    counts = {"exact_centered_means": 0, "exact_cross_wick_covariances": 0,
              "exact_actual_isotropic_means": 0, "exact_psd_variance_bounds": 0}
    for case in range(24):
        ll = rng.integers(-3, 4, size=(6, 6)).tolist()
        raw = matmul(ll, trans(ll))
        cov = [[F(raw[i][j]+int(i == j), 9+case % 4)
                for j in range(6)] for i in range(6)]
        expect = gaussian_expectation(cov)
        blocks = [[[cov[3*b+i][3*b+j] for j in range(3)]
                   for i in range(3)] for b in range(2)]
        w = [wick_poly(v, 6, 3*b) for b, v in enumerate(blocks)]
        for poly in w:
            assert expect(poly) == 0
            counts["exact_centered_means"] += 1
        variance = F(0)
        for i in range(2):
            for j in range(2):
                c = [[cov[3*i+a][3*j+b] for b in range(3)] for a in range(3)]
                cc = matmul(c, trans(c))
                predicted = 8*trace(cc)**2+16*trace(matmul(cc, cc))
                assert expect(mul(w[i], w[j])) == predicted
                assert frob2(c)**2 <= frob2(blocks[i])*frob2(blocks[j])
                variance += predicted
                counts["exact_cross_wick_covariances"] += 1
        # trace(cov) is an exact, conservative operator-norm upper bound.
        assert variance <= 72*trace(cov)**2*sum(frob2(v) for v in blocks)
        counts["exact_psd_variance_bounds"] += 1
        for v in blocks:
            poly = wick_poly(v, 3, 0)
            def iso(a):
                return [[a*int(i == j) for j in range(3)] for i in range(3)]
            # A positive-kurtosis radial law: equal mixture of two actual
            # Gaussian probability laws, used only to check moment algebra.
            mixture = (gaussian_expectation(iso(F(1, 2)))(poly)
                       + gaussian_expectation(iso(F(3, 2)))(poly))/2
            dv = [[v[i][j]-int(i == j) for j in range(3)] for i in range(3)]
            gamma = F(15, 4)
            assert mixture == gamma+trace(dv)**2+2*frob2(dv)
            counts["exact_actual_isotropic_means"] += 1
    return counts


def radial_map(theta, beta):
    inner = theta <= math.pi/2
    r = np.empty_like(theta)
    derivative = np.empty_like(theta)
    r[inner] = math.sqrt(beta)*theta[inner]
    derivative[inner] = math.sqrt(beta)
    c = math.pi*math.sqrt(beta)/2
    r[~inner] = c*(1-np.log(2*(math.pi-theta[~inner])/math.pi))
    derivative[~inner] = c/(math.pi-theta[~inner])
    return r, derivative


def cell(beta, nquad=600, scale_cutoff=7):
    size = max(40, math.ceil(scale_cutoff*math.sqrt(beta))+12)
    k = np.arange(1, size+1)
    bessel = special.ive(np.arange(2*size+1), beta)
    kinetic_sqrt = (bessel[k]/bessel[1])**2
    magnetic = bessel[np.abs(k[:, None]-k[None, :])]-bessel[k[:, None]+k[None, :]]
    gram = kinetic_sqrt[:, None]*magnetic*kinetic_sqrt[None, :]
    vals, vecs = linalg.eigh(gram, subset_by_index=[size-2, size-1], driver="evr")
    lam = float(vals[-1])
    v = vecs[:, -1]
    z, weight = special.roots_legendre(nquad)
    theta = (z+1)*math.pi/2
    weight = weight*math.pi/2
    sine = math.sqrt(2/math.pi)*np.sin(theta[:, None]*k[None, :])
    u = (sine@(kinetic_sqrt*v))*np.exp(-beta*(1-np.cos(theta))/2)/math.sqrt(lam)
    if np.dot(weight, u) < 0:
        u = -u
    norm_before = float(np.dot(weight, u*u))
    assert abs(norm_before-1) < 2e-10, (beta, norm_before)
    u /= math.sqrt(norm_before)
    r, rp = radial_map(theta, beta)
    moment = {j: float(np.dot(weight, r**j*u*u)) for j in (2, 4, 8)}
    variance = moment[2]/3
    gamma = moment[4]-15*variance**2
    assert gamma > 0, (beta, gamma)
    def gaussian_theta(cvar):
        # Exact global-Haar pullback of a normalized R^3 Gaussian amplitude.
        return math.sqrt(4*math.pi)*r*np.sqrt(rp)*(2*math.pi*cvar)**(-.75)*np.exp(-r*r/(4*cvar))
    def loss(cvar):
        f = gaussian_theta(cvar)
        f /= math.sqrt(float(np.dot(weight, f*f)))
        overlap = float(np.dot(weight, u*f))
        return float(np.dot(weight, (u-overlap*f)**2))
    fit = optimize.minimize_scalar(loss, bounds=(.6, 1.2), method="bounded",
                                   options={"xatol": 1e-13})
    om = 1/math.sqrt(2)
    a3 = math.sqrt(2)/32+55/384
    a5 = 23*math.sqrt(2)/1536
    h = a3*(r*r-3/(2*om))+a5*(r**4-5*r*r/om+15/(4*om**2))
    repaired = gaussian_theta(1/(2*om))*(1+h/beta)
    assert np.min(1+h/beta) > 0
    repaired /= math.sqrt(float(np.dot(weight, repaired*repaired)))
    overlap = float(np.dot(weight, u*repaired))
    repaired_loss = float(np.dot(weight, (u-overlap*repaired)**2))
    # Exact angular integration for two-cell rotation-invariant correlations.
    pair = []
    for rho in (0., .25, .5, .75):
        cv = float(fit.x)
        rr = r[:, None]
        ss = r[None, :]
        tt = abs(rho)*rr*ss/(2*cv*(1-rho*rho))
        log_sinhc = np.zeros_like(tt)
        middle = (tt > 1e-6) & (tt < 20)
        log_sinhc[middle] = np.log(np.sinh(tt[middle])/tt[middle])
        large = tt >= 20
        log_sinhc[large] = tt[large]-np.log(2*tt[large])+np.log1p(-np.exp(-2*tt[large]))
        log_sinhc[tt <= 1e-6] = tt[tt <= 1e-6]**2/6
        kernel = np.exp(-(rr*rr+ss*ss)/(4*cv*(1-rho*rho))+log_sinhc)
        prefactor = 4*math.pi*(2*math.pi)**(-1.5)*(cv*cv*(1-rho*rho))**(-.75)
        ww = weight*r*u*np.sqrt(rp)
        pair_fidelity = float(prefactor*np.dot(ww, kernel@ww))**2
        pair.append({"rho": rho, "fidelity": pair_fidelity})
    assert abs(pair[0]["fidelity"]-(1-float(fit.fun))**2) < 2e-10
    result = {"beta": beta, "dimension": size, "quadrature": nquad,
              "perron": lam, "class_second_ratio": float(vals[-2]/lam),
              "full_theta_norm_before_quadrature_renormalization": norm_before,
              "global_coordinate_variance": variance,
              "global_coordinate_radial_cumulant": gamma,
              "beta_times_radial_cumulant": beta*gamma,
              "global_coordinate_eighth_moment": moment[8],
              "best_radial_gaussian_variance": float(fit.x),
              "best_radial_gaussian_infidelity": float(fit.fun),
              "beta2_times_gaussian_infidelity": beta*beta*float(fit.fun),
              "positive_polynomial_infidelity": repaired_loss,
              "beta4_times_positive_polynomial_infidelity": beta**4*repaired_loss,
              "two_cell_correlated_gaussian": pair}
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="cg_checks.json")
    args = parser.parse_args()
    exact = rational_checks()
    with threadpool_limits(limits=1):
        cells = [cell(beta) for beta in (16, 32, 64, 128, 256, 512)]
        refinements = [cell(beta, nquad=900, scale_cutoff=9) for beta in (32, 256)]
    refinements_record = []
    for refined in refinements:
        old = next(c for c in cells if c["beta"] == refined["beta"])
        diffs = {k: abs(old[k]-refined[k]) for k in
                 ("perron", "global_coordinate_variance", "global_coordinate_radial_cumulant",
                  "best_radial_gaussian_infidelity", "positive_polynomial_infidelity")}
        assert max(diffs.values()) < 3e-9, diffs
        refinements_record.append({"beta": old["beta"], "differences": diffs})
    gamma_target = 115*math.sqrt(2)/128
    fidelity_target = 2645/196608
    assert abs(cells[-1]["beta_times_radial_cumulant"]/gamma_target-1) < .02
    assert abs(cells[-1]["beta2_times_gaussian_infidelity"]/fidelity_target-1) < .02
    assert cells[-1]["positive_polynomial_infidelity"] < cells[-1]["best_radial_gaussian_infidelity"]/1000
    result = {"scope": "Exact rational witness algebra; floating actual continuous SU2 cell diagnostics. No interval certificate, no 4D Gibbs sampling.",
              "status": "PASS", "numpy": np.__version__, "scipy": scipy.__version__,
              "seed": 2026120943, "exact": exact, "actual_cells": cells,
              "refinements": refinements_record,
              "expected_radial_cumulant_coefficient": gamma_target,
              "expected_gaussian_infidelity_coefficient": fidelity_target}
    Path(args.out).write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"status": "PASS", "exact": exact,
                      "continuous_cells": len(cells), "refinements": len(refinements),
                      "last_radial_cumulant_scaled": cells[-1]["beta_times_radial_cumulant"],
                      "last_gaussian_loss_scaled": cells[-1]["beta2_times_gaussian_infidelity"],
                      "last_polynomial_loss_scaled": cells[-1]["beta4_times_positive_polynomial_infidelity"]}, indent=2))


if __name__ == "__main__":
    main()
