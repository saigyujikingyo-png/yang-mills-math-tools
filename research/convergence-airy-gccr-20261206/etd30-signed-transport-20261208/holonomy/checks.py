#!/usr/bin/env python3
"""ETD30 H1-H5 finite controls; no Wilson Gibbs or formal-kernel claim."""
from __future__ import annotations

import hashlib
import json
import math
import platform
import random
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy
from numpy.polynomial.legendre import leggauss
from scipy import special
from scipy.integrate import simpson

ROOT = Path(__file__).resolve().parent
REPORT = {"status": "RUNNING", "scope": "exact rational finite algebra and floating continuous group/orbit controls; no interacting Wilson sampling", "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "counts": {}, "errors": {}, "examples": {}}


def qmul(a, b):
    w, x, y, z = a
    v, r, s, t = b
    return (w*v-x*r-y*s-z*t, w*r+x*v+y*t-z*s,
            w*s-x*t+y*v+z*r, w*t+x*s-y*r+z*v)


def qi(a):
    return (a[0], -a[1], -a[2], -a[3])


def comm(a, b):
    return qmul(qmul(qmul(a, b), qi(a)), qi(b))


def stereo(vals, den=7):
    s = sum(v*v for v in vals)
    z = den*den+s
    return (F(den*den-s, z), *(F(2*den*v, z) for v in vals))


def mat(q):
    w, x, y, z = map(float, q)
    return np.array([[w+1j*x, y+1j*z], [-y+1j*z, w-1j*x]], complex)


def symrep(u, dim):
    d = dim-1
    a, b, c, e = u[0, 0], u[0, 1], u[1, 0], u[1, 1]
    out = np.zeros((dim, dim), complex)
    for k in range(dim):
        for l in range(dim):
            value = 0j
            for r in range(max(0, l-(d-k)), min(k, l)+1):
                value += (math.comb(k, r)*math.comb(d-k, l-r)
                          * a**r*c**(k-r)*b**(l-r)*e**(d-k-l+r))
            out[l, k] = value*math.sqrt(math.comb(d, k)/math.comb(d, l))
    return out


def character(n, theta):
    if abs(theta) < 1e-13:
        return float(n)
    if abs(theta-math.pi) < 1e-13:
        return float(((-1)**(n-1))*n)
    return math.sin(n*theta)/math.sin(theta)


def exact_controls():
    rng = random.Random(301208)
    unit = (F(1), F(0), F(0), F(0))
    imag_i = (F(0), F(1), F(0), F(0))
    imag_j = (F(0), F(0), F(1), F(0))
    counts = {"support": 0, "zero_trace_flip": 0, "common_gauge_word": 0, "fricke_identity": 0}
    for _ in range(80):
        p = stereo([rng.randint(-9, 9) for _ in range(3)])
        q = stereo([rng.randint(-9, 9) for _ in range(3)])
        g = stereo([rng.randint(-9, 9) for _ in range(3)])
        c = comm(p, q)
        assert qmul(c, q)[0] == q[0]
        counts["support"] += 1
        assert comm(qmul(p, imag_j), imag_i) == tuple(-x for x in comm(p, imag_i))
        counts["zero_trace_flip"] += 1
        gp = qmul(qmul(g, p), qi(g))
        gq = qmul(qmul(g, q), qi(g))
        assert comm(gp, gq) == qmul(qmul(g, c), qi(g))
        assert comm(gp, gq)[0] == c[0]
        counts["common_gauge_word"] += 1
        pp = sum(x*x for x in p[1:])
        qq = sum(x*x for x in q[1:])
        pq = sum(x*y for x, y in zip(p[1:], q[1:]))
        assert 1-c[0] == 2*(pp*qq-pq*pq)
        counts["fricke_identity"] += 1
    # A common gauge-randomized noncommuting pair keeps the physical word fixed.
    assert comm(imag_i, imag_j) == tuple(-x for x in unit)
    for den in [10, 101]:
        q = stereo([den-1, 0, 0], den)
        a = float(q[0])
        # Positive source W=exp(h Re(CQ)); choose h so ha=4 exactly.
        h = 4/a
        assert abs(math.tanh(h*a)-math.tanh(4)) < 1e-15
    REPORT["counts"]["exact_rational"] = counts
    REPORT["examples"]["support_source_bias_ha4"] = math.tanh(4)


def conditional_schur():
    zg, zw = leggauss(20)
    phis = np.arange(32)*2*math.pi/32
    axis = np.array([1., 2., 3.])/math.sqrt(14)
    err = 0.
    reps = 0
    for theta in [.19, .7, math.pi/2, 2.21]:
        q = np.r_[math.cos(theta), math.sin(theta)*axis]
        for dim in [2, 3, 4, 6]:
            integ = np.zeros((dim, dim), complex)
            for z, wz in zip(zg, zw):
                for phi in phis:
                    v = np.array([math.sqrt(1-z*z)*math.cos(phi),
                                  math.sqrt(1-z*z)*math.sin(phi), z])
                    conjugated = np.r_[math.cos(theta), math.sin(theta)*v]
                    c = qmul(conjugated, qi(q))
                    integ += (wz/64)*symrep(mat(c), dim)
            expected = character(dim, theta)/dim*symrep(mat(qi(q)), dim)
            err = max(err, float(np.max(abs(integ-expected))))
            assert np.max(abs(integ-expected)) < 2e-12
            reps += 1
    # Finite grids checking the analytical all-spin envelope; equality at n=2.
    envelope_count = 0
    for theta in np.linspace(.0001, math.pi-.0001, 151):
        a = abs(math.cos(theta))
        vals = np.array([abs(character(n, theta))/n for n in range(2, 402, 2)])
        assert vals.max() <= a+2e-12
        assert abs(vals[0]-a) < 2e-12
        envelope_count += 1
    REPORT["counts"]["H1_continuous_full_matrix_integrals"] = reps
    REPORT["counts"]["H1_angle_grids_even_dimensions_2_through_400"] = envelope_count
    REPORT["errors"]["H1_schur_max_abs"] = err


def two_orbit_controls():
    z, w = leggauss(96)
    err = 0.
    count = 0
    for theta1, theta2 in [(.3, .8), (1.1, 1.4),
                           (math.acos(.1), math.acos(.1)),
                           (math.pi/2, .9)]:
        a = math.cos(theta1)*math.cos(theta2)
        b = math.sin(theta1)*math.sin(theta2)
        xs = a+b*z
        for n in range(1, 33):
            integral = float(np.dot(w, special.eval_chebyu(n-1, xs))/2)
            expected = character(n, theta1)*character(n, theta2)/n
            err = max(err, abs(integral-expected))
            assert abs(integral-expected) < 3e-12
            count += 1
    REPORT["counts"]["H2_two_orbit_character_moments"] = count
    REPORT["errors"]["H2_uniform_trace_moment_max_abs"] = err
    REPORT["examples"]["H2_same_a_point1_support"] = [-.98, 1.]


def four_envelope(a, k):
    s4 = (1-a*a)**2
    even = 1-(math.pi**2/8-1)/s4
    odd = 2*a**4*k*(k+1)*(2*k+1)/3+1/(4*s4*k)
    return even, odd, odd/even


def four_density(angles, theta, nmax=4096):
    ns = np.arange(1, nmax+1, dtype=float)
    coeff = ns.copy()
    for ang in angles:
        b = np.sin(ns*ang)/(ns*math.sin(ang))
        if abs(math.cos(ang)) < 1e-14:
            b[1::2] = 0.
        coeff *= b
    chis = np.empty((nmax, len(theta)))
    inner = np.sin(theta)
    regular = np.abs(inner) > 1e-12
    chis[:, regular] = np.sin(ns[:, None]*theta[None, regular])/inner[None, regular]
    for j in np.flatnonzero(~regular):
        chis[:, j] = ns if theta[j] < math.pi/2 else ns*(-1.)**(ns-1)
    return coeff@chis


def sine_cubic(x):
    y = np.mod(x, 2*math.pi)
    return y*(math.pi-y)*(2*math.pi-y)/12


def four_equal_closed(ang, theta):
    f = sine_cubic
    return (3*f(theta)-2*(f(theta+2*ang)+f(theta-2*ang))
            +.5*(f(theta+4*ang)+f(theta-4*ang))) / (8*math.sin(ang)**4*np.sin(theta))


def four_orbit_controls():
    theta = np.linspace(0, math.pi, 257)
    count = 0
    maxratio = 0.
    closed_err = 0.
    weighted = 0
    for vals in [[.1]*4, [.1, -.1, .04, -.07], [.02]*4, [0., .1, -.1, .07]]:
        a = max(abs(x) for x in vals)
        angles = [math.acos(x) for x in vals]
        p = four_density(angles, theta)
        pe = (p+p[::-1])/2
        po = (p-p[::-1])/2
        k = max(1, int(1/(2*a*math.sqrt(1-a*a)))) if a else 1
        even, odd, bound = four_envelope(a, k)
        tail = 1/(math.prod(math.sin(x) for x in angles)*4096)
        assert pe.min() >= even-tail-2e-11
        assert abs(po).max() <= odd+tail+2e-11
        assert np.min(p) > 0
        maxratio = max(maxratio, float(np.max(abs(po)/pe)))
        if vals[0] == vals[1] == vals[2] == vals[3]:
            truth = four_equal_closed(angles[0], theta[1:-1])
            ee = float(np.max(abs(p[1:-1]-truth)))
            closed_err = max(closed_err, ee)
            assert ee <= tail+2e-10
        for strength in [-64., -8., -1., 0., 1., 8., 64.]:
            wt = np.exp(strength*np.cos(theta)-abs(strength))*np.sin(theta)**2
            z0 = simpson(wt*p, x=theta)
            z1 = simpson(wt*p[::-1], x=theta)
            assert abs((z0-z1)/(z0+z1)) <= bound+2e-9
            weighted += 1
        count += 1
    e, o, c = four_envelope(.1, 5)
    assert c < .096
    REPORT["counts"]["H3_four_anchor_backgrounds"] = count
    REPORT["counts"]["H3_positive_terminal_quadratures"] = weighted
    REPORT["errors"]["H3_closed_vs_4096_modes_max_abs"] = closed_err
    REPORT["examples"]["H3_a_point1_K5"] = {"even_lower": e, "odd_upper": o, "bias_upper": c, "sampled_max_ratio": maxratio, "uniform_series_tail_max": 1/((1-.1**2)**2*4096)}


def heat_sphere(t, us, ellmax=64):
    ell = np.arange(ellmax+1)
    coeff = (2*ell+1)*np.exp(-4*ell*(ell+1)*t)
    h = np.polynomial.legendre.legval(us, coeff)
    return h, coeff


def heat_tail_log10(t, l):
    ratio = (2*l+5)/(2*l+3)*math.exp(-8*t*(l+2))
    return (math.log(2*l+3)-4*(l+1)*(l+2)*t-math.log1p(-ratio))/math.log(10)


def heat_controls():
    phi = np.arange(256)*2*math.pi/256
    us = np.linspace(-1, 1, 101)
    maxerr = 0.
    count = 0
    examples = []
    for t in [.05, .1, .25, .5, 1.]:
        h, c = heat_sphere(t, us)
        sharp = c[1::2].sum()/c[::2].sum()
        assert np.min(h) > -2e-12
        assert np.min(np.diff(h)) > -2e-12
        assert np.max(abs((h-h[::-1])/(h+h[::-1]))) <= sharp+2e-11
        for u in [-.9, -.3, 0., .6, 1.]:
            r = math.sqrt((1+u)/2)
            x = r*np.cos(phi)
            ns = np.arange(1, 65)
            cc = ns*np.exp(-(ns*ns-1)*t)
            um0 = np.ones_like(x)
            integ = cc[0]*um0
            um1 = 2*x
            integ += cc[1]*um1
            for j in range(2, 64):
                um2 = 2*x*um1-um0
                integ += cc[j]*um2
                um0, um1 = um1, um2
            actual = float(integ.mean())
            predicted = float(heat_sphere(t, np.array([u]))[0][0])
            maxerr = max(maxerr, abs(actual-predicted))
            assert abs(actual-predicted) < 3e-11
            count += 1
        examples.append({"t": t, "sharp_trace_zero_bias": float(sharp), "orbit_uniform_error": float(c[1:].sum()), "log10_degree64_tail_upper": heat_tail_log10(t, 64)})
    REPORT["counts"]["H4_SU2_fiber_vs_S2_heat_integrals"] = count
    REPORT["errors"]["H4_heat_projection_max_abs"] = maxerr
    REPORT["examples"]["H4_heat"] = examples


def wilson_axis(beta, us):
    if beta == 0:
        return np.ones_like(us)
    r = np.sqrt((1+us)/2)
    return special.i0e(beta*r)*np.exp(beta*(r-1))/(2*special.ive(1, beta)/beta)


def wilson_controls():
    zs, ws = leggauss(256)
    phi = np.arange(512)*2*math.pi/512
    maxmoment = 0.
    maxfiber = 0.
    moments = 0
    fibers = 0
    tables = []
    _, _, basec = four_envelope(.1, 5)
    for beta in [.25, 1., 4., 16., 64., 256.]:
        h = wilson_axis(beta, zs)
        i1 = special.ive(1, beta)
        for ell in range(17):
            integ = float(np.dot(ws, h*special.eval_legendre(ell, zs))/2)
            expected = float(special.ive(2*ell+1, beta)/i1)
            maxmoment = max(maxmoment, abs(integ-expected))
            assert abs(integ-expected) < 6e-11
            moments += 1
        for u in [-1., -.5, 0., .5, 1.]:
            r = math.sqrt((1+u)/2)
            val = float(np.exp(beta*(r*np.cos(phi)-1)).mean()/(2*i1/beta))
            expected = float(wilson_axis(beta, np.array([u]))[0])
            maxfiber = max(maxfiber, abs(val-expected))
            assert abs(val-expected) < 6e-11
            fibers += 1
        nsteps = math.ceil((1+beta)*math.log(1024))
        q = float(special.ive(2, beta)/i1)
        x = q**(2*nsteps)
        ells = np.arange(1, 65)
        eig = special.ive(2*ells+1, beta)/i1
        exactpartial = float(np.sum((2*ells+1)*eig**nsteps))
        logtail = (65*2*nsteps*math.log(q)+math.log(131/(1-x)+2*x/(1-x)**2))/math.log(10)
        envelope = x*(3-x)/(1-x)**2
        universalx = 1/1024
        universalE = universalx*(3-universalx)/(1-universalx)**2
        assert exactpartial <= envelope+2e-13
        assert envelope <= universalE+2e-13
        uniform_bias = math.tanh(math.atanh(basec)+4*math.atanh(universalE))
        assert uniform_bias < .108
        small = math.exp(-beta)/special.i0e(beta)
        onebias = (1-small)/(1+small)
        deficit = 2*small/(1+small)
        tables.append({"beta": beta, "N": nsteps, "one_step_sharp_bias_rounded": onebias, "one_step_bias_deficit": deficit, "orbital_error_sum64": exactpartial, "log10_orbital_tail_after64_upper": logtail, "geometric_E": envelope, "universal_E": universalE, "universal_four_chain_bias": uniform_bias})
    REPORT["counts"]["H5_exact_Wilson_axis_character_moments"] = moments
    REPORT["counts"]["H5_Wilson_fiber_integrals"] = fibers
    REPORT["errors"]["H5_axis_moment_max_abs"] = maxmoment
    REPORT["errors"]["H5_Wilson_fiber_max_abs"] = maxfiber
    REPORT["examples"]["H5_Wilson_chains"] = tables


if __name__ == "__main__":
    exact_controls()
    conditional_schur()
    two_orbit_controls()
    four_orbit_controls()
    heat_controls()
    wilson_controls()
    REPORT["status"] = "PASS"
    REPORT["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (ROOT/"CHECKS.json").write_text(json.dumps(REPORT, indent=2, ensure_ascii=False)+"\n")
    print(json.dumps(REPORT, indent=2, ensure_ascii=False))
    print("ALL HOLONOMY CHECKS PASS")
