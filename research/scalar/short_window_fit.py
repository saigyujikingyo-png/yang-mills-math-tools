"""Checks for the short-time stress trace and finite-strip spectral certificates."""
from fractions import Fraction as F
from itertools import product
from math import exp, factorial, log, pi, prod, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import k1
import sympy as sp

from scalar.trace_short_time_gram import moment, pencil, strictly_positive


def trace_certificate():
    c = F(1, 2)
    # p(z) in ordinary powers.
    p = [F(1, 1000), -F(301, 2000), F(497, 125), -F(589, 20), F(7523, 125)]
    x = sp.Symbol('x')
    shifted = sp.Poly(sum(a * (x+c)**j for j, a in enumerate(p)), x)
    assert [shifted.nth(j)*1000 for j in range(5)] == [1000, 11830, 50077, 90918, 60184]
    b = [[moment(2+i+j) for i in range(5)] for j in range(5)]
    ratio = sum(p[i]*p[j]*b[i][j] for i, j in product(range(5), repeat=2))/(c*moment(1))
    assert ratio < F(917, 10**9) and strictly_positive(pencil(5, c))
    v = sp.Matrix([c**j for j in range(5)])
    optimum = 1/(c*moment(1)*(v.T*sp.Matrix(b).inv()*v)[0])
    a = np.array([[float(moment(1+i+j)) for i in range(5)] for j in range(5)])
    nodes, vecs = eigh(np.array(b, dtype=float), a)
    weights = (a[0] @ vecs)**2
    for k in range(10):
        assert abs((weights*nodes**k).sum()/float(moment(1+k))-1) < 5e-12
    actual = quad(lambda u: exp(-u)*(-np.expm1(-u))**2*u**7, 0., log(2))[0]
    actual /= factorial(7)*float(moment(1))
    print("physical trace: explicit, optimal limiting upper, actual limiting fraction",
          float(ratio), float(optimum), actual)
    print("five exactly moment-matching nodes (numerical display)", nodes)


def strip_factor(t, s, length):
    return sin(pi*(t-s)/(2*length))/sin(pi*(t+s)/(2*length))


def strip_checks():
    seeds = np.random.default_rng(20261202)
    for length in (9., 15., 25.):
        nodes = np.array([1., 1.3, 1.7, 2.])
        t = 0.45*length
        factors = [abs(strip_factor(t, s, length)) for s in nodes]
        assert prod(factors) <= exp(-pi*len(nodes)*min(nodes)/(2*t))
        for _ in range(24):
            energies = seeds.uniform(-3, 3, 7)
            trial = np.array([-2.4, -1.5, 2., 2.6])
            # Normalize at the nearer boundary for each signed-frequency branch.
            masses = seeds.uniform(0, 1, 7)*np.exp(np.minimum(energies, 0)*length)
            model = seeds.uniform(0, 1, 4)*np.exp(np.minimum(trial, 0)*length)
            f = lambda s: masses @ np.exp(-s*energies)
            g = lambda s: model @ np.exp(-s*trial)
            delta = sum(abs(f(s)-g(s))/prod(abs(strip_factor(s, q, length)) for q in nodes if q != s)
                        for s in nodes)
            bound = max(f(0), f(length)) + max(g(0), g(length))
            err = (bound+delta)*prod(factors)+delta
            assert abs(f(t)-g(t)) <= err
            budget = exp(.5*t)*(g(0)*exp(-1.5*t)+g(length)*exp(-1.5*(length-t))+err)
            assert masses[abs(energies) <= .5].sum() <= budget
    print("72 signed thermal comparisons and three strip-product bounds passed")


def positive_fits():
    # Exact four-moment equality, with a gapless continuum in the second law.
    z = sp.Symbol("z")
    nodes = [sp.Rational(i, 8) for i in range(1, 5)]
    def average(p):
        return 4*sp.integrate(sp.expand(p), (z, sp.Rational(3, 4), 1))
    coefficients = [average(prod((z-b)/(a-b) for b in nodes if a != b)) for a in nodes]
    mass = sum(max(v, 0) for v in coefficients)
    for k in range(4):
        high = sum(max(v, 0)*a**k for a, v in zip(nodes, coefficients))
        low = average(z**k) + sum(max(-v, 0)*a**k for a, v in zip(nodes, coefficients))
        assert high == low
    print("exact four equal moments, hidden gapless weight", 1/mass)
    # A physically scaled strip example with exact fits: apply the analytic envelope.
    k, a, m, u = 144, 1., 1., .5
    t = sqrt(pi*k*a/(2*m))
    print("K=144, strip length >= 2t, evaluation t", t,
          "absolute upper with both endpoint bounds <=1", 4*exp(-(m-u)*t))

    # Disregard the common 1/(4 pi^2) here. A common UV tail cancels in the difference.
    times = (1., 2., 3.)
    kernel = lambda t, s: sqrt(s)*k1(t*sqrt(s))/t if s > 0 else 1/t**2
    shells = np.array([[kernel(t, mass**2) for mass in (1, 2, 3)] for t in times])
    low = np.array([quad(lambda s: s**2*kernel(t, s), 0., .25,
                         epsabs=1e-15, epsrel=1e-13)[0] for t in times])
    coeffs = np.linalg.solve(shells, low)
    assert np.allclose(shells @ np.maximum(coeffs, 0),
                       low+shells @ np.maximum(-coeffs, 0), atol=1e-15, rtol=0)
    print("4D free generalized scalar, signed mass-shell coefficients", coeffs)


if __name__ == "__main__":
    trace_certificate()
    strip_checks()
    positive_fits()
