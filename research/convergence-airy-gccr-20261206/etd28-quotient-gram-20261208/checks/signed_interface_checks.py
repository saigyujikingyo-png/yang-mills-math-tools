#!/usr/bin/env python3
"""Finite algebra regressions, not samples of the Wilson measure."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import random
import numpy as np
from scipy.integrate import quad


def mean(p, x):
    return sum((a*b for a, b in zip(p, x)), F(0))


def covariance(p, x, y):
    return mean(p, [a*b for a, b in zip(x, y)])-mean(p, x)*mean(p, y)


def cumulant(p, x, y, z):
    mx, my, mz = mean(p, x), mean(p, y), mean(p, z)
    return mean(p, [(a-mx)*(b-my)*(c-mz) for a, b, c in zip(x, y, z)])


def exact_pairing(rng):
    for _ in range(256):
        n = 2*rng.randint(2, 12)
        weights = [F(rng.randint(1, 99), rng.randint(1, 13)) for _ in range(n)]
        obs = [F(rng.randint(-20, 20), 20) for _ in range(n)]
        j = [i ^ 1 for i in range(n)]
        z = sum(weights)
        p = [w/z for w in weights]
        q = [(weights[i]+weights[j[i]])/(2*z) for i in range(n)]
        delta = [(weights[i]-weights[j[i]])/(weights[i]+weights[j[i]]) for i in range(n)]
        even = [(obs[i]+obs[j[i]])/2 for i in range(n)]
        odd = [(obs[i]-obs[j[i]])/2 for i in range(n)]
        assert mean(p, obs) == mean(q, [a+b*c for a, b, c in zip(even, odd, delta)])
        tv = sum(abs(p[i]-p[j[i]]) for i in range(n))/2
        assert mean(q, [abs(x) for x in delta]) == tv
        assert abs(mean(p, odd)) <= tv
    return 256


def exact_conditioning(rng):
    states = list(product((-1, 1), repeat=4))
    nonzero_correction = 0
    for _ in range(128):
        w = [F(rng.randint(1, 20)) for _ in states]
        p = [x/sum(w) for x in w]
        s = [F(x[0]) for x in states]
        x = [F(2*x[2]+x[1]) for x in states]
        y = [F(x[3]-2*x[1]) for x in states]
        keys = sorted(set(z[:2] for z in states))
        pp, ss, mx, my, cv = [], [], [], [], []
        for key in keys:
            inds = [i for i, z in enumerate(states) if z[:2] == key]
            mass = sum(p[i] for i in inds)
            pc = [p[i]/mass for i in inds]
            xx, yy = [x[i] for i in inds], [y[i] for i in inds]
            pp.append(mass)
            ss.append(F(key[0]))
            mx.append(mean(pc, xx))
            my.append(mean(pc, yy))
            cv.append(covariance(pc, xx, yy))
        correction = covariance(pp, ss, cv)
        nonzero_correction += correction != 0
        assert cumulant(p, s, x, y) == cumulant(pp, ss, mx, my)+correction
    assert nonzero_correction > 0
    return {"cases": 128, "nonzero_source_correction": nonzero_correction}


def exact_orbit(rng):
    cases = 0
    for r in range(1, 7):
        for _ in range(16):
            orbits = []
            for y in (-1, 1):
                a = F(rng.randint(1, 20), rng.randint(1, 7))
                xi = [F(rng.randint(-9, 9), 10) for _ in range(r)]
                orbits.append((y, a, xi))
            total, signed, absolute, wrong = F(0), F(0), F(0), F(0)
            for y, a, xi in orbits:
                posterior = F(y)
                for u in xi:
                    posterior *= u
                detector = 1 if posterior >= 0 else -1
                for g in product((-1, 1), repeat=r):
                    weight, sign = a, F(y)
                    for u, bit in zip(xi, g):
                        weight *= 1+bit*u
                        sign *= bit
                    total += weight
                    signed += weight*sign
                    absolute += weight*abs(posterior)
                    if sign != detector:
                        wrong += weight
            qnorm = sum(a for _, a, _ in orbits)
            expected, c = F(0), F(0)
            for y, a, xi in orbits:
                val = F(y)
                for u in xi:
                    val *= u
                expected += a*val/qnorm
                c += a*abs(val)/qnorm
            assert signed/total == expected
            assert absolute/total == c
            assert wrong/total == (1-c)/2
            cases += 1
    return cases


def homotopy(rng):
    errors = []
    for _ in range(64):
        n = 18
        base = np.array([rng.uniform(.1, 2) for _ in range(n)])
        energy = np.array([rng.uniform(-3, 3) for _ in range(n)])
        sign = np.array([rng.choice((-1, 1)) for _ in range(n)], dtype=float)
        def values(t):
            w = base*np.exp(-t*energy)
            p = w/w.sum()
            b = p@sign
            return b, p@(sign*energy)-b*(p@energy)
        integral, _ = quad(lambda t: values(t)[1], 0, 1, epsabs=2e-12, epsrel=2e-12)
        err = abs(values(1)[0]-values(0)[0]+integral)
        errors.append(err)
        assert err < 5e-12
        p = base/base.sum()
        qx, qy = np.array([[rng.uniform(0, 8) for _ in range(n)] for _ in range(2)])
        ex, ey = np.array([[rng.uniform(-2, 2) for _ in range(n)] for _ in range(2)])
        def k3(a, b, c):
            return p@((a-p@a)*(b-p@b)*(c-p@c))
        def sd(a):
            return np.sqrt(p@((a-p@a)**2))
        lhs = abs(k3(sign, qx+ex, qy+ey)-k3(sign, qx, qy))
        rhs = 2*(sd(ex)*sd(qy)+sd(qx)*sd(ey)+sd(ex)*sd(ey))
        assert lhs <= rhs+1e-12
    return {"cases": 64, "max_abs_error": max(errors), "l2_adapter_cases": 64}


def moving_observable_regression():
    a = {-1: F(1, 3), 1: F(2, 3)}
    slope = {-1: F(1, 8), 1: F(-1, 4)}
    derivative = sum(a[y]*y*slope[y] for y in a)
    assert derivative == F(-5, 24)
    assert derivative != F(0)
    return {"exact_derivative": str(derivative), "omitted_score_only_result": "0"}


if __name__ == "__main__":
    rng = random.Random(20261208028)
    result = {
        "scope": "Exact finite probability algebra and floating quadrature; no Wilson Gibbs sampling.",
        "pairing_exact_cases": exact_pairing(rng),
        "conditional_cumulant": exact_conditioning(rng),
        "orbit_classifier_exact_cases": exact_orbit(rng),
        "fixed_sign_homotopy": homotopy(rng),
        "moving_observable_guard": moving_observable_regression(),
        "status": "ALL CHECKS PASS",
    }
    output = json.dumps(result, indent=2)
    print(output)
    Path(__file__).with_name("signed_interface_results.json").write_text(output+"\n")
