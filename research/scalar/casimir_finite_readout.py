"""Uniform analytic remainder and independent pointwise real-shift checks."""
from fractions import Fraction as F
from collections import Counter
from functools import cache
from itertools import product
from math import cos, cosh, exp, factorial

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import kv

from scalar.trace_short_time_gram import strictly_positive


def budgets(tau, sigma, time_limit, step, diff, e):
    angular = tau**2/(16*e**2*sigma**2)
    time = tau**2*(4/e**2+27/e**3)/(4*(time_limit+2*sigma)**2)
    sampling = tau**2*step/4*(3/(2*e*sigma))**3
    stencil = (diff**2/3*(2/(e*(2*sigma-diff)))**2
               +diff**4/36*(4/(e*(2*sigma-2*diff)))**4)
    return stencil, angular+time+sampling


def trace_matrices(weights):
    # Units h=1. Each offset is counted in units of the finite difference d=1/4.
    offsets = {(0, 0, 0, 0): -8}
    for axis in range(4):
        for sign in (-1, 1):
            offsets[tuple(sign if i == axis else 0 for i in range(4))] = 1
    terms = Counter()
    for left, right in product(offsets, repeat=2):
        z = tuple(a+b for a, b in zip(left, right))
        terms[z[0],sum(i*i for i in z[1:])] += offsets[left]*offsets[right]

    @cache
    def bilaplacian(k):
        return 256*sum(F(n*16**4, ((k+t)**2+radius)**4)
                       for (t, radius), n in terms.items())
    def second(fn, x, step):
        return fn(x)-2*fn(x+step)+fn(x+2*step)

    def form(b):
        return sum(w*second(bilaplacian, 4*(b+4)+k, 4)
                   for k, w in enumerate(weights, 1))
    @cache
    def entry(b):
        near = second(lambda k: F(1, k**8), b, 1)
        far = second(lambda k: F(1, k**8), b+4, 1)
        return near, far, form(b)
    return [[[entry(1+i+j)[index] for i in range(6)] for j in range(6)] for index in range(3)]


def main():
    tau, sigma, horizon, step, diff = F(1), F(2), F(8), F(1, 4), F(1, 4)
    e_lower = sum(F(1, factorial(k)) for k in range(11))
    lo, hi = budgets(tau, sigma, horizon, step, diff, e_lower)
    assert lo < F(806, 10**6) and hi < F(6702, 10**6)
    def weight(t):
        return (t**3-max(t*t-1, 0.)**1.5)/6
    times = np.arange(1, 33)/4
    weights = np.array([quad(weight, t-0.25, t, epsabs=1e-13)[0] for t in times])
    rng = np.random.default_rng(20261202)
    momenta = [np.zeros(3)] + [rng.normal(size=3)*b for b in (.1, .5, 2., 6.) for _ in range(20)]
    for p in momenta:
        for m in (0., .01, .1, .5, 1., 2., 4.):
            energy = np.hypot(np.linalg.norm(p), m)
            smooth = exp(-4*energy)
            actual = smooth*(1-.5*m*m*kv(2, m)) if m else 0.
            sd = 2*(cosh(energy/4)-1-sum(1-cos(x/4) for x in p))/.25**2
            readout = smooth*sd**2*(weights @ np.exp(-times*energy))
            assert readout-float(lo) <= actual + 1e-13
            assert actual <= readout+float(hi)+1e-13
    # Positive lower weights, integrated on each node cell.
    lower_weights = []
    for k in range(1, 33):
        a, b = F(k-1, 4), F(k, 4)
        lower_weights.append((b**4-a**4)/24 if k <= 4 else (b**2-a**2)/12)
    g, far, measured = trace_matrices(weights)
    _, _, lower_measured = trace_matrices(lower_weights)
    g64, pre, measure = (np.array(mat, float) for mat in (g, far, measured))
    for size in (1, 3, 6):
        a, b, c = [mat[:size, :size] for mat in (g64, pre, measure)]
        print("time-difference trace directions",size,
              "worst buffered residual before/after",
              eigvalsh(b, a)[-1], eigvalsh(b-c, a)[-1],
              "score/near range",eigvalsh(c, a)[[0,-1]])
    bound = F(1266, 10000)
    assert strictly_positive([[bound*g[i][j]-far[i][j]+lower_measured[i][j]
                              for i in range(6)] for j in range(6)])
    assert not strictly_positive([[F(1283,10000)*g[i][j]-far[i][j]
                                  for i in range(6)] for j in range(6)])
    print("rational majorants", float(lo), float(hi))
    print("567 momentum/mass combinations including rest and lightlike passed")


if __name__ == "__main__":
    main()
