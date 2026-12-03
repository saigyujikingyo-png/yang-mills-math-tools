"""Antipodal differences, squared-distance interpolation, and local energy windows.

Run with Python 3 and NumPy. No files are written. The polynomial checks use
fractions. The matrix tests and the scale checks use double precision.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, cosh, exp, factorial, log, prod, sin, pi, sinh, tanh
import numpy as np


def check(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def coefficient(m, j):
    if j == 0:
        return Q(1)
    a = Q(m * comb(m + j, 2 * j), m + j)
    assert a == Q(prod(m*m - k*k for k in range(j)), factorial(2*j))
    return a


def lagrange(nodes):
    return [prod((1-y)/(x-y) for y in nodes if y != x) for x in nodes]


def rational_checks():
    t = Q(3, 2)
    y = t + 1/t - 2
    def c(m):
        return (t**m + t**(-m))/2
    for m in range(1, 16):
        series = Q(0)
        for j in range(m+1):
            gamma = sum((-1)**(j-i) * comb(2*j, j+i)*c(i) for i in range(-j, j+1))
            assert gamma == y**j
            series += coefficient(m, j) * gamma
            ns = [Q(i*i, m*m) for i in range(j+1)]
            assert series == sum(a*c(i) for i, a in enumerate(lagrange(ns)))
        assert series == c(m)
    # q_l = P(sum Geom(1-r_j) > l), including a degenerate r_j = 0.
    for grid in ([0, 1, 4, 7], [1, 5, 7], [0, 3], [4]):
        nodes = [Q(i*i, 81) for i in grid]
        weights = lagrange(nodes)
        cutoff = 18
        pmf = [Q(1)] + [Q(0)]*cutoff
        for r in nodes:
            pmf = [sum(pmf[i]*(1-r)*r**(j-i-1) for i in range(j))
                   for j in range(cutoff+1)]
        for l in range(cutoff+1):
            prob = 1-sum(pmf[:l+1])
            assert prob == sum(a*r**l for a, r in zip(weights, nodes))
        direct = sum(a*c(i) for a, i in zip(weights, grid))
        assert 0 < direct < c(9)
    print("exact: 135 difference/interpolation identities, 76 geometric tails")


def pmf(m, x):
    y = 4*sinh(x/2)**2
    p = np.array([float(coefficient(m, j))*y**j/cosh(m*x) for j in range(m+1)])
    check(p.sum(), 1)
    check(p @ np.arange(m+1), m*tanh(x/2)*tanh(m*x))
    return p


def bernoulli_pmf(m, x):
    y = 4*sinh(x/2)**2
    p = np.ones(1)
    for i in range(1, m+1):
        s = 4*sin((2*i-1)*pi/(4*m))**2
        p = np.convolve(p, [s/(s+y), y/(s+y)])
    return p


def matrices():
    energies = np.array([.17, .41, .8, 1.3, 1.9])
    a = np.array([[1., 0., .1, .2], [0., 1., -.2, .1], [.1, .1, 1., .1],
                  [0., .2, -.2, .5], [.1, .1, .1, -.2]])
    m, h, cutoff = 32, .25, 2
    def g(w):
        return pmf(m, h*w)[:cutoff+1].sum()
    weights = np.array([g(w) for w in energies])
    assert np.all(np.diff(weights) < 0)
    threshold, high = .45, .75
    gram = a.T @ a
    narrow = a[energies <= threshold].T @ a[energies <= threshold]
    wide = a[energies < high].T @ a[energies < high]
    filt = (a.T*weights) @ a
    ns = [Q(i*i, m*m) for i in range(cutoff+1)]
    # Reconstruct H using only readings at P/2, P/2-h, P/2-2h.
    measured = sum(float(c) * ((a.T * (np.cosh(i*h*energies) /
                                         np.cosh(m*h*energies))) @ a)
                   for i, c in enumerate(lagrange(ns)))
    check(filt, measured)
    for mat in (filt-g(threshold)*narrow, gram-filt,
                g(high)*gram+(1-g(high))*wide-filt):
        assert np.linalg.eigvalsh(mat).min() >= -2e-11
    k = np.trace(gram @ gram)
    cost = np.sqrt(np.maximum(np.linalg.eigvalsh(filt), 0.)).sum()**2
    d = np.sqrt(np.diag(filt))
    d /= d.sum()
    trial = np.sum(np.diag(filt)/d)
    assert cost <= trial+1e-10
    actual = np.trace(narrow)
    bound = (k*cost/g(threshold))**(1/3)
    assert actual <= bound+1e-10
    proj = np.diag([1., 1., 0., 0.])
    bound_p = np.sqrt(2*k) + np.trace((np.eye(4)-proj) @ filt)/g(threshold)
    assert actual <= bound_p+1e-10
    # The first two probes alone disprove a rank-one low-output claim.
    sig = (filt-g(high)*gram)[:2, :2]
    trace_count = np.trace(sig)**2 / np.trace(sig @ sig)
    assert np.trace(sig)>0 and 1 < trace_count <= np.linalg.matrix_rank(wide)
    print(f"matrix: true {actual:.8f}, nuclear {bound:.8f}, trial "
          f"{(k*trial/g(threshold))**(1/3):.8f}, two-probe count {trace_count:.8f}")


def scales():
    # A fixed-D inner refinement has an even-Poisson limit.
    D, w, cutoff = 6., .9, 2
    limit = sum((D*w)**(2*j)/factorial(2*j) for j in range(cutoff+1))/cosh(D*w)
    out = []
    for m in (8, 32, 128):
        p = bernoulli_pmf(m, D*w/m)
        check(p, pmf(m, D*w/m))
        out.append(p[:cutoff+1].sum())
    assert abs(out[2]-limit) < abs(out[1]-limit) < abs(out[0]-limit)
    print("fixed-D refinement:", *(f"{v:.9f}" for v in (*out,limit)))
    for D in (12., 48., 192.):
        m = int(8*D)
        # L is floor(D/2). Each value is the finite lattice multiplier.
        vals = [bernoulli_pmf(m, D*v/m)[:int(D/2)+1].sum() for v in (.5, 1.5)]
        print(f"D={D:.0f}, h=1/8, multipliers at .5,1.5: {vals[0]:.10g} {vals[1]:.10g}")
    # An inert high-multiplicity factor defeats the global rank-shift condition.
    P = 40
    count = int(exp(P/2))
    thermal_ground = 1 / ((1+exp(-2*P))*(1+count*exp(-.75*P)))
    assert P**3 <= count+1 and .75 < 1 < 2 and thermal_ground > .9999
    tau = 2.
    active = (exp(-2*tau)+exp(-2*(P-tau)))/(1+exp(-2*P))
    z = 1+count*exp(-.75*P)
    check(sum(w*active/z for w in (1.,count*exp(-.75*P))), active)
    print(f"spectator: bad input mass >= {thermal_ground:.10f}, active C(2)={active:.10f}")


def split():
    # One localized flip at each site. The two sides can share the energy budget.
    for n in range(2, 10):
        need = min(max(sum(z), n-sum(z)) for z in product([0, 1], repeat=n))
        assert need == (n+1)//2
    # Test the two-arm row after clustering with d mu(x) = e^{-x} dx.
    # The k-fold measure at tau has Laplace transform (1+tau+b)^(-k).
    tau = 1.
    def mass(k):
        return (1-exp(-(1+tau)*E)*sum(((1+tau)*E)**l/factorial(l)
                                     for l in range(k)))/(1+tau)**k
    # h is chosen so that log 2 / h = E. For this numeric test use
    # exponential nodes b_j=(n+j)*h with h rational and set E=log 2 / h.
    h = Q(1, 2)
    E = log(2)/float(h)
    vals = []
    for n in (4, 16, 64):
        bs = [h*(n+i) for i in range(n)]
        cs = [prod(t/(t-b) for t in bs if t != b) for b in bs]
        def response(k):
            return sum(a/(2+b)**k for a, b in zip(cs, bs))
        vals.append(float(response(2)*response(3)))
    target = mass(2)*mass(3)
    assert abs(vals[2]-target) < abs(vals[1]-target) < abs(vals[0]-target)
    print("split 2+3, simulated and limit:", *(f"{z:.9f}" for z in (*vals,target)))


if __name__ == "__main__":
    rational_checks()
    matrices()
    scales()
    split()
