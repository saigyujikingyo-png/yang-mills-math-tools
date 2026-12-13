"""Test the one-bit witness independently of the radial calculations.

The conditional-Haar sampling identity is checked in rational arithmetic.
Quadratures for the KL integrals use floating-point Gauss--Legendre rules.
"""
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.special import roots_legendre
from scipy.special import xlogy


def two_child():
    n = 0
    for d, r, t in product((2, 4, 9), (F(1, 7), F(1, 2), F(7, 8)),
                           (F(1, 10), F(1), F(14), F(231))):
        m, M = F(1, d), min(F(d), 1/r)
        parent = accept = yes = 0
        X = Y = 0
        for x, z in product((1, 2, d), repeat=2):
            y = r*x+(1-r)*z
            J = (x/y-m)/(M-m)
            assert 0 <= J <= 1
            parent += y
            yes += y*J
            accept += y*(J+(1-J)*(m+t)/(M+t))
            X += x
            Y += y
        f = F(X, 1)/Y
        assert accept/parent == (f+t)/(M+t)
        assert yes/accept == (f/(f+t)-m/(m+t))/(M/(M+t)-m/(m+t))
        n += 1
    return n


def D(x, y):
    return x*np.log(x/y)-x+y


def node(p, k, haar, parent, child, t, dt):
    # p[X,Q], k[Q,y] a density wrt discrete Haar.
    sp = haar[parent].sum()
    sc = haar[child].sum()
    alt = np.setdiff1d(parent, child)
    r = sc/sp
    mass = k[:, parent] @ haar[parent]
    f = (k[:, child] @ haar[child])/mass/r
    bound = np.max(k[:, parent].max(axis=1)/k[:, parent].min(axis=1))*1.01
    m, M = 1/bound, min(bound, 1/r)
    assert np.all((m <= f) & (f <= M))
    joint = p*mass[None, :]
    # Simulate exactly the hidden mark from two independent conditional points
    # and integrate that mark against all X values before conditioning.
    x = k[:, child, None]
    z = k[:, None, alt]
    y = r*x+(1-r)*z
    tilted = y*(haar[child, None]*haar[None, alt])
    tilted /= tilted.sum(axis=(1, 2), keepdims=True)
    coin = np.sum(tilted*((x/y-m)/(M-m)), axis=(1, 2))[:, None]
    yes = joint @ coin
    prob = joint @ (coin+(1-coin)*(m+t)/(M+t))
    pred_x = yes/prob
    pred = yes.sum()/prob.sum(axis=0)
    gap = (M-m)*t/((M+t)*(m+t))
    # dt is the integration weight in log(t). This is proposal times 4*delta.
    prop = r*(M+t)*gap**2
    re = dt @ (prop*np.sum(prob*(pred_x-pred)**2, axis=0))
    pm = joint.sum(axis=1)
    fx = (joint @ f)/pm
    fy = (pm @ fx)/pm.sum()
    target = r*pm@D(fx, fy)
    assert abs(re-target) < 2e-11
    assert abs(dt@prop-r*D(M, m)) < 5e-10
    assert dt@prop <= 2*np.log(bound)+1e-10
    return re


def KL(joint):
    ind = np.outer(joint.sum(axis=1), joint.sum(axis=0))/joint.sum()
    return xlogy(joint, joint/ind).sum()


def experiment(rng, dim, beta, t, dt):
    n = 2**dim
    p = rng.uniform(.02, 1., (3, 7))
    p /= p.sum()
    haar = rng.dirichlet(np.full(n, .8))
    k = np.exp(beta*rng.uniform(-1, 1, (7, n)))
    k /= (k @ haar)[:, None]
    expected = KL((p @ k)*haar)
    total = 0.
    for h in range(dim):
        for a in np.array_split(np.arange(n), 2**h):
            for b in np.array_split(a, 2):
                total += node(p, k, haar, a, b, t, dt)
    assert abs(total-expected) < 5e-10
    # Full output version of (119), including the alternative normalization.
    m, M = k.min(), k.max()
    gap = (M-m)*t/((M+t)*(m+t))
    W = dt@((1+t)*gap**2)
    assert abs(W-((1-m)*D(M, m)+(M-1)*D(m, M))/(M-m)) < 2e-9
    return abs(total-expected)


def test():
    rng = np.random.default_rng(23862320)
    x, w = roots_legendre(36)
    chunks = np.arange(-56, 56, 4)
    t = np.exp((chunks[:, None]+2*(1+x)).ravel())
    dt = np.tile(2*w, len(chunks))
    result = [experiment(rng, d, beta, t, dt)
              for d in (1, 2, 3, 4) for beta in (.1, .7, 1.7, 3.)]
    print("Bit", two_child(), "rational samplers,", len(result),
          "KL trees, max discrepancy", max(result))


if __name__ == "__main__":
    test()

