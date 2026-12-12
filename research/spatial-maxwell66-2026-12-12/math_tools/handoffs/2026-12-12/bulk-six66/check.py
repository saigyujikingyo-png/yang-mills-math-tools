"""Offline finite checks for the bulk-six66 proofs. No external data or writes."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, cosh, exp, factorial, log, pi, sinh, sqrt
from pathlib import Path
import re

import numpy as np

import kinetic_check

RNG = np.random.default_rng(660605)
HERE = Path(__file__).resolve().parent


def close(a, b, tol=2e-11):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)


def documents():
    tags = Counter()
    local = 0
    for path in HERE.glob("*.md"):
        data = path.read_text(encoding="utf8")
        for a, b in ((r"\[", r"\]"), (r"\(", r"\)")):
            assert data.count(a) == data.count(b), (path, a)
        tags.update(map(int, re.findall(r"\\tag\{(\d+)\}", data)))
        for link in re.findall(r"\]\(([^)\s]+)\)", data):
            if "://" not in link:
                assert (HERE / link.split("#")[0]).is_file(), (path, link)
                local += 1
    assert tags == Counter(range(605, 685)), tags
    print("Displayed equation numbers, local references", len(tags), local)


def bessel_bracket(n, x):
    total = a = (x / 2) ** n / factorial(n)
    for k in range(1, 55):
        a *= x * x / (4 * k * (k + n))
        total += a
    r = x * x / (4 * 55 * (55 + n))
    assert r < 1
    return total, total + a * r / (1 - r)


def r_bracket(x):
    p, q = bessel_bracket(2, x), bessel_bracket(1, x)
    return p[0] / q[1], p[1] / q[0]


def audit():
    frozen = []
    for beta, a in ((Q("2.299188"), Q(16)), (Q("2.510363"), Q(86, 5))):
        assert (a - 2) ** 2 >= 4 + 36 * beta**2
        t = beta**2 / (2 * (a + beta**2))
        lower = (t - t**2 / 2) / a
        assert lower > Q("0.00727") and 2161 * lower > Q("15.71")
        frozen.append(float(lower))
    z = Q("2.299188")
    lo = 3 * r_bracket(z)[0] / 2 + r_bracket(6 * z)[0] / 6
    s1, s2 = Q("1.632993162"), Q("1.732050808")
    assert s1 * s1 > Q(8, 3) and s2 * s2 > 3
    ward = (lo / (24 * s1 + 6 * s2)) ** 2
    assert ward > Q("0.00030619") and 865 * ward > Q("0.2595")
    for b, x in product(range(-3, 4), repeat=2):
        majorant = Q(4 * b**2, 15) - Q(4 * b * x, 3) + Q(8 * x**2, 3)
        assert majorant - (Q(b, 4) - Q(3 * x, 2))**2 == Q((7*b-10*x)**2, 240)
        assert majorant - (Q(b, 2) - Q(3 * x, 2))**2 == Q((b+5*x)**2, 60)
    print("Frozen and Ward rational lower bounds", *frozen, float(ward))


def exp_upper_bound(x):
    # Geometric upper bound after the hundredth power.
    x = Q(x)
    r = x / 101
    assert r < 1
    return sum(x**j / factorial(j) for j in range(100)) + x**100 / (
        factorial(100) * (1 - r)
    )


def explicit():
    assert Q(3, 32) + Q(9, 8 * 3) < Q(1, 2)
    assert Q(1, 48) - Q(1, 6 * 48**3) > Q(1, 49)
    assert 4 * 4 * 8 * 37 * 784**2 < 3 * 10**9
    assert sum(Q(26, 3)**j / factorial(j) for j in range(40)) > 6 * 784
    assert Q(1, 3) + 4 * Q(26, 3) == 35
    assert Q(7, 16) - Q(1, 14) > Q(1, 4)
    assert 1 - Q(49, 68) > Q(1, 4)
    assert 1 - (1 + Q(99, 70)) ** 2 / (Q(49, 4) - 4) > Q(1, 4)
    assert Q(99, 70)**2 > 2 and 1 - Q(49, 68) > Q(1, 4)
    assert 40 * exp_upper_bound(34) < 10**17
    assert 8 * (12 * 3 * 10**9 * 8 * exp_upper_bound(9) + 32) < 10**17
    print("Explicit tilted sphere coefficient <= 1e17")


def unit(n=4):
    z = RNG.normal(size=n)
    return z / np.linalg.norm(z)


def sphere():
    # Extrinsic differential along a tangent orthonormal basis, via complex step.
    error = 0.
    for _ in range(500):
        x, m, n = unit(), unit(), unit()
        p = np.eye(4) - np.outer(n, n)
        c = p @ RNG.normal(size=4)
        t = RNG.uniform(0, 100)

        def field(x):
            z = m @ x
            grad = m - z * x
            r2 = 1 - z * z
            mat = np.eye(4) - np.outer(x, x) - np.outer(grad, grad) / r2
            v = p @ x - c
            w = v @ v
            g = r2 / (w + r2)
            h = 1 - g
            mv = mat @ v
            vec = g * mv + h * grad
            div = (g * (np.trace(mat @ p) - 2 * v @ x)
                   - 2*g*(mv @ mv)/(w+r2)
                   + 2*g*(z+g)*(v @ grad)/r2
                   - (3-2*g)*z*h + t*h*r2)
            return vec, div, w

        vec, div, w = field(x)
        basis = np.linalg.qr(np.column_stack((x, np.eye(4))))[0][:, 1:].T
        independent = t * (vec @ m)
        for d in basis:
            independent += d @ field(x + 1e-22j * d)[0].imag / 1e-22
        error = max(error, abs(div - independent))
        assert np.linalg.norm(vec) <= 2 * sqrt(w) and div > -11
        if t >= 17 and not (m@x > 0 and t * (1 - (m@x)**2) < 12.25):
            assert div >= .25
    assert error < 1e-10
    print("500 random sphere divergence identities, worst error", error)


def quat(a, b):
    return np.r_[a[0]*b[0] - a[1:] @ b[1:],
                 a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]


def plaquette():
    # Raw left force at a link sharing one face, varying a second link.
    for _ in range(75):
        y, u, v, c = (unit() for _ in range(4))
        axes = np.eye(4)[1:]
        mat = np.array([[-quat(quat(quat(quat(axis, y), u), x), v)[0]
                         for x in np.eye(4)] for axis in axes])
        close(mat @ mat.T, np.eye(3))
        x = unit()
        g = mat @ (x - c)
        p = mat.T @ mat
        close(g @ g, np.linalg.norm(p @ (x - c))**2)
        b = quat(u, quat(x, v))
        h = pi / 4
        plus = np.array([quat(quat(np.r_[np.cos(h), np.sin(h)*a[1:]], y), b)[0]
                         for a in axes])
        minus = np.array([quat(quat(np.r_[np.cos(h), -np.sin(h)*a[1:]], y), b)[0]
                          for a in axes])
        close((minus-plus) / (2*np.sin(h)), mat @ x)
    print("75 noncommuting quaternion force projections")


def weighted_order():
    # Test (637) on genuinely noncommuting finite conditional projections.
    for _ in range(25):
        n = 9
        ident = np.eye(n)
        proj, parts = [], []
        for _ in range(4):
            u = np.linalg.qr(RNG.normal(size=(n, 4)))[0]
            proj.append(u @ u.T)
            parts.append((u * np.exp(RNG.uniform(-4, 4, size=4))) @ u.T)
        a = sum(parts)
        b = sum(proj)
        d = sum(op @ op for op in parts)
        cross = (a @ a - d)
        c = (max(0., -np.linalg.eigvalsh(cross).min()) /
             np.linalg.eigvalsh(a).min()) + 1.
        lo = np.linalg.solve(a + c * ident, a)
        assert np.linalg.eigvalsh(b - lo).min() > -1e-10
        inv_d = a @ np.linalg.solve(d, a)
        assert np.linalg.eigvalsh(b - inv_d).min() > -1e-9
    for k in np.geomspace(.01, 1e8, 55):
        # The inequality for the kernel follows pointwise on each half.
        assert 4*np.arctan(k / 4) <= 2*pi
    print("Positive operator duality, noncommuting projections and spectral endpoint bound")


def word_graph():
    # Four binary spins in a nonproduct nearest-neighbour equilibrium.
    states = np.array(list(product((-1, 1), repeat=4)))
    n = len(states)
    score = np.exp(.5 * (states[:, :-1]*states[:, 1:]).sum(axis=1)
                   + .22 * states[:, -1])
    prob = score / score.sum()
    D = []
    for i in range(4):
        same = np.all(np.delete(states, i, axis=1)[:,None,:]
                      == np.delete(states, i, axis=1)[None,:,:], axis=2)
        joint = same * prob[None, :]
        r = joint / joint.sum(axis=1, keepdims=True)
        r = np.sqrt(prob[:,None] / prob[None,:]) * r
        close(r, r.T)
        close(r @ r, r)
        D.append(np.eye(n) - r)
    assert np.linalg.norm(D[0]@D[1] - D[1]@D[0]) > .02
    close(D[0]@D[2], D[2]@D[0])
    v = RNG.normal(size=n)
    words = 0
    for k in range(1, 7):
        counts = Counter()
        moment = 0.
        for word in product(range(4), repeat=k):
            letters = sorted(set(word))
            labels = {letters[0]: 0}
            for i, j in zip(letters, letters[1:]):
                labels[j] = labels[i] + (j - i > 1)
            blocks = [[e for e in word if labels[e] == b]
                      for b in sorted(set(labels.values()))]
            first = tuple(path[0] for path in blocks)
            last = tuple(path[-1] for path in blocks)
            counts[first] += 1

            def apply(word):
                out = v
                for e in word[::-1]:
                    out = D[e] @ out
                return out

            term = v @ apply(word)
            moment += term
            bound = (np.linalg.norm(apply(first))**2
                     +np.linalg.norm(apply(last))**2)/2
            assert abs(term) <= bound + 1e-10
            words += 1
        close(moment, v @ np.linalg.matrix_power(sum(D), k) @ v)
        assert max(counts.values()) <= factorial(k) * (6*exp(1))**k

    for m in range(1, 10):
        for r in range(m, 25):
            close(sum(comb(r, j)*.2**j for j in range(r+1)), 1.2**r)
    print("Heat-bath ordered word endpoint bounds", words)


def mirror():
    # A real symmetric positive transfer with both parities of a bounded word.
    n, period, d, wall = 3, 30, 2, 8
    k = np.array([[1.7, .23, .05], [.23, 1.1, .18], [.05, .18, .8]])
    values, v = np.linalg.eigh(k)
    assert values.min() > 0
    k = k / values.max()
    energies = -np.log(values / values.max())
    powers = [np.linalg.matrix_power(k, ell) for ell in range(period+1)]
    z = powers[-1].trace()
    dp = 2*wall - 8 - d
    for parity in (-1, 1):
        raw = RNG.uniform(-1, 1, (n, n)) * powers[2]
        b = (raw + parity * raw.T)/2
        c = v.T @ b @ v
        f = (k @ b.T - b.T @ k) / 2
        # h = f*K^d takes the initial difference followed by a blank segment.
        def corr(d):
            return np.trace(f @ powers[d] @ b @ powers[period-5-d]) / z
        for gap in (d, dp):
            rhs = 0.
            for i, j in product(range(n), repeat=2):
                w = energies[j] - energies[i]
                if w > 1e-13:
                    coeff = exp(-(period-4)*energies[i])*c[j,i]**2/z
                    rhs += coeff*(1-exp(-w))*(exp(-gap*w)-exp(-(period-5-gap)*w))/2
            close(corr(gap), rhs)
        start = period//2 - wall
        assert wall >= d+5
        left = powers[start] @ f @ powers[wall-3]
        right = powers[start+3+d] @ b @ powers[wall-5-d]
        blocked = powers[period//2]
        conditional = sum((left*right).flat) / z
        close(conditional, parity*corr(dp))
        cross = corr(d)-conditional
        assert cross >= -1e-13
        close(np.sum(blocked**2), z)
    for t in (.01, .03, .24):
        vals = np.array([1-t, 1-t*.5, 1.0])
        x = 2*vals/(1-t)-1
        n = 6
        p = np.polynomial.chebyshev.chebval(x, [0]*n + [1])
        close(1/p[-1], 1/np.cosh(2*n*np.arctanh(np.sqrt(t))))
    print("Both reflected band parities, exact thermal traces and Chebyshev filter")


def free():
    a = .25
    for period, m in product((16, 32), (.15, .4)):
        steps = round(period/a)
        ell = 2*(cosh(a*m)-1)
        ident = np.eye(steps)
        q = (2+ell)*ident - np.roll(ident, 1, 0) - np.roll(ident, -1, 0)
        cov = np.linalg.inv(q)
        close(cov[0,0], (1+exp(-period*m))/(1-exp(-period*m))/(2*sinh(a*m)))
        cov /= cov[0,0]
        t = np.arange(steps)*a
        c = (np.exp(-m*t)+np.exp(-m*(period-t)))/(1+exp(-period*m))
        close(cov[0], c)
        f = np.array([.25,-.5,.25])
        source = np.array([-1,0,1]) * round(1/a)
        ratios = []
        for j in range(round((period/2-3)/a)+1):
            n = j + round(1.5/a)
            ends = [-n, n]
            r = cov[np.ix_(source, ends)]
            proj = r @ np.linalg.inv(cov[np.ix_(ends, ends)])
            time = source*a
            formula = np.column_stack([np.sinh(m*(n*a-time)), np.sinh(m*(n*a+time))])
            close(proj, formula/sinh(2*m*n*a))
            pred = proj @ r.T
            exact = exp(-1) * (f @ np.sinh(pred) @ f)
            first = exp(-1) * (f @ pred @ f)
            p = 2*exp(-1)*((cosh(m)-1)/2)**2*c[n]**2/(1+c[2*n])
            close(first, p)
            assert exact >= first-1e-13 and exact - first < 100*exp(-6*m*n*a)+1e-13
            ratios.append(exact)
        assert np.max(np.diff(ratios)) < 1e-12
    print("Free periodic precision matrix, posterior finite differences and all sine orders")


def main():
    documents()
    audit()
    explicit()
    sphere()
    plaquette()
    weighted_order()
    word_graph()
    mirror()
    free()
    kinetic_check.main()
    print("All checks passed")


if __name__ == "__main__":
    main()
