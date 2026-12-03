"""One active arm per circle. Exact checks, path enumerations, and 2D SU(2) quadrature.

Run with Python, NumPy and SciPy. No writes, no random initializations.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, log, prod
import numpy as np
from scipy.special import ive


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def path_weights(t, ends, length):
    rows = []
    for inside in product(range(2), repeat=length - 1):
        path = (ends[0],) + inside + (ends[1],)
        rows.append(prod(t[i][j] for i, j in zip(path, path[1:])))
    return rows


def lag_kernel(w, reversible, lag):
    """A systematic heat-bath sweep need not be reversible. Random scan is PSD."""
    n = len(w) // 2
    indices = np.arange(len(w))
    other = [indices ^ (1 << b) for b in range(len(w).bit_length() - 1)]
    def bit(f, flip):
        return (w * f + w[flip] * f[flip]) / (w + w[flip])
    v = (indices >= n).astype(float)
    answers = []
    for _ in range(lag):
        if reversible:
            u = sum(bit(v, flip) for flip in other) / len(other)
        else:
            u = v
            for flip in other:
                u = bit(u, flip)
        close(w @ u, w @ v)
        v = u
        a = w[:n] @ v[:n] / w[:n].sum()
        b = w[n:] @ (1 - v[n:]) / w[n:].sum()
        close(a * w[:n].sum() / w.sum(), b * w[n:].sum() / w.sum())
        answers.append((a, b))
    return np.array([(0., 0.), *answers]).T


def path_bridge(plus, minus, stages):
    """Enumerate all independently refreshed intermediate states in a log-linear path."""
    q = plus.sum() / (plus.sum() + minus.sum())
    f = plus / plus.sum()
    r = minus / minus.sum()
    jf = (f - r) @ np.log(f / r)
    forward = reverse = np.ones(1)
    for nu in range(stages + 1):
        h = f**(1 - nu / stages) * r**(nu / stages)
        h /= h.sum()
        if nu < stages:
            forward = np.kron(forward, h)
        if nu > 0:
            reverse = np.kron(reverse, h)
    ratio = np.log((1 - q) * reverse / (q * forward))
    j = (reverse - forward) @ ratio
    close(j, jf / stages)
    mix = q * forward + (1 - q) * reverse
    overlap = np.sum(forward * reverse / mix)
    close(1 - overlap, q * (1 - q) * np.sum((forward - reverse)**2 / mix))
    affinity = np.sqrt(forward * reverse).sum()
    assert np.exp(-j / 2) - 1e-11 <= affinity**2 <= overlap + 1e-11 <= 1 + 2e-11
    return np.array([overlap, j / 2])


def marginalization(plus, minus):
    """Integrate one common coordinate and check the exact posterior variance gain."""
    q = plus.sum() / (plus.sum() + minus.sum())
    f, r = [w.reshape(-1, 2) / w.sum() for w in (plus, minus)]
    mix = q*f + (1-q)*r
    post = q*f / mix
    small = [w.sum(axis=1) for w in (f, r, mix)]
    sf, sr, sm = small
    fine = (f*r/mix).sum()
    coarse = (sf*sr/sm).sum()
    gain = (mix*(post-(q*sf/sm)[:, None])**2).sum() / (q*(1-q))
    close(coarse - fine, gain)
    return coarse


def finite(t, k=2, h=6, lag=16):
    states = list(product(range(2), repeat=2))
    short = {x: path_weights(t, x, k) for x in states}
    long = {x: path_weights(t, x, h) for x in states}
    a = {x: sum(short[x]) for x in states}
    b = {x: sum(long[x]) for x in states}
    den = sum(x*x for x in a.values()) * sum(x*x for x in b.values())
    mid = sum(a[x] * b[x] for x in states)
    exact = Q(mid**2, den)
    traces = [int(np.trace(np.linalg.matrix_power(np.array(t, dtype=object), j)))
              for j in (2 * k, k + h, 2 * h)]
    assert Q(traces[1]**2, traces[0] * traces[2]) == exact
    p = float(exact)
    jscore = dscore = flux = transfer = Q(0)
    lagd = np.zeros((2, lag + 1))
    corr = lagd.copy()
    work = np.zeros((2, 2))
    collapsed = 0.
    plus_only = tilted = mass = sym = Q(0)
    for x, y in product(states, repeat=2):
        wa = [u*v for u in short[x] for v in long[y]]
        wb = [u*v for u in short[y] for v in long[x]]
        A, B = sum(wa), sum(wb)
        assert (A, B) == (a[x] * b[y], b[x] * a[y])
        # Deliberately break covariance. Refresh the label only for A > B.
        q, mz = Q(A, A+B), Q(A*B, mid**2)
        mass += 2*q*mz
        plus_only += Q(2*A*A, den) * (1-q) * (A > B)
        tilted += 2*q*mz * (A > B)
        sym += mz * (A > B)
        jscore += Q(A**2, den) * Q(4*A*B, (A+B)**2)
        dscore += Q(A*B, mid**2) * Q((A-B)**2, (A+B)**2)
        joint = sum(Q(u*v, u+v) for u, v in zip(wa, wb))
        flux += Q(A+B, den) * joint
        transfer += Q(A*B, mid**2) * joint * (Q(1, A) + Q(1, B))
        collapsed += A*B / mid**2 * marginalization(np.array(wa), np.array(wb))
        for z, rev in enumerate((False, True)):
            aj, bj = lag_kernel(np.array(wa + wb, dtype=float), rev, lag)
            lagd[z] += (A*A*aj + B*B*bj) / (2 * den)
            corr[z] += A*B / mid**2 * (1 - aj - bj)
        for nu in (1, 2):
            work[nu-1] += A*B / mid**2 * path_bridge(
                np.array(wa, dtype=float), np.array(wb, dtype=float), nu)
    assert jscore == exact * (1 + dscore)
    assert mass == 1 and plus_only == exact * tilted and tilted > sym
    assert flux == exact * transfer and 0 < flux <= exact
    close(p * work[0, 0], float(flux))
    close(work[0, 1], 2 * work[1, 1])
    close(p - 2 * lagd, p * corr)
    grid = np.arange(lag + 1)
    fejer = []
    for i, d in enumerate(lagd):
        mat = p - 2 * d[np.abs(grid[:, None] - grid)]
        assert np.linalg.eigvalsh(mat).min() > -1e-10
        row = []
        for length in (2, 4, 8, 16):
            low = 4 * np.arange(length, 0, -1) @ d[:length] / length**2
            close(p - low, mat[:length, :length].mean())
            assert low <= p + 1e-11
            row.append(low)
        assert min(np.diff(row)) > -1e-12
        fejer.append(row)
    d = lagd[1]
    two_step = 2 * d[1]**2 / (2 * d[1] - d[2])
    assert 2 * d[1] <= two_step + 1e-10 <= p + 2e-10
    close(two_step, float(flux))
    assert float(flux) < p * collapsed <= p + 1e-10
    hankel = p - 2 * d[np.add.outer(np.arange(8), np.arange(8))]
    assert np.linalg.eigvalsh(hankel).min() >= -2e-10
    for j in range(1, 9):
        assert sum((-1)**i * comb(j, i) * (p-2*d[i]) for i in range(j+1)) >= -1e-10
    return p, float(jscore), float(flux), p * collapsed, p * work[1, 0], 2*d[1], two_step, fejer[0]


def obstructions():
    # A stationary deterministic directed cycle. Count conditional sign switches exactly.
    x = [1, 1, 1, -1, -1, -1]
    d = [Q(sum(x[i] != x[(i+j) % 6] for i in range(6)), 6) for j in range(6)]
    cesaro = 2 * sum(d[:5]) / 5
    fejer = 4 * sum((5-j)*d[j] for j in range(5)) / 25
    assert cesaro == Q(16,15) and fejer == Q(24,25)
    assert 2*d[1] - d[2] == 0
    # Reversible slow reset with conditional label eigenvalue 1-rate.
    p, rate = Q(71, 100), Q(1, 10000)
    first, second = [p * (1 - (1-rate)**j) / 2 for j in (1, 2)]
    assert 2 * first**2 / (2*first - second) == p
    # A path can carry exponentially precise nuisance information although p=1.
    n = 24
    affinity = Q(3,5)**n
    accepted = sum(comb(n,j) * Q(2 * 9**n, (9**j + 9**(n-j)) * 10**n)
                   for j in range(n+1))
    assert 0 < accepted < affinity
    # Two positive directions in an impossible lag table survive any rank-one error.
    lag = np.array([0., .1, .1, .9, .1, .1])
    dmat = lag[np.abs(np.subtract.outer(np.arange(6), np.arange(6)))]
    q = np.array([[1, -1, 0, 1, -1, 0], [1, 1, -2, 1, 1, -2]], float)
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    comp = q @ dmat @ q.T
    close(comp, .7 * np.eye(2))
    assert np.trace(comp)**2 > np.trace(comp @ comp)
    print("6-cycle: plain, Fejer", cesaro, fejer,
          "  slow reset: one step, two-lag certificate", 2*first, p)
    print(f"24 ancillary bits: direct flux={float(accepted):.10g}, "
          f"affinity={float(affinity):.10g}, true p=1")


def su2(nodes, cutoff, length=8, beta=23., k=4, h=12):
    """2D Wilson. Integrate all path variables except the two arm midpoints."""
    theta = np.arange(1, nodes+1) * np.pi / (nodes+1)
    weights = 2 * np.sin(theta)**2 / (nodes+1)
    d = np.arange(1, cutoff+1)
    chi = np.sin(theta[:, None] * d) / np.sin(theta[:, None])
    ev = (ive(d, beta) / ive(1, beta))**length
    def paths(r):
        w = (chi * ev**(r//2)) @ chi.T
        assert w.min() > 0
        return (w[:, None, :] * w[None, :, :] * weights).reshape(nodes**2, nodes)
    s, l = paths(k), paths(h)
    e, f = s.sum(axis=1), l.sum(axis=1)
    z = np.outer(weights, weights).ravel()
    den = (z @ (e**2)) * (z @ (f**2))
    zm = z @ (e * f)
    p = zm**2 / den
    close(p, (ev**(k+h)).sum()**2 / ((ev**(2*k)).sum()*(ev**(2*h)).sum()))
    outputs = np.zeros(2)
    work = np.zeros(2)
    for i in range(len(z)):
        plus = s[i, None, :, None] * l[:, None, :]
        paired = s[:, :, None] * l[i, None, None, :]
        A = e[i] * f
        B = e * f[i]
        for index, minus in enumerate((paired, paired.swapaxes(1, 2))):
            v = (plus * minus / (plus + minus)).sum(axis=(1,2))
            outputs[index] += z[i] * (z @ ((A+B) * v)) / den
            pp = plus / A[:, None, None]
            qq = minus / B[:, None, None]
            j = ((pp-qq) * np.log(pp / qq)).sum(axis=(1,2))
            work[index] += z[i] * (z @ (A * B * j)) / (2 * zm**2)
    assert (outputs <= p + 1e-11).all()
    assert (-np.log(outputs / p) <= work + 1e-11).all()
    return np.r_[p, outputs, -np.log(outputs/p), work]


def one_link():
    theta = np.arange(1, 97) * np.pi / 97
    weights = 2 * np.sin(theta)**2 / 97
    for h in (0., .1, 3., 12., 40.):
        radial = weights @ np.exp(h * (np.cos(theta) - 1))
        close(radial, 2 * ive(1, h) / h if h else 1.)


if __name__ == "__main__":
    np.set_printoptions(precision=9)
    for t in ([[3, 1], [1, 2]], [[8, 1], [1, 7]], [[5, 2], [2, 5]]):
        *row, fejer = finite(t)
        print("p, J, direct, collapsed, two-stage, reversible one-/two-lag", np.array(row))
        print("nonreversible Fejer L=2,4,8,16", np.array(fejer))
    obstructions()
    one_link()
    a, b = su2(12, 12), su2(18, 18)
    print("2D SU(2): true, direct, transported, two costs, two KL bounds", b)
    print("2D grid change", max(abs(a-b)))
    close(a, b, 3e-7)
