"""Fixed-sector phase signs and two conditional Wilson tests.

The arithmetic for the 64 twist assignments is exact. The finite model is an
ordinary positive transfer example, not a realization of four-dimensional SU(2).
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import log
import numpy as np


AXES = range(4)
EDGES = tuple(combinations(AXES, 2))
G = tuple(product(range(2), repeat=3))
ODD = tuple(b for b in G if sum(b) % 2)


def char(a, b):
    return (-1)**sum(x*y for x, y in zip(a, b))


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=5e-11, atol=5e-11)


def phase_a(graph):
    if not graph:
        return Q(1)
    degrees = sorted(sum(x in e for e in graph) for x in AXES)
    if max(degrees) == 3 and len(graph) in (3, 6):
        return Q(-1, 3)
    if min(degrees) == 0:
        return Q(1, 3)
    return Q(0)


def phase_b(graph):
    return Q(3, 11) if graph else Q(1)


def total(graph):
    return Q(6, 17)*phase_a(graph) + Q(11, 17)*phase_b(graph)


def flux_checks():
    graphs = [frozenset(e for e, v in zip(EDGES, bits) if v)
              for bits in product(range(2), repeat=6)]
    assert all(total(g) > 0 for g in graphs)
    count = 0
    for axis in AXES:
        star = [e for e in EDGES if axis in e]
        faces = [e for e in EDGES if axis not in e]
        for u in G:
            tangent = frozenset(e for e, x in zip(faces, u) if x)
            for f in (phase_a, phase_b):
                vals = {v: f(tangent | {e for e, x in zip(star, v) if x}) for v in G}
                flux = {b: sum(char(v, b)*vals[v] for v in G)/8 for b in G}
                assert min(flux.values()) >= 0
                assert sum(flux.values()) == f(tangent)
                assert max(map(abs, vals.values())) == f(tangent)
                if not tangent:
                    assert min(vals[v] for v in G if sum(v) < 3) >= abs(vals[1, 1, 1])
                    assert flux[0, 0, 0] == max(flux.values())
                    assert vals[1, 1, 1] >= Q(-1, 3)
                count += len(flux)
    print("64 positive total twists. Exact phase Fourier inequalities:", count)


def model():
    # The action on eight points is regular. Each remaining two-point orbit
    # is flipped by one odd character.
    n = 16
    def perm(w):
        perm0 = [G.index(tuple(x ^ y for x, y in zip(v, w))) for v in G]
        perm1 = [8+2*i+(bit ^ int(char(b, w) < 0))
                 for i, b in enumerate(ODD) for bit in (0, 1)]
        return perm0+perm1

    identity = np.eye(n)
    j0 = np.full((n, n), 1/n)
    odd = np.array([[char(b, v) for v in G] + [0]*8 for b in ODD])
    q = j0 + odd.T @ odd / 8
    check(q @ q, q)
    def t(r):
        return j0 + 2**(-r)*(identity-j0)
    z = np.trace(t(1))
    check(z, 8.5)
    for k in (8, 32, 128):
        transfer = t(1/k)
        c = (transfer @ q)/transfer
        assert transfer.min() > 0 and np.linalg.eigvalsh(transfer).min() > 0
        check(c[0, 8], 1/(1-2**(-1/k)))
        for w in G:
            p = perm(w)
            check(c[np.ix_(p, p)], c)
            for r in (1, 2, 4):
                inserted = np.linalg.matrix_power(transfer * c, r) @ t(1-r/k)
                check(inserted, t(1) @ q)
                graph = frozenset((0, j+1) for j, x in enumerate(w) if x)
                check(np.trace(inserted[:, p])/z, float(Q(6, 17)*phase_a(graph)))
                check(np.trace((t(1)-inserted)[:, p])/z, float(Q(11, 17)*phase_b(graph)))
        print(f"N={k:3d}, C(0,8)={c[0,8]:.7f}, C(0,8)/N={c[0,8]/k:.7f}")
    assert abs(c[0, 8]/k - 1/log(2)) < .01
    # Half-circle nonnegative predictor. All endpoint weights are unnormalized
    # by the twisted partition functions, with common denominator Z.
    l, half = t(.25), t(.5)
    rho = half**2/z
    indicator = (half @ q)/half
    defect = np.sum(rho*np.minimum(indicator, 0)**2)
    check(np.sum(rho*indicator), 6/17)
    check(np.sum(rho*indicator**2), 6/17)
    check(np.sum(rho), 1)
    ratios = {}
    for w in G:
        r = half[:, perm(w)]/half
        ratios[w] = r
        check(np.sum(rho*r*r), 1)
        assert np.sum(rho*indicator*r) >= -np.sqrt(defect)-1e-12
    for x, y in product(G, repeat=2):
        w = tuple(i ^ j for i, j in zip(x, y))
        check(np.sum(rho*ratios[x]*ratios[y]), np.sum(rho*ratios[w]))
    bad = np.sum(rho*indicator*ratios[1, 1, 1])
    check(bad, -2/17)
    # The raw quarter words are represented by q or the phase sign 2q-I.
    # At fixed endpoints they have the exact means (L @ marker)/L.
    for marker in (q, 2*q-identity):
        pred = (l @ marker)/l
        costs = []
        signals = []
        for w in G:
            weights = l[:, :, None]*l[None, :, :]*half[:, perm(w)][:, None, :]/z
            u, v = pred[:, :, None], pred[None, :, :]
            cross = np.sum(weights*u*v)
            cost = np.sum(weights*(u-v)**2)
            check(cost, 2*(np.sum(weights*u*u)-cross))
            check(cross, np.trace((t(1) @ marker @ marker)[:, perm(w)])/z)
            assert 4*max(-cross, 0) <= cost+1e-11
            costs.append(cost)
            signals.append(cross)
        assert 4*sum(max(-s, 0) for s in signals) <= sum(costs)+1e-11
        if marker is q:
            # The two phase indicators have opposite prediction differences.
            defect_gram = sum(costs)/8*np.array([[1., -1.], [-1., 1.]])
            full_gram = np.diag([-2/17, 3/17])
            assert np.linalg.matrix_rank(defect_gram) == 1
            assert sum(np.linalg.eigvalsh(full_gram) < 0) == 1
            assert np.linalg.eigvalsh(full_gram+2*defect_gram).min() >= -1e-11
            print(f"phase A full twist={bad:.9f}, best nonnegative RMS={np.sqrt(defect):.9f}, "
                  f"neutral quarter excess={sum(costs)/16:.9f}")
        else:
            m = (half @ marker)/half
            check(m, 2*indicator-1)
            check((half @ marker @ marker)/half, np.ones_like(m))
            check((l @ marker @ l)/half, m)
            excess = costs[0]/2
            upper = np.sum(rho*np.maximum(m*m-1, 0.))
            assert upper <= excess/2+1e-10 and bad >= -np.sqrt(excess/8)-1e-10
            print(f"ordinary sign excess={excess:.9f}, derived negative bound={-np.sqrt(excess/8):.9f}")


if __name__ == "__main__":
    flux_checks()
    model()
