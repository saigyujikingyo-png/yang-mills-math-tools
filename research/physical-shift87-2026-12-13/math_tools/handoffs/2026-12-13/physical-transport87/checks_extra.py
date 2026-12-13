"""Further finite checks. These cases do not measure a continuum gap."""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, log
import numpy as np


def group_tables(n, alternating=False):
    def odd(g):
        return sum(g[i] > g[j] for i, j in combinations(range(n), 2)) % 2
    group = [g for g in permutations(range(n)) if not alternating or not odd(g)]
    size = len(group)
    labels = {g: i for i, g in enumerate(group)}
    mul = np.array([[labels[tuple(g[j] for j in h)] for h in group] for g in group])
    inv = np.argmin(mul, axis=1)
    conj = mul[mul, inv[:, None]]
    assert (mul[np.arange(size), inv] == 0).all()
    assert (conj[:, 0] == 0).all()
    return group, mul, inv, conj


def flat_count():
    for n, alternating in [(3, False), (4, True), (4, False)]:
        group, mul, inv, conj = group_tables(n, alternating)
        size = len(group)
        counts = Counter()
        commuting = mul == mul.T
        for a, b, c in product(range(size), repeat=3):
            if not (commuting[a, b] and commuting[b, c] and commuting[c, a]):
                continue
            key = min(map(tuple, conj[:, [a, b, c]]))
            counts[key] += int((commuting[a] & commuting[b] & commuting[c]).sum())
        assert set(counts.values()) == {size}
        if n == 3:
            assert len(counts) == 21
        name = ("A" if alternating else "S") + str(n)
        print(f"{name} on four-torus: {len(counts)} classes of triples, "
              f"{sum(counts.values())} quadruples, {size} per class")


def heat_pair(T, half_period):
    A = np.linalg.matrix_power(T, half_period)
    P = A*A
    P /= P.sum()
    marginal = P.sum(axis=1)
    assert np.max(np.abs(P-P.T)) < 4e-12
    prod = np.outer(marginal, marginal)
    keep = (P > 0) & (prod > 0)
    mutual = float(np.sum(P[keep] * np.log(P[keep]/prod[keep])))
    assert np.max(np.abs(np.linalg.svd(np.sqrt(P), compute_uv=False) -
                         np.linalg.svd(A, compute_uv=False)/np.linalg.norm(A))) < 2e-12
    return mutual


def z2_tube():
    # Exact spatial space of Z2 Wilson on 2 x 1 x 1 x n, including Gauss.
    x = np.array(list(product((-1, 1), repeat=6)))
    # x0,x1 wind around the long direction. The y and z links are loops.
    bad_b = 2*((x[:, 2] != x[:, 3]).astype(int) + (x[:, 4] != x[:, 5]))
    last = -1.
    for beta in (1.25, 2.5, 5., 8.):
        q = np.exp(-2*beta)
        half = q**(bad_b/2.)
        T = np.zeros((64, 64))
        for left, right in product((-1, 1), repeat=2):
            moved = x.copy()
            moved[:, :2] *= left*right
            bad_e = (moved[:, None, :] != x[None, :, :]).sum(axis=2)
            T += q**bad_e/4
        T *= np.outer(half, half)
        vals = np.linalg.eigvalsh(T)[::-1]
        assert vals[-1] > -1e-11
        T /= vals[0]
        vals /= vals[0]
        mutual = heat_pair(T, 6)
        assert mutual > last
        last = mutual
        print(f"Z2 Wilson 2x1x1x12 beta={beta:g}: "
              f"1-lambda8={1-vals[7]:.6g}  lambda9={max(0., vals[8]):.6g}  "
              f"I={mutual:.10f}")
    assert abs(last-3*log(2)) < 9e-5
    assert vals[7] > 0.99999 and vals[8] < 1e-10


def coupled_s3():
    # The actual conditional finite part of SU(2) x S3 Wilson in 2 tensor 3.
    # Fix all SU(2) links to the same quaternion in each direction, so
    # each commutator contributes one scalar t to the S3 plaquette weight.
    group, mul, inv, conj = group_tables(3)
    axes = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., 1., 1.]])
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    axes *= np.sin([.51, .42, .57, .61])[:, None]
    t = 1-2*np.sum(np.cross(axes[:, None], axes[None, :])**2, axis=-1)
    assert .73 < t.min() < .95
    s = np.array([sum(i != j for i, j in enumerate(g))/3 for g in group])
    fields = np.array(list(product(range(6), repeat=3)))
    magnetic = np.zeros(len(fields))
    for i, j in combinations(range(3), 2):
        a, b = fields[:, i], fields[:, j]
        comm = mul[mul[mul[a, b], inv[a]], inv[b]]
        magnetic += t[i, j]*s[comm]
    # Temporal edge at the one spatial site acts by simultaneous conjugation.
    electric = []
    for g in range(6):
        right = conj[g, fields]
        electric.append(sum(t[i, 3]*s[mul[fields[:, None, i], inv[right[None, :, i]]]]
                            for i in range(3)))
    last = -1.
    for beta in (5., 11., 20., 36.):
        half = np.exp(-beta*magnetic/2)
        T = np.outer(half, half)*sum(np.exp(-beta*e) for e in electric)/6
        assert np.max(np.abs(T-T.T)) < 5e-13
        vals = np.linalg.eigvalsh(T)[::-1]
        assert vals[-1] > -1e-11
        T /= vals[0]
        vals /= vals[0]
        mutual = heat_pair(T, 4)
        assert mutual > last
        last = mutual
        print(f"Conditional F part, SU(2) x S3 Wilson 1x1x1x8 beta={beta:g}: "
              f"1-lambda21={1-vals[20]:.6g}  lambda22={max(0., vals[21]):.6g}  "
              f"I={mutual:.10f}")
    assert abs(last-log(21)) < 5e-5
    assert vals[20] > 0.99999 and vals[21] < 1e-7


def histogram():
    # Short complete bands l=1, a positive transfer with a fixed physical rate.
    states = np.array(list(product(range(2), repeat=3)))
    left, center, right = states.T
    old = 1.
    for n in [32, 128, 512, 2048]:
        T = np.array([[1., 1/n], [1/n, 1.]])/(1+1/n)
        power = lambda j: np.linalg.matrix_power(T, j)
        Z = np.trace(power(n))
        a = n//2
        density = power(a-2)[right[:, None], left[None, :]]
        inside = T[left, center]*T[center, right]
        p = np.outer(inside, inside)*density*density.T/Z
        assert abs(p.sum()-1) < 1e-12
        p1 = np.sum(p, axis=1)
        pi = np.diag(power(n))/Z
        u = np.sqrt(pi)
        h = power(a)/(np.sqrt(Z)*np.outer(u, u))
        view = h[center[:, None], center[None, :]]*np.sqrt(np.outer(p1, p1))
        err = np.linalg.norm(np.sqrt(p)-view)
        target = np.pad(np.linalg.svd(power(a)/np.sqrt(Z), compute_uv=False), (0, 6))
        spectrum = np.linalg.svd(np.sqrt(p), compute_uv=False)
        measured = np.linalg.norm(spectrum-target)
        ceiling = np.sqrt(np.trace(power(n-4))/Z-1)
        assert measured <= err + 5e-13 and err < 6*ceiling
        assert measured < old
        old = measured
        print(f"Two-band histogram n={n}: kernel error={err:.6g}, "
              f"spectrum error={measured:.6g}, heat ratio root={ceiling:.6g}")


def minors(p, h):
    for first in combinations(range(p.shape[0]), h):
        for second in combinations(range(p.shape[1]), h):
            sub = p[np.ix_(first, second)]
            yield sub, abs(np.linalg.det(sub)), first, second


def delta(p, h):
    return factorial(h)**2 * sum(v for _, v, _, _ in minors(p, h))


def matching():
    B = np.array([[3, 4, 5], [4, 3, 12], [5, 5, 13]], dtype=float)
    assert abs(np.linalg.det(B*B)) < 1e-8 and abs(np.linalg.det(B)) > 1
    diagonal = np.eye(3)*32+1
    A = np.block([[diagonal, B], [B.T, diagonal]])
    A /= np.linalg.norm(A)
    vals, psi = np.linalg.eigh(A)
    vals = vals[::-1]
    psi = psi[:, ::-1]
    assert vals[-1] > 0
    p = A*A
    rng = np.random.default_rng(8771)
    C, D = [rng.random((6, 4)) for _ in range(2)]
    C /= C.sum(axis=1)[:, None]
    D /= D.sum(axis=1)[:, None]
    small = C.T @ p @ D
    for h in (2, 3, 4):
        assert 1e-6 < delta(p, h)/factorial(h) <= 1.0000001
        assert delta(small, h) <= delta(p, h) + 1e-11
        j = h-1
        weighted = 0.
        for pivot, weight, first, second in minors(p, j):
            if weight < 1e-13:
                continue
            approx = p[:, second] @ np.linalg.solve(pivot, p[first, :])
            weighted += weight*np.sum(np.abs(p-approx))
        assert weighted*factorial(j)**2 <= delta(p, h) + 1e-9
        v = psi[:, :h]*vals[:h]/np.sqrt(p.sum(axis=1))[:, None]
        w = np.einsum("ij,ik->ijk", v, v).reshape(6, h*h)
        M = (w.T*p.sum(axis=1)) @ w
        tested = w.T @ p @ w
        assert np.linalg.eigvalsh(tested - M @ M)[0] > -2e-12
        assert np.linalg.eigvalsh(M)[-h] > factorial(h)*vals[h-1]**(4*h)/comb(h*h, h)
        print(f"Parity h={h}: full TV={delta(p,h)/factorial(h):.8f}, "
              f"after channels={delta(small,h)/factorial(h):.8f}")
    print(f"Off-diagonal minors: det B={np.linalg.det(B):.0f}, det entrywise square=0")


def poly_mul(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            out[j+k] += x*y
    return out


def eval_poly(p, z):
    y = F(0)
    for a in reversed(p):
        y = y*z + a
    return y


def spectral_selector():
    # A finite test with four distinct spectral zeros, one reciprocal-energy
    # transition above 1 and a large vacuum atom. All comparisons are rational.
    roots = (F(11, 12), F(5, 7), F(3, 8), F(1, 5))
    bad_x = (F(1, 2), F(1, 3), F(3, 4), F(1, 4))
    count, width = 48, 256
    above = F(7, 5)
    grid = [F(j, count) for j in range(1, count+1)]
    weights = lambda x: [((x-y)*x/8)**2 for y in bad_x] + [F(1, 4), above**(-width)/32]
    zvals = list(roots) + [F(1), above]
    def moment(x, n):
        return sum(w*z**n for z, w in zip(zvals, weights(x)))
    kept = set(grid)
    filters = []
    for j, z in enumerate(roots):
        low, high = z-F(1, 25), z+F(1, 25)
        p = [F(1)]
        for r in zvals:
            if r != z:
                p = poly_mul(p, [-r, F(1)])
        # This polynomial is bounded by one in modulus on [0,1].
        part = poly_mul([-low, 1], [high, -1])
        filt = poly_mul(part, poly_mul(p, p))
        assert len(filt)-1 <= count
        scores = []
        for x in grid:
            via_moments = sum(c*moment(x, i) for i, c in enumerate(filt))
            direct = weights(x)[j]*eval_poly(filt, z)
            assert 0 <= via_moments == direct <= weights(x)[j]
            scores.append(direct)
        rank = count//(2**(j+3))
        cutoff = sorted(scores)[rank]
        kept &= {x for x, score in zip(grid, scores) if score >= cutoff}
        filters.append(filt)
    assert len(kept) >= 3*count//4
    x = min(kept)
    assert min(weights(x)[:-2]) > 0
    assert moment(x, width) < 1 and moment(x, 0) < 1
    for t in (1, 2, 3, 20, width//2, width-1):
        second = moment(x, t-1)-2*moment(x, t)+moment(x, t+1)
        direct = sum(w*z**(t-1)*(1-z)**2 for z, w in zip(zvals, weights(x)))
        assert 0 <= second == direct <= F(4, (t+1)**2)+F(4, (width-t+1)**2)
    cases = 0
    for q in (1, 2, 5):
        for s in (1, 2, 5, 10):
            assert 5*s*q <= width
            a = F(27, 4)**s*sum((-1)**j*comb(2*s, j)*moment(x, (s+j)*q)
                                    for j in range(2*s+1))
            direct = sum(w*(F(27, 4)*z**q*(1-z**q)**2)**s for z, w in zip(zvals, weights(x)))
            assert 0 <= a == direct <= 1 + F(27, 64)**s
            cases += 1
    print(f"Finite selector: retained {len(kept)}/{count}, x={x}, "
          f"{cases} rational energy filters including z>1")


def collision():
    # Reversible lazy walk, eigenvalues 1, 3/4, 3/4, 1/2.
    T = np.eye(4)*.75
    T += (np.roll(np.eye(4), 1, axis=1) + np.roll(np.eye(4), -1, axis=1))*.125
    for s in [2, 5, 10, 20, 32]:
        P = np.linalg.matrix_power(T, s)/4
        vals = np.linalg.eigvalsh(P*4)[::-1]
        target = (.75)**s
        assert abs(vals[2]-target) < 2e-14
        dif = np.trace(P-np.linalg.matrix_power(T, s+1)/4)
        assert abs(dif-(2*target*.25 + .5**(s+1))/4) < 2e-14
        h = 3
        best = 0.
        for row in product(range(h), repeat=4):
            M = np.eye(h)[list(row)]
            b = factorial(h)*np.linalg.det(M.T @ P @ M)
            best = max(best, b)
        whole = delta(P, h)/factorial(h)
        assert .01*target**2 < best <= whole + 2e-15
        assert whole < 5*target**2
    # A sign readout made from a calibrated uniform conditional random variable.
    # Its exact two-site agreement formula is checked directly for rational masses.
    mass = [[F(4, 15), F(1, 15), F(1, 15)],
            [F(1, 15), F(3, 15), F(1, 15)],
            [F(1, 15), F(1, 15), F(2, 15)]]
    assert sum(map(sum, mass)) == 1
    for scale in (1, 2, 10, 10**6):
        vals = [F(2, 5), F(-3, 7), F(2, 9)]
        prob = [(1+u/scale)/2 for u in vals]
        joint = sum(mass[i][j]*(prob[i]*prob[j]+(1-prob[i])*(1-prob[j]))
                    for i, j in product(range(3), repeat=2))
        exact = sum(mass[i][j]*vals[i]*vals[j] for i, j in product(range(3), repeat=2))
        assert (2*joint-1)*scale**2 == exact
    print("Cell test: h=3 deterministic lumping, collision difference and bit normalization")


def main():
    flat_count()
    z2_tube()
    coupled_s3()
    histogram()
    matching()
    spectral_selector()
    collision()


if __name__ == "__main__":
    main()
