"""Independent checks on a finite Z2 Wilson system with all center sectors.

The geometry is 4 x 2 x n in three Euclidean dimensions. Bit one is -1.
The four-dimensional statement uses analytic estimates, not this fixture.
"""
from __future__ import annotations

import math
from fractions import Fraction as F
from itertools import product

import numpy as np


def walsh(a):
    """Unnormalised Walsh transform over bits, with arbitrary-size integers."""
    n = len(a)
    h = 1
    b = list(a)
    while h < n:
        for first in range(0, n, 2 * h):
            for i in range(first, first + h):
                x, y = b[i], b[i + h]
                b[i], b[i + h] = x + y, x - y
        h *= 2
    return b


def plus_count(states, edges):
    mask = len(states) - 1
    assert (mask & (mask + 1)) == 0
    ans = np.zeros_like(states, dtype=np.int32)
    for i, j, sign in edges:
        ans += 1 - (((states >> i) ^ (states >> j) ^ sign) & 1)
    return ans


def dual(cx, ct, shift):
    """Two transverse layers of dual Ising cubes, with 8 independent twists.

    Spatial periods (cx,shift), (0,ct).  Crossing +cx subtracts shift.
    Each dual edge has weight 2 for agreeing transported spins and 1 otherwise.
    """
    d = cx * ct
    assert d == 16 and 0 <= shift < ct
    states = np.arange(1 << d, dtype=np.int64)
    count = np.fromiter((int(i).bit_count() for i in states), dtype=np.int32)
    total = 0
    # In the transverse direction two oriented bonds join the same sites.
    # Twist zero gives 4 for two equal bits, 1 otherwise, twist one is flat 2.
    conv = walsh([4 ** (d - int(b)) for b in count])
    for tx, tt in product(range(2), repeat=2):
        edge = []
        for x in range(cx):
            for t in range(ct):
                u = x * ct + t
                edge.append((u, x * ct + (t + 1) % ct, tt * (t == ct - 1)))
                if x + 1 < cx:
                    edge.append((u, u + ct, 0))
                else:
                    edge.append((u, (t - shift) % ct, tx ^ (tt * (t < shift))))
        weight = [1 << int(b) for b in plus_count(states, edge)]
        freq = walsh(weight)
        kernel = sum(x * x * y for x, y in zip(freq, conv))
        assert kernel % len(states) == 0
        total += kernel // len(states) + (1 << d) * sum(weight)**2
    assert not total % 2
    return total // 2


def links():
    """A tree-gauge representative for each of the 2^9 spatial slice orbits."""
    def vertex(x, y):
        return 2 * (x % 4) + (y % 2)

    def edge(x, y, axis):
        return 2 * vertex(x, y) + axis

    tree = {edge(x, 0, 0) for x in range(3)} | {edge(x, 0, 1) for x in range(4)}
    free = sorted(set(range(16)) - tree)
    reps = [sum(((n >> k) & 1) << e for k, e in enumerate(free)) for n in range(512)]
    gauge = []
    for j in range(128):
        g = j << 1  # quotient by the global sign only
        mask = 0
        for x, y, a in product(range(4), range(2), range(2)):
            end = vertex(x + (a == 0), y + a)
            mask |= (((g >> vertex(x, y)) ^ (g >> end)) & 1) << edge(x, y, a)
        gauge.append(mask)
    assert len({g ^ r for g in gauge for r in reps}) == (1 << 16)

    magnetic, electric, words = [], [], []
    for r in reps:
        plaquettes = []
        for x, y in product(range(4), range(2)):
            mask = (1 << edge(x, y, 0)) | (1 << edge(x + 1, y, 1))
            mask |= (1 << edge(x, y + 1, 0)) | (1 << edge(x, y, 1))
            plaquettes.append((-1)**((r & mask).bit_count()))
        magnetic.append(3**plaquettes.count(1))
        electric.append(sum(3**(16 - (r ^ g).bit_count()) for g in gauge))
        words.append(plaquettes)
    return magnetic, electric, np.asarray(words, dtype=float).T


def traces(m, e):
    """Integer traces of (diag(m) E)^2 and (diag(m) E)^4."""
    n = len(m)
    f = walsh(e)
    assert min(f) > 0
    sq = []
    for i in range(n):
        inner = walsh([m[j] * e[i ^ j] for j in range(n)])
        row = walsh([a * b for a, b in zip(inner, f)])
        assert not any(x % n for x in row)
        sq.append([m[i] * (x // n) for x in row])
    t2 = sum(sq[i][i] for i in range(n))
    t4 = sum(sq[i][j]*sq[j][i] for i, j in product(range(n), repeat=2))
    return t2, t4


def powers(m, e, n):
    ids = np.arange(len(m))
    b = np.sqrt(m)
    t = np.outer(b, b) * np.asarray(e)[ids[:, None] ^ ids]
    t /= np.linalg.eigvalsh(t)[-1]
    out = [np.eye(len(m)), t]
    while len(out) <= n:
        out.append(out[-1] @ t)
    return out


def conditional(p, distance, offset, vals):
    """E[U_i | X_0,X_distance] and E[U_i U_j | X_0,X_distance]."""
    def predict(val):
        return ((p[offset] * val) @ p[distance - offset]) / p[distance]
    q = {}
    for i in range(len(vals)):
        for j in range(i + 1):
            q[j, i] = q[i, j] = predict(vals[i]*vals[j])
    return [predict(v) for v in vals], q


def joint_four(p, vals, circle=20, split=8):
    """Verify (1) with unequal arms, both two-point costs and all cross terms."""
    f, s = conditional(p, split, 1, vals)
    _, q = conditional(p, circle - split, 1, vals)
    wt = p[split]*p[circle - split] / np.trace(p[circle])
    assert abs(wt.sum() - 1) < 1e-13
    pairs = list(product(range(len(vals)), repeat=2))
    c = {(i, j): s[i, j]-f[i]*f[j] for i, j in pairs}
    def table(v):
        return np.asarray([v(i,j) for i,j in pairs]).reshape(len(vals),len(vals))
    cost = table(lambda i,j: (wt*c[i,j]*q[i,j]).sum())
    fake = table(lambda i,j: (wt*c[i,j]).sum()*(wt*q[i,j]).sum())
    # The deterministic alternatives use (1-time_shift^2)^k (P_i U_i).
    # All nonconstant terms lie in the past because k <= 3 and the arm is 12.
    def corr(i,j,lag):
        points = {}
        for t, u in ((-1,i),(1,i),(-1-2*lag,j),(1-2*lag,j)):
            points[t] = points.get(t, 1) * vals[u]
        times = sorted(points)
        acc = np.eye(len(wt))
        for left, right in zip(times,times[1:]):
            acc = (acc * points[left]) @ p[right-left]
        return ((acc * points[times[-1]]) * p[circle+times[0]-times[-1]]).sum()/np.trace(p[circle])
    cov = [table(lambda i,j: corr(i,j,lag)) for lag in range(4)]
    zero = table(lambda i,j: (wt*s[i,j]*q[i,j]).sum())
    assert np.max(np.abs(zero-cov[0])) < 1e-11
    assert min(np.linalg.eigvalsh(cost)) > 0
    assert np.linalg.norm(cost-fake) > 1e-5
    for k in range(1,4):
        gram = math.comb(2*k,k)*cov[0]
        for j in range(1,k+1):
            gram += (-1)**j * math.comb(2*k,k-j) * (cov[j]+cov[j].T)
        assert min(np.linalg.eigvalsh(gram-cost)) > -1e-11
    return cost.sum(), fake.sum()


def run():
    m, e, words = links()
    t2, t4 = traces(m,e)
    sq = dual(4, 4, 0)
    twist = dual(2, 8, 2)
    c0, c2 = dual(2, 8, 0), dual(2, 8, 4)
    assert dual(2, 8, 6) == twist
    # Weight of the -1 type of the translation of order four.
    p2 = F(c0 - 2*twist + c2, 4*c0)
    assert 0 < c2 <= sq and p2 >= 0
    assert F(twist,sq) == F(c0,sq)*(1-4*p2)/2 + F(c2,2*sq)
    assert 2*twist <= c0+c2 and c0 >= sq
    assert t4 == sq * 2**64
    assert sq < twist and twist * 2**64 <= t2**2
    extra = F(twist, sq)
    trace_ratio = F(t2*t2,t4)
    p = powers(m,e,20)
    assert abs(np.trace(p[2])**2/np.trace(p[4])-float(trace_ratio)) < 1e-10
    cross, detached = joint_four(p,words[::2])
    print("Wilson Z2, original square numerator", sq)
    print("Wilson Z2, diagonal numerator       ", twist)
    print("diamond/square", str(extra))
    print("two half tori/square", str(trace_ratio))
    print("C_0,C_2 numerators",c0,c2)
    print("order-four translation, weight of -1",p2)
    print("paired and detached four-point costs",format(cross,'.11g'),format(detached,'.11g'))


if __name__ == '__main__':
    run()
