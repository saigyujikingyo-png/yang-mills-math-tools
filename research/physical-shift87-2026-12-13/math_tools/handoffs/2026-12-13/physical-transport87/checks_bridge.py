"""Finite checks of the time-slice argument. No extrapolation."""
from __future__ import annotations
from itertools import product
from fractions import Fraction
import math
import numpy as np


def angle():
    # The 1^3 abelian Z2 Wilson circle is three copies of this Ising factor.
    for q in [Fraction(1, 100), Fraction(1, 5), Fraction(2, 5), Fraction(1, 2)]:
        rho = (1-q)/(1+q)
        c = rho/(1+rho*rho)
        for a, b in product(range(2), repeat=2):
            K = lambda x, y: q**(x != y)
            p = [[K(a,x)*K(x,y)*K(y,b) for y in range(2)] for x in range(2)]
            det = p[0][0]*p[1][1]-p[0][1]*p[1][0]
            marginals = [sum(row) for row in p] + [sum(col) for col in zip(*p)]
            assert det**2 == c*c*math.prod(marginals)
        assert abs(math.acosh(.5/float(c)) + math.log(float(rho))) < 2e-13
    print("Bridge threshold: 16 exact binary Wilson endpoint tables saturate the rate")


def projector(table, root, restricted):
    out = np.zeros((len(root), len(root)))
    blocks = {}
    for j, x in enumerate(table):
        blocks.setdefault(tuple(x[i] for i in restricted), []).append(j)
    for block in blocks.values():
        w = root[block]
        out[np.ix_(block, block)] = np.outer(w, w)/(w @ w)
    return out


def ring():
    n = 8
    q = .5
    rho = (1-q)/(1+q)
    c = rho/(1+rho**2)
    T = np.array([[1., q], [q, 1.]])/(1+q)
    xs = list(product(range(2), repeat=n))
    mass = np.array([math.prod(T[x[j-1], x[j]] for j in range(n)) for x in xs])
    assert abs(mass.sum()-1-rho**n) < 2e-13
    mass /= mass.sum()
    root = np.sqrt(mass)
    keep = set(range(n))
    E = [projector(xs, root, keep-{i}) for i in range(n)]
    eye = np.eye(len(xs))
    Q = [eye-e for e in E]
    H = sum(Q)
    gap = np.linalg.eigvalsh(H)[1]
    assert abs(gap-(1-2*c)) < 2e-12
    rng = np.random.default_rng(8704)
    f = rng.uniform(-1, 1, len(xs))*root
    ell = lambda v: np.array([np.linalg.norm(qi @ v) for qi in Q])
    grad = ell(f)
    for j in range(n):
        target = grad.copy()
        target[j] = 0
        for i in ((j+1) % n, (j-1) % n):
            target[i] += c*grad[j]
        assert (ell(E[j] @ f) <= target + 1e-12).all()
    prior = np.roll(np.eye(n), 1, axis=1)
    G = np.linalg.inv(np.eye(n)-c*(prior+prior.T))
    for i, j in product(range(n), repeat=2):
        distance = abs(i-j)
        shell = (rho**distance+rho**(n-distance))/(1-rho**n)/math.sqrt(1-4*c*c)
        assert abs(G[i, j]-shell) < 2e-12
    L = 4
    patch_gap = np.linalg.eigvalsh(sum(Q[:L]))[2**(n-L)]
    assert abs(patch_gap-(1-2*c*math.cos(math.pi/(L+1)))) < 2e-12
    p = np.array([(i+1)*(L-i)/2 for i in range(L)])
    M = p.sum()
    assert M == L*(L+1)*(L+2)/12
    gamma = (patch_gap*M*M/L-M)/(p @ p)
    assert gamma > 0
    assert np.linalg.eigvalsh(H @ H-gamma*H)[0] >= -5e-12
    blocks = [sum(p[i]*Q[(i+j) % n] for i in range(L)) for j in range(n)]
    upper = (p @ p)*H @ H + M*H
    assert np.linalg.eigvalsh(upper-sum(m @ m for m in blocks))[0] >= -1e-11
    print(f"Slice ring: {n} times, {len(xs)} paths, c={c:.6f}, gap={gap:.6f}, "
          f"local gap={patch_gap:.6f}, finite segment bound={gamma:.6f}")
    # Two disjoint communicating classes, and a spare position.
    mapping = {x:i for i,x in enumerate(xs)}
    rotation = np.eye(len(xs))[[mapping[x[1:]+x[:1]] for x in xs]]
    assert np.linalg.norm(rotation @ root-root) < 1e-12
    lifted = np.kron(np.eye(2), H)
    nulls = np.kron(np.eye(2), root[:,None])
    assert np.max(np.abs(lifted @ nulls)) < 2e-13
    assert np.max(np.abs(np.kron(np.eye(2), rotation) @ nulls-nulls)) < 2e-13
    slots = list(range(n))
    spare = n
    for i in list(range(n)) + [0]:
        slots[i], spare = spare, slots[i]
        assert sorted(slots+[spare]) == list(range(n+1))
    assert slots == [n-1]+list(range(n-1))
    print("Two disconnected classes: kernel fixed by translation, spare-slice moves are permutations")


def shift():
    # A positive, continuous-time binary transfer in its physical time.
    rho, n = .64, 6
    I = np.eye(2)
    P = np.full((2, 2), .5)
    K = lambda t: P + rho**t*(I-P)
    D = lambda t: rho**t*math.log(rho)*(I-P)
    Z = 1+rho**n
    alphas = [.07, .31, .79]
    times = np.arange(1, n+1, dtype=float)
    values = list(product(range(2), repeat=n))
    rng = np.random.default_rng(8709)
    h = rng.uniform(-1, 1, 2**n)
    def sums(s):
        slots = times+s
        slots[-1] = .4
        steps = np.mod(slots-np.roll(slots, 1), n)
        assert abs(steps.sum()-n) < 1e-12
        X = np.array(values)
        w = np.array([K(step)[X[:,j-1], X[:,j]] for j, step in enumerate(steps)])
        dw = np.array([D(step)[X[:,j-1], X[:,j]] for j, step in enumerate(steps)])
        path = np.prod(w, axis=0)/Z
        assert abs(path.sum()-1) < 3e-13
        partial = (dw/w-np.roll(dw/w, -1, axis=0))*path
        for j in range(n-1):
            omit = np.delete(X, j, axis=1)
            independent = np.tanh(omit @ np.arange(n-1))
            assert abs(partial[j] @ independent) < 5e-13
        return path @ h, partial[:-1].sum(axis=0) @ h
    for s in alphas:
        step = 1e-5
        deriv = (sums(s+step)[0]-sums(s-step)[0])/(2*step)
        assert abs(deriv-sums(s)[1]) < 3e-10
    print("Moving all retained times: simultaneous derivative = sum of partials, omitted slices cancel")


def main():
    angle()
    ring()
    shift()


if __name__ == "__main__":
    main()
