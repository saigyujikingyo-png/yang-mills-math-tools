"""Finite noncommuting Wilson control, two-slice bounds and reverse tests. No writes."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
from fractions import Fraction as F
from itertools import product
from math import pi, exp, log
import numpy as np

if not __debug__:
    raise SystemExit("Checks need assertions enabled")


def mul(a, b):
    i, j = a % 4, b % 4
    minus = ((a // 4) ^ (b // 4) ^
             int((i != 0 and i == j) or (i, j) in {(2, 1), (3, 2), (1, 3)}))
    return (i ^ j) + 4 * minus


def inv(x):
    return x if x % 4 == 0 else x ^ 4


def adj(g, x):
    return mul(mul(g, x), inv(g))


def trace(x):
    return (x == 0) - (x == 4)


def wilson(q):
    # One-site two-space torus. Full time link averaged, positive magnetic half weights.
    # beta=2 log(q). A single overall factor cancels upon Perron normalization.
    group = list(range(8))
    pts = list(product(group, repeat=2))
    for a, b, c in product(group, repeat=3):
        assert mul(mul(a, b), c) == mul(a, mul(b, c))
    assert all(mul(a, inv(a)) == 0 for a in group)
    def mag(x):
        return trace(mul(adj(x[0], x[1]), inv(x[1])))
    def time(a, b):
        return sum(trace(mul(x, inv(y))) for x, y in zip(a, b))
    def move(x, g):
        return tuple(adj(g, u) for u in x)
    def index(x):
        return 8 * x[0] + x[1]
    orbit = [[index(move(x, g)) for g in group] for x in pts]
    C = np.array([[q**(4 + 2 * time(x, y)) for y in pts] for x in pts], dtype=np.int64)
    U = np.array([q**(1 + mag(x)) for x in pts])
    T = np.stack([C[:, jc].sum(axis=1) for jc in orbit], axis=1)
    T = U[:, None] * T * U
    assert np.array_equal(T, T.T)
    assert all(np.array_equal(T[i], T[j]) for i, jc in enumerate(orbit) for j in jc)
    assert len(set(map(min, orbit))) == 28
    assert max(mag(x) for x in pts) > min(mag(x) for x in pts)
    # Integer transfer, without any vacuum division, check two nontrivial traces.
    sq = T.astype(object) @ T.astype(object)
    Z2, Z4 = np.trace(sq), sum(int(v)**2 for v in sq.ravel())
    assert 0 < Z4 < Z2**2
    print("Q8", q, "integer purity at length two", F(Z4, Z2**2))
    lam = np.linalg.eigvalsh(T.astype(float))
    assert abs(lam[0]) <= 1.e-13 * lam[-1]
    assert sum(lam >= 1.e-11 * lam[-1]) == 28
    return T.astype(float) / lam[-1]


err = 0.


def near(x, y):
    global err
    e = np.max(np.abs(x - y))
    err = max(float(e), err)
    assert e < 2.e-11, (x, y)


def KL(p, q):
    return np.sum(p * np.log(p / q))


def compare(T):
    Tm = [np.eye(len(T))]
    for i in range(32):
        Tm.append(Tm[-1] @ T)
    K = [np.trace(M) for M in Tm]
    def diag(M):
        return np.diag(M)
    def pair(n, b):
        return Tm[b] * Tm[n-b] / K[n]
    def sv(A):
        return np.linalg.svd(A, compute_uv=False)
    tested = 0
    for n in (8, 12, 16, 20, 24, 32):
        P0 = diag(Tm[n]) / K[n]
        for b in range(1, n//4+1):
            P = pair(n, b)
            Q = pair(2*b, b)
            near(P.sum(axis=0), P0)
            near(Q.sum(), 1.)
            S = P0[:, None] * P0
            I = KL(P, S)
            D = KL(P, Q)
            R = KL(P, np.sqrt(S) * Tm[b])
            near(D + I, log(K[2*b]) + 2 * R)
            assert -1.e-12 < R <= log(K[n-b]/K[n]) + 1.e-12
            near(np.sum(sv(np.sqrt(Q))**4), K[4*b] / K[2*b]**2)
            A = np.sqrt(P)
            # Loop of 2p pointwise square roots for alternative copy assignments.
            for p in (2, 3, 5):
                near(np.sum(sv(A)**(2*p)), np.trace(np.linalg.matrix_power(A @ A.T, p)))
            for h in (1, 2, n//8):
                c = n - b - 2*h
                g = np.sqrt(diag(Tm[c]))
                f = Tm[h] @ g
                ratio = Tm[n-b] / f[:, None] / f[None, :]
                assert ratio.min() > 0 and ratio.max() <= 1 + 2.e-13
                near(np.sum(P / ratio), (g @ Tm[b+2*h] @ g) / K[n])
                # The conditional KL increment equals the two-band information difference.
                def pair_term(a):
                    return KL(pair(n, a), np.sqrt(S) * Tm[n-a])
                inc = pair_term(c) - pair_term(n-b) - 2 * pair_term(n-h)
                # D(P_{x,u} || pi(x) T_h(x,u) g(u)/f(x)), no normalization of g.
                side = KL(pair(n,h), P0[:,None] * Tm[h] * g[None,:] / f[:,None])
                cross = np.sum(pair(n,c)*np.log(Tm[c]/g[:,None]/g[None,:])) - np.sum(P*np.log(ratio))
                near(inc + 2*side, cross)
                assert inc > -1.e-12 and inc <= -np.sum(P*np.log(ratio)) + 1.e-12
                assert -np.sum(P*np.log(ratio)) <= log(K[c] / K[n]) + 1.e-12
                if c >= .75*n:
                    assert log(K[c] / K[n]) <= 2*(n-c)*log(K[n//2])/n + 1.e-12
                Z = g @ Tm[n-c] @ g
                opened = f[:, None] * Tm[b] * f[None, :] / Z
                near(opened.sum(), 1.)
                assert np.max(P / opened) <= Z / K[n] + 1.e-12
                tilted = P**.62 * Q**.38
                tilted /= tilted.sum()
                assert KL(tilted, opened) <= KL(tilted, P) + log(Z/K[n]) + 1.e-12
                tested += 1
    return tested

def low_rank():
    rng = np.random.default_rng(1412100)
    count = 0
    for n, m, rank in product((7, 19, 31), (9, 20), (1, 3, 5)):
        p = rng.random((n, m))**7
        p[:min(n,m), :min(n,m)] += 10*np.eye(min(n,m))
        p /= p.sum()
        px, py = p.sum(axis=1), p.sum(axis=0)
        S = px[:, None] * py
        A = np.sqrt(p)
        purity = np.sum((A @ A.T)**2)
        for _ in range(9):
            q = rng.standard_normal((n, rank)) @ rng.standard_normal((rank, m))
            q /= abs(q).sum()
            qn = q / q.sum()
            w = rng.normal(size=(n, 3, rank)) @ rng.normal(size=(rank, 2*m))
            v = np.linalg.norm(w.reshape(n, 3, m, 2), axis=(1, 3))
            v /= np.linalg.norm(v)
            aff = np.sum(A*v)
            assert aff**4 <= rank*purity + 1.e-13
            for factor in (1., 3., 13., 24.):
                E = (p > factor*S)
                delta = np.max(px @ E)
                delta = max(delta, np.max(E @ py))
                val = p[E].sum()
                assert val <= abs(p-q).sum() + rank*delta + 1.e-13
                assert (1+2*np.sqrt(rank*delta))*abs(p-qn).sum() >= 2*val-4*np.sqrt(rank*delta)-1.e-12
                assert aff <= np.sqrt(1-val+1.e-14)+np.sqrt(rank*delta)
                count += 1
    # Sharp rank error on a diagonal event and a complex auxiliary direction.
    for m in range(3, 23):
        for rank in range(1, m):
            p = np.eye(m) / m
            q = p.copy()
            q[rank:] = 0
            near(abs(p-q).sum() + rank/m, 1.)
            w = np.sqrt(q*m/rank)
            near(np.sum(w*np.sqrt(p)), np.sqrt(rank/m))
    return count


def radial():
    # Two transverse modes. Integrate the expansion exactly up to zeta(4).
    def f(n):
        return F(1, n**4)
    N = 600
    z = sum(f(i) for i in range(1, N+1))
    odd = sum(f(i) for i in range(1, N+1, 2))
    assert odd == z-sum(f(i) for i in range(1,N//2+1))/16
    assert z < pi**4/90 < z+F(1, 3*N**3)
    assert abs(float(16*odd/z)-15) < 1.e-8
    return (3*pi*pi/720, 3*pi*pi/48)


if __name__ == "__main__":
    print("Cyclic, cut and open tests", sum(compare(wilson(q)) for q in (2, 3, 4)))
    print("Signed and auxiliary inequalities", low_rank())
    print("Two transverse SU(2) constants", radial(), "worst residual", err)
