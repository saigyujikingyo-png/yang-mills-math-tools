"""Offline checks for the thick-buffer and quotient calculations, Python 3 + NumPy."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import math
import numpy as np

if not __debug__:
    raise SystemExit("Run without -O. Checks use assert.")


def pinned():
    def cos(p):
        return (1, 0, -1, 0)[p % 4]

    def g(z):
        return sum(F(cos(sum(x * y for x, y in zip(p, z))),
                     256 * (8 - 2 * sum(map(cos, p))))
                   for p in product(range(4), repeat=4) if any(p))

    h = (3 * g((0,) * 4) + g((1, 0, 0, 0)) - g((2,) * 4)
         - 2 * g((1, 2, 2, 2)) - g((1, 1, 2, 2))) / 2
    assert h == F(103847, 430080)
    assert sum(F(3 ** k, math.factorial(k)) for k in range(9)) > 20
    assert F(1, 6) + F(1, 40) + F(10, 256) < h
    # Independent Dirichlet solve on the same one-pin torus.
    pts = list(product(range(4), repeat=4))
    lap = 8 * np.eye(len(pts))
    for i, x in enumerate(pts):
        for j in range(4):
            y = list(x)
            y[j] = (x[j] + 1) % 4
            k = pts.index(tuple(y))
            lap[i, k] -= 1
            lap[k, i] -= 1
    G = np.zeros_like(lap)
    G[1:, 1:] = np.linalg.inv(lap[1:, 1:])
    c = [pts.index(tuple(map(int, s))) for s in ("2222", "1222", "1122", "2122")]
    u = sum(G[i, i] + G[j, j] + 2 * G[i, j] for i, j in zip(c, c[1:] + c[:1])) / 16
    assert abs(float(h) - u) < 1.e-13
    # A unit vector n with all four components nonzero. Multiply angular
    # numerator from (46) by 1/(8*pi^2), verifying its rational part.
    n = [F(1, 2), F(-1, 2), F(-1, 2), F(1, 2)]
    for i, j in product(range(4), repeat=2):
        m = int(i == j)
        avg = F(m, 4) - 2 * (m + 2 * n[i] * n[j]) / 24
        assert avg / 8 == (m - n[i] * n[j]) / 48
    print("Pinned torus A/(kappa |X|^2)", h, "angular coefficient 1/48")


def q8(a, b):
    # Signed basis elements 1, i, j, k.
    i, j = abs(a), abs(b)
    s = 1 if a * b > 0 else -1
    if i == 1 or j == 1:
        return s * max(i, j)
    if i == j:
        return -s
    return s * (9 - i - j) * (1 if (j - i) % 3 == 1 else -1)


def centres():
    hs = (1, 2, 3, 4, -1, -2, -3, -4)
    sizes = []
    for flip in (0, 1):
        edges = [(u, u, value) for u in range(2) for value in (2, 3)]
        edges += [(u, u ^ flip, 1) for u in range(2)]
        orbit = defaultdict(int)
        for g in product(hs, repeat=2):
            x = tuple(q8(q8(g[i], v), g[j] if abs(g[j]) == 1 else -g[j])
                      for i, j, v in edges)
            orbit[x] += 1
        assert set(orbit.values()) == {2 ** (2 - flip)}
        assert len(orbit) * 2 ** (2 - flip) == len(hs) ** 2
        sizes.append(len(orbit))
    assert sizes == [16, 32]
    print("Q8 orbit sizes, two circles / one circle", sizes)

    # Lie algebra simple, group disconnected. Two non-collinear SU2 axes
    # leave the scalar centre, while finite labels select four centralizers.
    from itertools import permutations
    perms = tuple(permutations(range(3)))

    def compose(a, b):
        return tuple(a[b[j]] for j in range(3))

    flip, cycle = (1, 0, 2), (1, 2, 0)
    orders = [2 * sum(all(compose(g, x) == compose(x, g) for x in gens)
                      for g in perms) for gens in ((), (flip,), (cycle,), (flip, cycle))]
    assert orders == [12, 4, 6, 2]
    print("SU2 x S3 full stabilizer orders", orders)


def skew(x):
    a, b, c = x
    return np.array([[0., -c, b], [c, 0., -a], [-b, a, 0.]])


def multiply(x, y):
    return np.r_[x[0] * y[0] - x[1:] @ y[1:],
                 x[0] * y[1:] + y[0] * x[1:] + np.cross(x[1:], y[1:])]


def inv(x):
    return x * np.array([1, -1, -1, -1])


def expq(v):
    s = np.linalg.norm(v)
    return np.r_[math.cos(s), np.sinc(s / math.pi) * v]


def rot(x):
    k = skew(x[1:])
    return np.eye(3) + 2 * (x[0] * k + k @ k)


def geodesic(U, X, t):
    return np.stack([multiply(expq(t * v), q) for v, q in zip(X.reshape(-1, 3), U)])


def diff(func, h=0.00025):
    return (-func(2 * h) + 8 * func(h) - 8 * func(-h) + func(-2 * h)) / (12 * h)


def logdet(M):
    sign, log = np.linalg.slogdet(M)
    assert sign > 0
    return log


class Fibre:
    """One spatial vertex with three loops, and a nontrivial periodic time chain."""
    def __init__(self, U):
        self.U = U
        t = len(U) // 4
        self.edges = [(i, (i + int(j == 0)) % t) for i in range(t) for j in range(4)]
        d = np.zeros((12 * t, 3 * t))
        self.R = [rot(q) for q in U]
        for e, (x, y) in enumerate(self.edges):
            r = d[3 * e:3 * e + 3]
            r[:, 3 * x:3 * x + 3] -= np.eye(3)
            r[:, 3 * y:3 * y + 3] += self.R[e]
        self.d = d
        self.H = d.T @ d
        self.logh = logdet(self.H) / 2
        self.G = np.linalg.inv(self.H)
        self.omega = self.G @ d.T
        self.Q = np.eye(12 * t) - d @ self.omega

    def basis(self):
        return np.linalg.qr(self.d, mode="complete")[0][:, len(self.H):]

    def M(self, X):
        A = np.zeros_like(self.d)
        for e, (x, y) in enumerate(self.edges):
            r = A[3 * e:3 * e + 3]
            B = skew(X[3 * e:3 * e + 3])
            r[:, 3 * x:3 * x + 3] += B
            r[:, 3 * y:3 * y + 3] += B @ self.R[e]
        return A

    def Hprime(self, X):
        K = self.d.T @ self.M(X)
        return K + K.T


def direction(U, j):
    e = 4 * j + 1
    tau = .41 + .12 * U[e + 1, 0]
    q, h = U[e], U[e - 1]
    p = multiply(multiply(h, U[e + 4]), inv(h))
    return tau, p, q


def local_field(U, j):
    tau, p, q = direction(U, j)
    X = np.zeros((len(U), 3))
    X[4 * j + 1] = tau * multiply(p, inv(q))[1:]
    return X.ravel()


def map_edge(U, j):
    tau, p, q = direction(U, j)
    n = np.linalg.norm(q + tau * p)
    out = (q + tau * p) / n
    back = (tau * (out @ p) + math.sqrt(1 - tau * tau + (tau * (out @ p)) ** 2)) * out - tau * p
    assert np.linalg.norm(back - q) < 5.e-15
    return out, (1 + tau * (q @ p)) / n ** 4


def surgery(U, active):
    F = U.copy()
    DF = np.eye(len(U) * 3)
    jac = 1.
    for j in active:
        e = 4 * j + 1
        F[e], J = map_edge(U, j)
        jac *= J
        for f, k in product((e, e + 1, e - 1, e + 4), range(3)):
            v = np.eye(3)[k]

            def response(t):
                A = U.copy()
                A[f] = multiply(expq(t * v), U[f])
                return multiply(map_edge(A, j)[0], inv(F[e]))[1:]

            DF[3 * e:3 * e + 3, 3 * f + k] = diff(response)
    assert abs(logdet(DF) - math.log(jac)) < 8.e-11
    return F, DF, jac


def action(U):
    # All six Wilson faces at each time, one spatial vertex.
    t = len(U) // 4
    total = 0.
    for i in range(t):
        for a in range(3):
            for b in range(a + 1, 4):
                j = (i + int(a == 0)) % t
                p = multiply(U[4 * i + a], U[4 * j + b])
                q = multiply(U[4 * i + b], U[4 * i + a])
                total += 1 - p @ q
    return total


def sub(M, rows, cols):
    return M[np.ix_(rows, cols)]


def root_inv(M):
    lam, W = np.linalg.eigh(M)
    assert lam[0] > 0
    return (W * lam ** -.5) @ W.T


def schur(H, R, AA):
    # Activity at time pairs (0,1) and (6,7), two common 4-slice buffers.
    A, B = list(range(6)), list(range(18, 24))
    S = list(range(6, 18)) + list(range(24, 36))
    Ht = H + R
    B0 = (logdet(Ht) - logdet(H)) / 2
    assert np.linalg.eigvalsh(H - AA)[0] > -1.e-12
    charge = (logdet(sub(AA + R, S, S)) - logdet(sub(AA, S, S))) / 2
    assert -1.e-12 <= B0 <= charge + 1.e-12
    L = sub(Ht, S, S)
    I = A + B
    K = sub(Ht, I, I) - sub(Ht, I, S) @ np.linalg.solve(L, sub(Ht, S, I))
    U, W, C = K[:6, :6], K[6:, 6:], K[:6, 6:]
    X = root_inv(U) @ C @ root_inv(W)
    rho = np.linalg.norm(X, 2)
    assert rho < .5
    flow = (logdet(L) + logdet(U) + logdet(W) - logdet(Ht)) / 2
    assert abs(flow + logdet(np.eye(6) - X.T @ X) / 2) < 1.e-12
    assert -1.e-12 <= flow <= 6 * rho ** 2 + 1.e-12
    return rho, flow, B0, charge


def geometry():
    rng = np.random.default_rng(300721)
    U = np.stack([expq(rng.normal(size=3) * .24) for _ in range(48)])
    O = Fibre(U)
    AA, R = np.zeros_like(O.H), np.zeros_like(O.H)
    # Independent Neumann low-mode corrections, with a synthetic threshold.
    for J in (range(2, 6), range(8, 12)):
        rows = [3 * e + k for e, (a, b) in enumerate(O.edges) if a in J and b in J
                for k in range(3)]
        d = O.d[rows]
        cols = [3 * x + k for x in J for k in range(3)]
        A = .5 * d[:, cols].T @ d[:, cols]
        eigs, W = np.linalg.eigh(A)
        AA[np.ix_(cols, cols)] = A
        R[np.ix_(cols, cols)] = (W * np.maximum(0, .75 - eigs)) @ W.T
    assert np.linalg.matrix_rank(R) > 0
    basis = O.basis()
    rows = []
    sch = []
    for a, b in product((0, 1), repeat=2):
        U1, DF, jac = surgery(U, [j for j, yes in ((0, a), (6, b)) if yes])
        K = Fibre(U1)
        assert np.linalg.norm(DF @ O.d - K.d) < 1.e-10
        Jh = np.linalg.slogdet(K.basis().T @ DF @ basis)[1]
        assert abs(Jh - math.log(jac) - O.logh + K.logh) < 1.e-10
        rows.append([K.logh, Jh, math.log(jac), action(U1)])
        sch.append(schur(K.H, R, AA))
    contrast = np.array([1., -1., -1., 1.]) @ rows
    assert np.linalg.norm(contrast[2:]) < 1.e-11
    assert abs(contrast[0] + contrast[1]) < 1.e-10
    assert abs(contrast[0]) > 1.e-10
    rho, residual, cost, charge = np.array(sch).max(axis=0)
    assert abs(contrast[0]) <= 2 * (charge + 6 * rho ** 2) + 1.e-11
    print("SU2 log h / horizontal log Jacobian cross", contrast[:2])
    print("Normalized Schur cross, interaction, repair cost, low-mode bound",
          *(round(x, 10) for x in (rho, residual, cost, charge)))
    X, Y = (local_field(U, j) for j in (0, 6))
    Q = O.Q
    Xh, Yh = Q @ X, Q @ Y
    W = O.omega
    theory = -Q @ (O.M(X) @ W @ Y + O.M(Yh) @ W @ X)

    def lifted(t):
        A = geodesic(U, Xh, t)
        return Fibre(A).Q @ local_field(A, 6)

    def half_bracket(X1, Y1):
        return np.cross(X1.reshape(-1, 3), Y1.reshape(-1, 3)).ravel()

    covar = Q @ (diff(lifted) - half_bracket(Xh, Yh))
    assert np.linalg.norm(covar - theory) < 2.e-10
    assert np.linalg.norm(covar) > 1.e-7

    def om_deriv(V, Z):
        return diff(lambda t: Fibre(geodesic(U, V, t)).omega @ Z)
    curv_fd = om_deriv(Xh, Yh) - om_deriv(Yh, Xh) + 2 * W @ half_bracket(Xh, Yh)
    curv = O.G @ (O.M(Xh).T @ Yh - O.M(Yh).T @ Xh)
    assert np.linalg.norm(curv_fd - curv) < 2.e-10
    assert np.linalg.norm(curv) > 1.e-7

    def dY(t):
        K = Fibre(geodesic(U, X, t))
        return np.trace(K.G @ K.Hprime(Y)) / 2

    mixed = -.5 * np.trace(O.G @ O.Hprime(X) @ O.G @ O.Hprime(Y))
    assert abs(diff(dY, h=.006) - mixed) < 1.e-11
    print("Connection, curvature, mixed log h", *(f"{x:.10g}" for x in
          (np.linalg.norm(covar), np.linalg.norm(curv), mixed)))


def tr(t):
    return 6 ** t + 2 * 3 ** t


@lru_cache(None)
def kernel(t, a, b):
    return (6 ** t - 3 ** t) // 3 + (a == b) * 3 ** t


@lru_cache(None)
def pair(t, x, y):
    return kernel(t, x[0], y[0]) * kernel(t, x[1], y[1])


states = tuple(product(range(3), repeat=2))


def ratios(counter, norm):
    return (sum(F(a * w, b) for (a, b), w in counter.items()) / norm,
            sum(F(min(a, b) * w, b) for (a, b), w in counter.items()) / norm)


def exact_bands(m, t, gap):
    s = m * (t + gap)
    weights = defaultdict(int)
    one = total = joint = 0
    orbit_counts = defaultdict(int)
    for states_raw in product(states, repeat=m if gap == 0 else 2 * m):
        x = states_raw[:m]
        y = states_raw[m:] if gap else x[1:] + x[:1]
        plus = minus = base = other = double = 1
        for i in range(m):
            u = pair(t, x[i], y[i])
            v = pair(t, x[i], y[i][::-1])
            plus *= u + v
            minus *= u - v
            base *= u
            other *= v if i == 0 else u
            double *= v if i < 2 else u
            if gap:
                w = pair(gap, y[i], x[(i + 1) % m])
                base *= w
                other *= w
                double *= w
        joint += double
        orbit_counts[base, double] += 1
        weights[F(plus - minus, plus + minus).as_integer_ratio()] += base
        total += base
        one += min(base, other)
    assert joint == total == tr(s) ** 2
    assert all(orbit_counts[b, a] == n for (a, b), n in orbit_counts.items())
    exact, clipped = ratios(weights, total)
    p = F(tr(2 * s), total)
    assert exact == p and F(one, total) <= clipped <= p
    assert F(one, total) >= F(tr(s), tr(t) * tr(s - t)) ** 2
    if m == 2:
        H = math.fsum(n * math.sqrt(a*b) for (a, b), n in orbit_counts.items()) / total
        H_bounded = math.fsum(n * a * 2 * math.sqrt(a*b) / (a+b)
                              for (a, b), n in orbit_counts.items()) / total
        assert abs(H - H_bounded) < 5.e-15 and H <= float(clipped) + 5.e-15
        if gap == 0:
            assert clipped == p and abs(H - float(p)) < 5.e-15
    if m == 3 and gap == 0 and t == 1:
        assert (76, 49) in weights and clipped < p
    print("Z3 bands", (m, t, gap), "purity", p, "bounded", clipped, "single", F(one, total))
    return clipped


def asymmetric_bands(symmetrize):
    # Two width-two bands, midpoint variables w in each. The j=1 transport
    # cycles only the first component, breaking label symmetry.
    @lru_cache(None)
    def table(x, y, a, b, w):
        x1 = x[::-1] if a else x
        y1 = y[::-1] if b else y
        z1 = ((w[0] + 1) % 3, w[1])
        f0 = pair(1, x1, w) * pair(1, w, y1)
        f1 = pair(1, x1, z1) * pair(1, z1, y1[::-1])
        return (f1, f0) if a ^ b else (f0, f1)
    bits = tuple(product((0, 1), repeat=2)) if symmetrize else ((0, 0),)
    weights = defaultdict(int)
    norm = single = 0
    for x, y in product(states, repeat=2):
        first = [table(x, y, a, b, w) for a, b in bits for w in states]
        last = [table(y, x, a, b, w) for a, b in bits for w in states]
        for (u, v), (a, b) in product(first, last):
            key = F(u * b + v * a, u * a + v * b).as_integer_ratio()
            weights[key] += u * a
            norm += u * a
            single += min(u, v) * a
    assert norm == tr(4) ** 2 * len(bits) ** 2
    exact, clipped = ratios(weights, norm)
    p = F(tr(8), tr(4) ** 2)
    if symmetrize:
        assert exact == p and F(single, norm) <= clipped < p
    else:
        assert exact != p
    print("Asymmetric transport, fair bits", symmetrize, "mean", exact, "bounded", clipped)


def local_bath():
    # Z3 two-replica width-two bridges. lambda=0,1/2,1 give rational weights.
    x, y = (0, 1), (1, 2)

    def w(k, e, z):
        d = kernel(1, x[e], z)
        r0 = kernel(1, z, y[e])
        r1 = kernel(1, z, y[1-e])
        return F(d * (r0, math.isqrt(r0 * r1), r1)[k], 16)

    def density(k, z):
        return w(k, 0, z[0]) * w(k, 1, z[1])

    def gate(k, e, u, v, r):
        if r >= w(k, e, v):
            return u, v, r, F(1)
        jac = w(k, e, u) / w(k, e, v)
        return v, u, r * jac, jac

    total = 0
    for k, e, u, v, j in product(range(3), range(2), range(3), range(3), range(64)):
        r = F(j, 64)
        a, b, t, jac = gate(k, e, u, v, r)
        assert gate(k, e, a, b, t) == (u, v, r, 1 / jac)
        assert w(k, e, a) * jac == w(k, e, u)
        total += 1

    def transition(k):
        M = np.full((len(states),) * 2, F(0), dtype=object)
        for i, z in enumerate(states):
            for e, v in product(range(2), range(3)):
                y0 = list(z)
                y0[e] = v
                j = states.index(tuple(y0))
                prob = w(k, e, v)
                M[i, j] += prob / 6
                M[i, i] += (1 - prob) / 6
        p = np.array([density(k, z) for z in states], dtype=object)
        assert (M.sum(axis=1) == 1).all()
        assert (p[:, None] * M == p[None, :] * M.T).all()
        return p, M

    f0, _ = transition(0)
    f1, K1 = transition(1)
    f2, K2 = transition(2)
    z0, z1, z2 = f0.sum(), f1.sum(), f2.sum()
    assert z2 / z0 == F(pair(2, x, y[::-1]), pair(2, x, y))
    p0, p1, p2 = f0 / z0, f1 / z1, f2 / z2
    claimed = F(0)
    forward = []
    backward = []
    for a, b, c in product(range(len(states)), repeat=3):
        f = f0[a] * K1[a, b] * K2[b, c]
        g = f2[c] * K2[c, b] * K1[b, a]
        work_ratio = (f1[a] / f0[a]) * (f2[b] / f1[b])
        assert g == f * work_ratio
        claimed += f * work_ratio / z0
        if f:
            forward.append(f / z0)
            backward.append(g / z2)
    assert claimed == z2 / z0 and sum(forward) == sum(backward) == 1

    def kl(p, q):
        return sum(float(a) * math.log(float(a / b)) for a, b in zip(p, q))

    def tv(p, q):
        return sum(abs(a - b) for a, b in zip(p, q)) / 2

    eta = max(tv(p0 @ K1, p1), tv(p0 @ K1 @ K2, p2),
              tv(p2 @ K2, p2), tv(p2 @ K2 @ K1, p1))
    work = np.array([math.log(float(a / b)) for a, b in zip(f0, f2)])
    lag = float((p0 + p0 @ K1 - p2 @ K2 - p2 @ K2 @ K1) @ work / 2)
    D0, D1 = kl(forward, backward), kl(backward, forward)
    D = float(work.max() - work.min()) * float(F(1, 2) + eta)
    assert abs(D0 + D1 - lag) < 2.e-14 and 0 < max(D0, D1) <= D
    overlap = 1 - tv(forward, backward)
    assert float(overlap) >= 1 - math.sqrt(1 - math.exp(-min(D0, D1)))
    print("Local gates / positive paths", total, len(forward),
          "mean work ratio", claimed, "path overlap", overlap,
          "KL sum", round(lag, 10))


def two_cuts():
    # Exact positive transfer with non-constant Perron eigenvector.
    axes = np.array([[1, 2, 2], [2, 1, -2], [2, -2, 1]], dtype=object) * F(1, 3)
    assert np.array_equal(axes @ axes.T, np.eye(3, dtype=object))
    phi = axes[0]
    lam = (F(1), F(1, 2), F(1, 5))

    def transfer(t):
        return axes.T @ np.diag([v ** t for v in lam]) @ axes

    def K(t):
        return sum(v ** t for v in lam)

    def Q(t):
        return K(t) ** 2 - K(2 * t)

    assert transfer(1).min() > 0
    tests = 0
    for t, gap in product((1, 2, 3, 5, 8), (0, 1, 2, 5)):
        s = 2 * t + 2 * gap
        B, C = transfer(t), transfer(s - t)
        L = np.minimum(B, C)
        d = np.kron(B, B)
        D = d - d[:, [states.index(z[::-1]) for z in states]]
        E = np.kron(transfer(gap), transfer(gap))
        z = np.trace(abs(D) @ E @ abs(D) @ E)
        assert np.trace(D @ E @ D @ E) == 2 * Q(s)
        p = K(2 * s) / K(s) ** 2
        A = (1 + p) / 2 - z / (4 * K(s) ** 2)
        error = (p - A) / p
        assert 0 <= error <= (Q(2 * t) - Q(s)) / (2 * K(2 * s))
        if 8 * gap <= s:
            assert error <= F(4 * gap, s) * K(s // 2) ** 2 / K(2 * s)
        if gap == 0:
            assert p == A
        single = sum(C[i, j] * C[k, l] * min(B[i, j] * B[k, l], B[i, l] * B[k, j])
                     for i, j, k, l in product(range(3), repeat=4)) / K(s) ** 2
        assert A >= single >= (K(s) / (K(t) * K(s - t))) ** 2
        overlap = phi @ L @ phi
        assert overlap >= F(8, 9) / K(2 * t)
        assert single * K(s) ** 2 >= np.trace(L @ L @ L @ L) / 2 >= overlap ** 4 / 2
        assert single * K(s) ** 2 * K(2 * t) ** 4 >= F(8, 9) ** 4 / 2
        # The kernel square roots in (43)-(45) require a numerical check.
        T4 = np.sqrt(np.asarray(d * (d-D), dtype=float))
        gap_mat = np.asarray(E, dtype=float)
        H = np.trace(T4 @ gap_mat @ T4 @ gap_mat) / float(K(s)**2)
        ground = np.asarray(np.kron(phi, phi), dtype=float)
        G = float(ground @ T4 @ ground)
        assert G + 1.e-13 >= float(K(2*t) ** -2)
        assert H + 1.e-13 >= G ** 2 / float(K(s) ** 2)
        assert H <= float(A) + 1.e-13
        if gap == 0:
            assert abs(H - float(p)) < 1.e-13
        tests += 1
    print("Non-constant ground state, exact (35), (38), (39) and numerical (43)-(45)", tests)


if __name__ == "__main__":
    pinned()
    centres()
    geometry()
    exact_bands(2, 2, 0)
    exact_bands(2, 1, 1)
    exact_bands(3, 1, 0)
    asymmetric_bands(True)
    asymmetric_bands(False)
    local_bath()
    two_cuts()

