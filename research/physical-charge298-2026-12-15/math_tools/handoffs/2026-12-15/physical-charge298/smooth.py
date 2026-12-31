"""Finite algebra checks for Sync320. No Wilson sampling or numerical fitting."""
from itertools import product
import numpy as np


rng = np.random.default_rng(320)
one, *pure = np.eye(4)
axes = np.eye(3)
signs = np.array([1., -1., -1., -1.])


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def left(x):
    a, b, c, d = x
    return np.array([[a, -b, -c, -d], [b, a, -d, c],
                     [c, d, a, -b], [d, -c, b, a]])


def word(*args):
    z = one
    for v in args:
        z = left(z) @ v
    return z


def bar(x):
    return signs*x


def rotate(x, y):
    return word(x, y, bar(x))


def adj(x):
    return np.array([rotate(x, a)[1:] for a in pure]).T


def check(x, y, tol=2e-12):
    error = np.max(np.abs(x-y))
    assert error < tol, error
    return error


def end(h, r):
    return word(*(word(x, y) for x, y in zip(h, r)), bar(word(*r)))


def raw_edges():
    # Time length 8, spatial periods 4. These are arbitrary test values.
    q, sites = 8, list(product(range(4), repeat=3))
    origin, other = (0, 0, 0), (2, 0, 0)
    chosen = [(0, 2, 0), (0, 0, 2), (2, 2, 0)]
    table = [origin, other, *chosen]
    U = {(t, x, i): unit(rng.normal(size=4)) for t in range(q)
         for x in sites for i in range(4)}
    frames = {(t, x): unit(rng.normal(size=4)) for t in range(q) for x in sites}

    def dest(t, x, i):
        y = tuple((s+int(i == j)) % 4 for j, s in enumerate(x, 1))
        return (t+int(i == 0)) % q, y

    for x in table:
        assert all(dest(0, x, i)[1] not in table for i in (1, 2, 3))

    def read(edges):
        def path(t, x):
            y, z = origin, one
            for i, length in enumerate(x, 1):
                for _ in range(length):
                    z = word(z, edges[t, y, i])
                    _, y = dest(t, y, i)
            return z

        def force(t, x):
            n = (t+1) % q
            staples = []
            for i in range(1, 4):
                _, y = dest(t, x, i)
                z = tuple((s-int(j == i)) % 4 for j, s in enumerate(x, 1))
                staples += [word(edges[t, x, i], edges[t, y, 0], bar(edges[n, x, i])),
                            word(bar(edges[t, z, i]), edges[t, z, 0], edges[n, z, i])]
            f = word(edges[t, x, 0], bar(np.mean(staples, axis=0)))
            return rotate(path(t, x), f)[1:]

        X = np.array([np.mean([force(t, x) for x in chosen], axis=0)
                      for t in range(q)])
        A = [path(t, other) for t in range(q)]
        r = [edges[t, origin, 0] for t in range(q)]
        s = [word(A[t], edges[t, other, 0], bar(A[(t+1) % q])) for t in range(q)]
        return unit(np.column_stack([np.ones(q), X])), r, s, A

    W = {(t, x, i): word(frames[t, x], v, bar(frames[dest(t, x, i)]))
         for (t, x, i), v in U.items()}
    h, r, s, A = read(U)
    k, v, w, _ = read(W)
    for a, b in [(r, v), (s, w)]:
        check(end(k, b), rotate(frames[0, origin], end(h, a)))
        for p in range(1, q):
            check(end(h, a), word(end(h[:p], a[:p]),
                                  rotate(word(*a[:p]), end(h[p:], a[p:]))))
    G = [adj(word(*s[:t], bar(word(*r[:t])))) for t in range(q)]
    for i in range(q):
        for j in range(i+1, q):
            rect = word(A[i], *(U[t, other, 0] for t in range(i, j)),
                        bar(A[j]), bar(word(*r[i:j])))
            check(np.trace(G[i].T @ G[j]), 4*rect[0]**2-1)
    print("S3 S17 R2   two frames, 14 cuts, 28 rectangles   OK")
    return h, r, s, G


def jacobian(h, r, s):
    p = v = one
    cols = []
    cov = np.zeros((6, 6))
    for a, b, c in zip(h, r, s):
        n = unit(a[1:])
        Q = np.vstack([adj(p), adj(v)])
        cov += (a[1:] @ a[1:])*Q @ (np.eye(3)-np.outer(n, n)) @ Q.T
        for e in axes:
            dh = np.r_[0., np.cross(e, a[1:])]
            cols.append(Q @ word(dh, bar(a))[1:])
        p, v = word(p, a, b), word(v, a, c)
    H = np.array(cols).T
    check(H @ H.T, cov)
    return H


def angles(h, r, s):
    H = jacobian(h, r, s)
    assert np.linalg.matrix_rank(H) == 6
    assert np.linalg.matrix_rank(jacobian(h, r, r)) == 3
    z, w = end(h, r), end(h, s)
    M = np.linalg.inv(H @ H.T + .25*np.eye(6))
    U = H.T @ M
    step, worst = 1e-5, 0.
    for i in range(H.shape[1]):
        t, l = divmod(i, 3)
        data = []
        for scale in (1, -1):
            f = h.copy()
            axis = np.cos(step/2)*one + scale*np.sin(step/2)*pure[l]
            f[t] = rotate(axis, f[t])
            col = np.r_[word(end(f, r), bar(z))[1:], word(end(f, s), bar(w))[1:]]
            D = jacobian(f, r, s)
            data.append((col, D, D.T @ np.linalg.inv(D @ D.T + .25*np.eye(6))))
        dF, dH, dU = [(a-b)/(2*step) for a, b in zip(*data)]
        formula = (np.eye(H.shape[1])-U @ H) @ dH.T @ M - U @ dH @ U
        worst = max(worst, check(dF, H[:, i], 2e-9), check(dU, formula, 2e-9))
    print(f"S6 S11      angular columns=24, ranks split/common=6/3, max error={worst:.2e}")


def divergence():
    # Every integrand has spherical degree <= 2 in each variable.
    omega = np.vstack([axes, -axes]).astype(int)
    T = rng.integers(-4, 5, (9, 3, 3))
    lhs = rhs = comm = 0
    for n in product(omega, repeat=3):
        n = np.array(n)
        U = np.einsum('ijk,jk->i', T, n)
        D = np.einsum('ijk,jlk->jli', T, np.cross(omega[:3], n[:, None, :]))
        D = D.reshape(9, 9)
        lhs += np.trace(D)**2
        rhs += np.trace(D @ D)
        for t in (0, 3, 6):
            for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                comm += U[t+i]*D[t+k, t+j]-U[t+j]*D[t+k, t+i]
    assert lhs == rhs + comm and comm != 0
    print(f"S9          exact spherical integral x216   {lhs} = {rhs} + ({comm})")


def pins():
    # S^3 angular integral, half-angle denominator stays stable near u=1.
    theta = (np.arange(32768)+.5)*np.pi/32768
    worst = 0.
    for u in (0., .5, .99, 1., 1.01, 2., 5.):
        square = (1-u)**2 + 4*u*np.sin(theta/2)**2
        val = np.mean(2*np.sin(theta)**2/square)
        worst = max(worst, check(val, 1/max(1., u)**2))
    print(f"S21         inverse-square radial integrals=7, max error={worst:.2e}")


def pair_law(G):
    # Signed axes integrate this second moment exactly; rotations are not commuted.
    A = np.eye(16)
    words = [(one, one)]
    for t, g in enumerate(G[:3]):
        q = .2 + .1*t
        L = sum(g[j, i]*np.kron(left(x), left(y))
                for i, x in enumerate(pure) for j, y in enumerate(pure))
        A = A @ ((1-q)*np.eye(16)+q/3*L)
        pairs = [(np.r_[np.sqrt(1-q), np.sqrt(q)*n],
                  np.r_[np.sqrt(1-q), np.sqrt(q)*(g @ n)]) for n in [*axes, *-axes]]
        words = [(word(x, z), word(y, w)) for x, y in words for z, w in pairs]
    check(A[:, 0], np.mean([np.kron(x, y) for x, y in words], axis=0))
    print("R9          signed-axis paths=216, ordered tensor mean   OK")


def martingale():
    # Two independent sequences of binary rotations. All arithmetic is dyadic.
    rotations = [adj(np.array(s)/2) for s in product((-1., 1.), repeat=4)]
    a, b = (np.array(rotations)[rng.integers(len(rotations), size=(4, 2))]
            for _ in range(2))
    c = np.array([2, -3, 4, 1])
    L = [None]*4+[np.zeros((3, 3))]
    for i in reversed(range(4)):
        L[i] = c[i]*np.eye(3)+b[i].mean(0) @ L[i+1] @ a[i].mean(0).T
    values, variances = [], [set() for _ in range(4)]
    for path in product(range(4), repeat=4):
        p = v = np.eye(3)
        total, approx = np.zeros((3, 3)), L[0].copy()
        for i, choice in enumerate(path):
            total += c[i]*v @ p.T
            future = np.array([v @ y @ L[i+1] @ (p @ x).T for x, y in product(a[i], b[i])])
            noise = future - future.mean(0)
            variances[i].add(np.sum(noise**2)/4)
            approx += noise[choice]
            p, v = p @ a[i, choice//2], v @ b[i, choice % 2]
        assert np.array_equal(total, approx)
        values.append(total)
    assert all(len(row) == 1 for row in variances)
    var = np.sum((np.array(values)-L[0])**2)/len(values)
    assert sum(next(iter(row)) for row in variances) == var and var > 0
    print(f"R5 R6       dyadic paths=256, exact variance sum={var}")


if __name__ == "__main__":
    h, r, s, G = raw_edges()
    angles(h, r, s)
    divergence()
    pins()
    pair_law(G)
    martingale()
