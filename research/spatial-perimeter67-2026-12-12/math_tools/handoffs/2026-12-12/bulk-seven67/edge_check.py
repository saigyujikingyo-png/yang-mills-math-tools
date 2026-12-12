"""Exact four-dimensional incidence plus thermal and real quaternion checks."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import sqrt

import numpy as np

from active_check import close, pos, transfer


def cross_edges():
    size = 4
    edges = defaultdict(list)
    cross = defaultdict(list)

    def moved(x, i):
        return tuple((u + int(j == i)) % size for j, u in enumerate(x))

    for x in product(range(size), repeat=4):
        for i, j in combinations(range(4), 2):
            plaq = [(x, i), (moved(x, i), j), (moved(x, j), i), (x, j)]
            for f, h in combinations(plaq, 2):
                edges[f].append(h)
                edges[h].append(f)
                if (f[0][3]-h[0][3]) % 2:
                    cross[f].append(h)
                    cross[h].append(f)
    assert len(cross) == len(edges) == 4*size**4
    counter = Counter()
    w = (sqrt(13.) - 1)/2
    for f, links in edges.items():
        assert len(set(links)) == len(links) == 18
        time = f[1] == 3
        t = sum(int(h[1] == 3) for h in cross[f])
        s = len(cross[f]) - t
        assert (s, t) == ((6, 0) if time else (2, 2))
        close(s+t*w, (1+sqrt(13))*(w if time else 1))
        counter[(s,t)] += 1
    print("Wilson edges by spatial/temporal cross-group counts", sorted(counter.items()))


def group_order():
    config, mu, shifts, even, odd, p = transfer(8)
    root = np.sqrt(mu)
    n = len(mu)
    identity = np.eye(n)
    losses = []
    for j in range(8):
        given = np.delete(config, j, axis=1)
        incidence = np.all(given[:, None, :] == given[None, :, :], axis=2)
        proj = incidence * mu
        proj /= proj.sum(axis=1)[:, None]
        proj *= root[:, None]/root[None,:]
        losses.append(identity-proj)
    b = sum(losses)
    # Degree two for this Ising test.
    spec, vec = np.linalg.eigh(b)
    transform = (vec*(spec/(spec+2.))) @ vec.T
    pos(2*(identity-p)-transform)
    blocks = sum(x @ x for x in (sum(losses[::2]), sum(losses[1::2])))
    pos(b @ b + 2*b - blocks)
    # Check both projection-product bounds on arbitrary noncommuting data.
    rng = np.random.default_rng(904)
    for k in range(1, 25):
        total = np.zeros((18, 18))
        product_kernel = np.eye(18)
        for j in range(k):
            frame, _ = np.linalg.qr(rng.normal(size=(18, rng.integers(2, 17))))
            loss = frame @ frame.T
            total += loss
            product_kernel = (np.eye(18)-loss) @ product_kernel
        defect = np.eye(18) - product_kernel.T @ product_kernel
        pos(defect-2*total/(k*(k+1)))
        pos(4*total-defect)
    print("Exact one-edge spectral order / noncommuting sweeps", n, 24)


def product4(q):
    result = np.eye(2, dtype=complex)
    for j in range(4):
        result = result @ (q[j] if j < 2 else q[j].conj().T)
    return np.trace(result).real / 2


def mixed():
    pauli = 1j * np.array([[[0, 1], [1, 0]],
                           [[0, -1j], [1j, 0]],
                           [[1, 0], [0, -1]]], dtype=complex)
    basis = np.concatenate((np.eye(2)[None], pauli), axis=0)
    rng = np.random.default_rng(1584)
    worst, error = 0., 0.
    eps = .17
    for _ in range(16):
        raw = rng.normal(size=(4, 4))
        raw /= np.linalg.norm(raw, axis=1)[:, None]
        groups = np.einsum('ij,jkl->ikl', raw, basis)
        for p, q in combinations(range(4), 2):
            h = np.zeros((3, 3))
            for i, j in product(range(3), repeat=2):
                modified = groups.copy()
                modified[p] = pauli[i] @ groups[p]
                modified[q] = pauli[j] @ groups[q]
                h[i, j] = -product4(modified)
                val = 0.
                for a, b in product((-1., 1.), repeat=2):
                    modified[p] = (np.cos(eps)*np.eye(2) + a*np.sin(eps)*pauli[i]) @ groups[p]
                    modified[q] = (np.cos(eps)*np.eye(2) + b*np.sin(eps)*pauli[j]) @ groups[q]
                    val -= a*b*product4(modified)
                error = max(error, abs(val/(4*np.sin(eps)**2) - h[i, j]))
            worst = max(worst, np.linalg.norm(h, 2))
    assert worst < 1+1e-10
    assert error < 1e-10
    print("SU(2) mixed face Hessians / max norm / polarization error", 96, worst, error)


def run():
    cross_edges()
    group_order()
    mixed()


if __name__ == "__main__":
    run()
