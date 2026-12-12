"""Check finite box currents in incidence and spectral coordinates independently."""
from itertools import product
import math
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad
from scipy.special import i0e


def cube(h):
    n = 2*h+1
    cells = list(product(range(-h, h+1), repeat=3))
    pos = {x: i for i, x in enumerate(cells)}
    starts, ends = [], []
    for i, x in enumerate(cells):
        for j in range(3):
            if x[j] < h:
                y = list(x)
                y[j] += 1
                starts.append(i)
                ends.append(pos[tuple(y)])
    ne = len(starts)
    incidence = coo_matrix((np.r_[np.ones(ne), -np.ones(ne)],
                            (starts+ends, list(range(ne))*2)),
                           shape=(len(cells), ne)).tocsr()
    return np.array(cells), np.asarray(starts), np.asarray(ends), incidence


def spectrum(h, raw):
    n = 2*h+1
    i, j = (np.arange(n)[:, None], np.arange(n)[None, :])
    f = np.cos((i+.5)*j*np.pi/n) * np.sqrt((2-(j == 0).astype(float))/n)
    assert np.allclose(f.T@f, np.eye(n), atol=4e-14)
    s = 4*np.sin(np.arange(n)*np.pi/(2*n))**2
    d = s[:, None, None]+s[None, :, None]+s[None, None, :]
    c = np.einsum('xi,yj,zk,xyz->ijk', f, f, f, raw.reshape(n, n, n), optimize=True)
    assert abs(c[0, 0, 0]) < 2e-13
    return np.sum(c.ravel()[1:]**2/d.ravel()[1:])


def path_check(cells, starts, ends, j, target):
    # Route a unit flow greedily through the acyclic directed network.
    root = np.flatnonzero((cells == 0).all(1))[0]
    outgoing = [[] for _ in cells]
    edge = []
    for k, (a, b) in enumerate(zip(starts, ends)):
        if j[k] < 0:
            a, b = b, a
        outgoing[a].append(k)
        edge.append((a, b))
    remaining = np.abs(j)
    ends_due = target.copy()
    counts = np.zeros(len(j))
    count = 0
    while True:
        x, path = root, []
        while ends_due[x] < 1e-13:
            k = max(outgoing[x], key=remaining.__getitem__)
            if remaining[k] < 1e-13:
                break
            path.append(k)
            x = edge[k][1]
        if ends_due[x] < 1e-13:
            break
        assert len({edge[k][0] for k in path}) == len(path)
        flow = min(ends_due[x], remaining[path].min())
        remaining[path] -= flow
        ends_due[x] -= flow
        counts[path] += flow
        count += 1
    assert np.linalg.norm(counts-np.abs(j)) < 1e-9
    assert np.linalg.norm(ends_due) < 1e-9
    return count


def replay():
    guess, _ = quad(lambda t: i0e(2*t)**3, 0, np.inf, epsabs=2e-12, epsrel=2e-12)
    assert abs(guess-0.252731009858663) < 1e-11
    data, npaths, errs = [], 0, []
    for h in range(1, 7):
        c, a, b, d = cube(h)
        zero = (c == 0).all(1).astype(float)
        target = (c[:, 0] == h).astype(float)/(2*h+1)**2
        lap = d@d.T
        gd = spsolve(lap+diags(6-lap.diagonal()), zero)
        results = []
        for z in (target, (c == [1, 0, 0]).all(1).astype(float)):
            rhs = zero-z
            y = np.r_[spsolve(lap[:-1, :-1], rhs[:-1]), 0.]
            j = d.T@y
            assert np.linalg.norm(d@j-rhs) < 5e-12
            errs.append(abs(j@j-spectrum(h, rhs)))
            results.append(j@j)
            if h <= 4:
                npaths += path_check(c, a, b, j, z)
        data.append((zero@gd, *results))
    assert max(errs) < 1e-12
    data = np.array(data)
    assert np.all(np.diff(data[:, 0]) > 0)
    assert np.all(np.diff(data[:, 2]) < 0)
    assert data[-1, 0] < guess < .253
    assert abs(data[-1, 1]-guess) < .025
    assert abs(data[-1, 2] - 1/3) < .0015
    print("Finite flow and Dirichlet tests", 2*len(data), npaths, max(errs))
    print("H=6", *data[-1])


if __name__ == "__main__":
    replay()
