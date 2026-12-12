"""Finite cochain and entropy determinant checks for the 68th handoff."""
from itertools import product, combinations
from math import pi
import numpy as np


def shifted(x, j, step=1, period=None):
    y = list(x)
    y[j] += step
    if period is not None:
        y[j] %= period
    return tuple(y)


def face(x, i, j, period=None):
    return (((x, i), 1), ((shifted(x, i, period=period), j), 1),
            ((shifted(x, j, period=period), i), -1), ((x, j), -1))


def operators(points, edges, period=None):
    edge_number = {e: i for i, e in enumerate(edges)}
    vertex_number = {x: i for i, x in enumerate(points)}
    grad = np.zeros((len(edges), len(points)))
    rows = []
    for k, (x, i) in enumerate(edges):
        grad[k, vertex_number[x]] = -1
        grad[k, vertex_number[shifted(x, i, period=period)]] = 1
    for x in points:
        for i, j in combinations(range(4), 2):
            if not period and (x[i] == 3 or x[j] == 3):
                continue
            row = np.zeros(len(edges))
            for e, s in face(x, i, j, period):
                if e in edge_number:
                    row[edge_number[e]] += s
            if row.any():
                rows.append(row)
    return grad, np.asarray(rows), edge_number


def torus_checks():
    n = 3
    pts = list(product(range(n), repeat=4))
    edges = [(x, j) for x in pts for j in range(4)]
    d0, d1, _ = operators(pts, edges, n)
    curl = d1.T @ d1
    scalar = d0.T @ d0
    green = np.linalg.pinv(scalar, hermitian=True)
    assert not np.any(d1 @ d0)
    assert not np.any(curl + d0 @ d0.T - np.kron(scalar, np.eye(4)))
    p = d0 @ green @ d0.T
    harmonic = np.kron(np.ones_like(scalar) / n ** 4, np.eye(4))
    assert np.max(np.abs(p + harmonic + np.kron(green, np.eye(4)) @ curl -
                         np.eye(len(edges)))) < 2e-13
    path = np.zeros(len(edges))
    path[0] = 1
    current = d0.T @ path
    resistance = current @ green @ current
    assert abs(path @ p @ path - resistance) < 1e-12
    assert abs(resistance - (1 - n ** -4) / 4) < 1e-12
    axial = np.arange(0, len(edges), 4)
    lap3 = curl[np.ix_(axial, axial)]
    assert np.all(lap3.diagonal() == 6)
    assert np.max(np.abs(lap3.sum(axis=0))) == 0
    for a, b in zip(*np.nonzero(lap3)):
        assert pts[a][0] == pts[b][0]
    lam = np.linalg.eigvalsh(lap3)
    for t in (0.25, 1., 15.):
        lhs = np.mean(np.where(lam > 1e-9, -np.expm1(-t * lam / 6) /
                               np.maximum(lam, 1e-14), t / 6))
        rhs = np.mean([(-np.expm1(-t * z / 6) / z if z else t / 6)
                       for q in product(range(n), repeat=3)
                       for z in [4 * sum(np.sin(pi * x / n)**2 for x in q)]])
        assert abs(lhs - rhs) < 1e-13
    print("cochains", len(edges), "R4 torus", f"{resistance:.12f}")


def dirichlet_checks():
    pts = list(product(range(4), repeat=4))
    interior = set(product((1, 2), repeat=4))
    edges = [(x, j) for x in pts for j in range(4)
             if x[j] < 3 and (x in interior or shifted(x, j) in interior)]
    d0, d1, idx = operators(pts, edges)
    tree = set()
    roots = []
    def path(x):
        out = []
        while any(v == 2 for v in x[1:]):
            j = next(j for j in (1, 2, 3) if x[j] == 2)
            x = shifted(x, j, -1)
            out.append((x, j))
        return out[::-1]
    for x in interior:
        p = path(x)
        if p:
            tree.add(p[-1])
        else:
            roots.append(x)
            tree.add((shifted(x, 1, -1), 1))
    keep = [e for e in edges if e not in tree]
    assert len(tree) == len(interior)
    cc = d1[:, [idx[e] for e in keep]]
    h = cc.T @ cc
    assert np.linalg.eigvalsh(h).min() > 1e-4
    obs = [e for e in keep if e[1] and e[0] in interior and
           shifted(*e) in interior]
    take = [keep.index(e) for e in obs]
    sigma = np.linalg.inv(h)[np.ix_(take, take)]
    cur = np.zeros((len(edges), len(obs)))
    for k, e in enumerate(obs):
        x, j = e
        for v in path(x) + [e]:
            cur[idx[v], k] += 1
        for v in path(shifted(x, j)):
            cur[idx[v], k] -= 1
    assert not np.any(cur.T @ d0)
    inner = [e for e in edges if e[0] in interior and shifted(*e) in interior]
    rows = [idx[e] for e in inner]
    chord = cur[rows]
    scalar = np.eye(len(inner)) * 8
    for i, (x, s) in enumerate(inner):
        for j, (y, t) in enumerate(inner):
            if s == t and sum(abs(a-b) for a,b in zip(x,y)) == 1:
                scalar[i,j] = -1
    low = chord.T @ np.linalg.solve(scalar, chord)
    n = 5
    freq = np.array(list(product(range(n), repeat=4)))
    lap = (4 * np.sin(pi * freq / n)**2).sum(axis=1)
    lap[0] = np.inf
    g = np.fft.ifftn((1/lap).reshape((n,)*4)).real
    large = np.zeros_like(scalar)
    for i, (x, s) in enumerate(inner):
        for j, (y, t) in enumerate(inner):
            if s == t:
                large[i,j] = g[tuple(a-b for a,b in zip(x,y))]
    upper = chord.T @ large @ chord
    for a,b in ((sigma, low), (upper, sigma)):
        assert np.linalg.eigvalsh(a-b).min() > -1e-12
    loggap = np.linalg.slogdet(upper)[1]-np.linalg.slogdet(sigma)[1]
    assert 0 <= loggap <= 16 * np.trace(large-np.linalg.inv(scalar)) + 1e-12
    print("forest", len(tree), "H", len(h), "cotree", len(obs),
          "finite log gap", f"{loggap:.7f}")


def fourier_checks():
    q = np.arange(1, 33) * np.pi / 33
    p = np.array(list(product(q,repeat=3)))
    lam = np.sum(4*np.sin(p/2)**2,axis=1)
    omega = np.arccosh(1+lam/2)
    for k in (1,2,4):
        j2 = (np.sin(p[:,0]/2)**200 * 4 *
              (np.sin(p[:,0]/2)**2 + np.sin(p[:,1]/2)**2))
        c = np.mean(j2 * np.exp(-k*omega) / (2*np.sinh(omega)))
        assert c > 1e-9
    for t in ([0,1], [0,2,4], [0,1,4,5]):
        n = np.asarray(t)
        distance = np.abs(n[:,None]-n[None,:])
        for w in omega[::311]:
            m = np.exp(-w*distance)/(2*np.sinh(w))
            exact = np.prod(-np.expm1(-2*w*np.diff(n))) / (2*np.sinh(w))**len(n)
            assert abs(np.linalg.det(m)/exact - 1) < 3e-13
    p = np.linspace(1e-6, 32, 200001)
    trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    radial = trapz(-p*p*np.log(-np.expm1(-2*p)), p)/(2*pi*pi)
    assert abs(radial-pi*pi/720) < 1e-12
    print("time determinant", len(omega[::311])*3, "radial", f"{radial:.12f}")


def run():
    torus_checks()
    dirichlet_checks()
    fourier_checks()


if __name__ == "__main__":
    run()
