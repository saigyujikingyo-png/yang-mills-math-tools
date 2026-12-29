"""Independent finite checks for the mask and graph statements. No Wilson samples."""
from collections import Counter
from functools import reduce
from itertools import product, combinations
from math import gcd

import numpy as np

cases = Counter()
rng = np.random.default_rng(4281)


def bits(row, size):
    return [(row >> j) & 1 for j in range(size)]


def separates(rows, size):
    labels = [tuple(bits(r, size)) for r in rows]
    return len({(0,) * len(rows), *zip(*labels)}) == size + 1


def minimal_rows(size):
    # Each essential row strictly refines the partition including the zero column.
    for length in range(1, size + 1):
        for rows in combinations(range(1, 1 << size), length):
            if separates(rows, size) and not any(
                    separates(rows[:j] + rows[j+1:], size) for j in range(length)):
                yield rows


def generators(twice_spins):
    out = []
    for k, n in enumerate(twice_spins):
        m = np.arange(n + 1) - n/2
        up = np.diag(np.sqrt((n/2-m[:-1])*(n/2+m[:-1]+1)), -1)
        xyz = [(up+up.T)/2, (up-up.T)/2j, np.diag(m)]
        out.append([reduce(np.kron, (s if i == k else np.eye(t+1)
                                     for i, t in enumerate(twice_spins))) for s in xyz])
    return np.asarray(out)


def complements(twice_spins):
    # Diagonal action on the selected factors. The nullspace of the Casimir
    # is exactly the selected spin-zero subspace.
    gen = generators(twice_spins)
    rows = []
    for row in range(1 << len(gen)):
        axis = np.einsum("i,ijkl->jkl", bits(row, len(gen)), gen)
        casimir = sum(s @ s for s in axis).real
        w, q = np.linalg.eigh(casimir)
        assert np.all((abs(w) < 1e-9) | (w >= .75 - 1e-9))
        q = q[:, w > 1e-9]
        rows.append(q @ q.T)
    return rows


def check_rows():
    assert separates([3, 5, 6], 3)
    assert all(r.bit_count() == 2 for r in [3, 5, 6])  # never exactly one
    for size in range(1, 5):
        families = list(minimal_rows(size))
        for spins in product(range(1, 7), repeat=size):
            if size > 1 and sum(spins) > 4:
                continue
            p = complements(tuple(2*j for j in spins))
            for rows in families:
                gap = np.linalg.eigvalsh(sum(p[j] for j in rows))[0]
                assert gap > 1.e-6, (spins, rows, gap)
                cases["low-spin row families"] += 1
        for _ in range(4):
            spins = tuple(rng.integers(1, 4, size=size))
            p = complements(spins)
            weights = rng.integers(0, 8, size=len(p))
            weights[1::2] += 1
            weights = weights / sum(weights)
            rho = min(sum(w for j, w in enumerate(weights) if (j & z).bit_count() % 2)
                      for z in range(1, len(p)))
            assert rho > 0
            gap = np.linalg.eigvalsh(sum(w*a for w, a in zip(weights, p)))[0]
            assert gap + 1.e-9 >= 2*rho/3
            cases["parity projection"] += 1
        for w in product(range(-3, 4), repeat=size):
            if not any(w):
                continue
            # Multiplying by 8 forces a nontrivial common power of two.
            v = tuple(8*t for t in w)
            div = gcd(*v)
            div &= -div
            test = sum(((x // div) & 1) << i for i, x in enumerate(v))
            assert test
            for j in range(1, 1 << size):
                if (test & j).bit_count() % 2:
                    assert sum(x*b for x, b in zip(v, bits(j, size))) != 0
            cases["weight parity"] += 1


def acyclic(edges):
    sets = list(range(6))
    for x, y in edges:
        a, b = sets[x], sets[y]
        if a == b:
            return False
        sets = [a if c == b else c for c in sets]
    return True


def check_graphs():
    # Sources have split class 0, heads may have classes 0, 1, 2.
    pool = tuple(product((0, 3), range(6)))
    for n in range(1, 5):
        for graph in product(pool, repeat=n):
            incidence = [(1 << x) ^ (1 << y) for x, y in graph]
            span = {0}
            for r in incidence:
                span |= {s ^ r for s in span}
            assert acyclic(graph) == (len(span) == 2**n)
            cases["split incidence"] += 1
    # Check the cycle invariant on an alternating four-cycle, including a loop
    # at each original site. Repeat for a pair of parallel edges.
    for graph, signs in [([(0, 1), (3, 1), (3, 4), (0, 4)], [1, -1, 1, -1]),
                         ([(0, 1), (0, 1)], [1, -1]), ([(0, 0)], [1])]:
        for _ in range(10):
            g = [su2(rng.normal(size=3)) for e in graph]
            def trace(h):
                return np.trace(reduce(np.matmul, (a if s == 1 else a.conj().T
                                                   for a, s in zip(h, signs)))).real / 2
            for vertex in ([su2(rng.normal(size=3)) for i in range(6)],
                           [su2(rng.normal(size=3)) for i in range(2)]):
                if len(vertex) == 2:
                    vertex = [u for u in vertex for _ in range(3)]
                new = [vertex[x].conj().T @ a @ vertex[y] for a, (x, y) in zip(g, graph)]
                assert abs(trace(new) - trace(g)) < 1.e-12
                cases["cycle invariance"] += 1


def su2(v):
    t = np.linalg.norm(v)
    x, y, z = np.sinc(t/np.pi)*v
    return np.array([[np.cos(t)+1j*x, y+1j*z], [-y+1j*z, np.cos(t)-1j*x]])


def check_powers():
    for b in [1., 1.00001, 2., 7.01, 32., 4096., 1.e6]:
        n, r = int(np.ceil(b)), 1/np.sqrt(b)
        for theta in (.27*r, 1.75*r, np.pi-.2*r):
            h = su2(np.array([theta, 0., 0.]))
            def power(a):
                g = su2(r*a)
                return np.linalg.matrix_power(g @ h @ g.conj().T @ h.conj().T, n)
            cols = []
            for u in np.eye(3):
                d = 1.e-5
                actual = (power(d*u)-power(-d*u))/(2*d)
                t = su2(np.pi*u/2)
                exact = n*r*(t - h @ t @ h.conj().T)
                np.testing.assert_allclose(actual, exact, atol=1.e-6)
                cols.append([actual[0, 0].imag, actual[0, 1].real, actual[0, 1].imag])
            assert np.linalg.matrix_rank(cols, tol=1.e-6) == 2
            cases["power derivative rank"] += 1
            if b == 1.e6 and theta < 2*r:
                v = np.array([theta/r, 0., 0.])
                for a in rng.uniform(-.5, .5, size=(12, 3)):
                    assert np.linalg.norm(power(a) - su2(2*np.cross(a, v))) < .015
                    cases["scaled commutator"] += 1


def check_layers():
    for w in product(range(4), repeat=6):
        for low in (1, 2, 3):
            kept = sum(n for j in range(1, 4) if (n := sum(x >= j for x in w)) >= low)
            assert kept >= sum(w) - 3*low
            cases["layer cake"] += 1


if __name__ == '__main__':
    check_rows()
    check_graphs()
    check_powers()
    check_layers()
    print("OK", sum(cases.values()), dict(cases))
