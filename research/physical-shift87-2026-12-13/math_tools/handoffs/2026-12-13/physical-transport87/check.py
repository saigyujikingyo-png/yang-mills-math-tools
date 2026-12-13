#!/usr/bin/env python3
"""Finite identities for transport87. No inference of a continuum mass."""
from __future__ import annotations
import argparse
import hashlib
import math
import os
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from random import Random

for key in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"]:
    os.environ[key] = "1"
import numpy as np

base = Path(__file__).resolve().parent
rng = Random(8701)


def verify_sources(path):
    if not path:
        return
    root = Path(path)
    if (root / "YM").is_dir():
        root = root / "YM"
    manifest = set((root.parent / "SOURCES.sha256").read_text().splitlines())
    rows = (base / "sources.sha256").read_text().splitlines()
    assert len(rows) == 49 and len(set(rows)) == len(rows)
    for line in rows:
        digest, name = line.split("  ", 1)
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
        assert f"{digest}  YM/{name}" in manifest
    print(f"Lean sources: {len(rows)} SHA256 verified against files and upstream manifest")


def time_circle():
    count = 0
    for length, z in product((26, 32), (F(1, 5), F(2, 3), F(99, 100))):
        def c(t):
            t %= length
            return (z**t + z**(length-t))/(1 + z**length)
        orig = sum((-1)**t * c(t) for t in range(length))
        for j in range(1, 8):
            coef = [(-1)**u * F(math.comb(j, u), 2**j) for u in range(j+1)]
            corr = [sum(coef[u]*coef[v]*c(t+v-u)
                        for u, v in product(range(j+1), repeat=2))
                    for t in range(length)]
            assert orig == sum((-1)**t * corr[t] for t in range(length))
            tail = sum(map(abs, corr[2+j:length-2-j+1]))
            assert tail <= F(2, 4**j)
            assert sum(min(t, length-t)*abs(y) for t, y in enumerate(corr)) <= 400
            if j == 1:
                for q in range(1, 9):
                    fq = sum((-1)**t * F(q-abs(t), q)*corr[t % length]
                             for t in range(-q+1, q))
                    assert abs(fq-orig) <= F(400, q)
            count += 1
    print(f"Finite thermal circle: {count} exact two-sided tails and alternating sums")


def angular():
    checks = 0
    for q in (2, 3, 5, 7, 11):
        for mask in range(1, 1 << q):
            vals = {u for u in range(q) if mask & (1 << u)}
            sums = vals
            for k in range(2, q+1):
                sums = {(u+v) % q for u in vals for v in sums}
                assert len(sums) >= min(q, k*len(vals)-k+1)
                checks += 1
    def cheby(n, x):
        a, b = 1.0, x
        for j in range(n):
            a, b = b, 2*x*b-a
        return a
    m, s = 7, 0.82
    sec = 1/math.cos(s/4)
    peak = cheby(2*m, sec)
    assert abs(peak-math.cosh(2*m*math.acosh(sec))) < 1e-10
    for j in range(2049):
        p = math.pi*j/2048
        val = cheby(2*m, math.cos(p/2)*sec)
        assert abs(val-cheby(m, (1+math.cos(p))*sec**2-1)) < 1e-10
        if p >= s/2:
            assert abs(val) <= 1+1e-10
    for w, delta in product((1, 2, 4, 16), (0.001, 0.05, 0.2, 0.5, 0.95)):
        k = math.ceil(5*w*w/delta)
        sigma = math.asinh(math.tan(math.pi/(2*k)))
        r = math.exp(math.log1p(-delta)/k)*math.cosh(w*sigma)**2
        assert 1-r > delta**2/(16*w*w)
        assert 2*math.atanh(math.sqrt(1-r))/w > delta/(2*w*w)
    print(f"Circle sums: {checks} prime-grid bounds, Remez extremal peak {peak:.9f}, 20 mass bounds")


def sym(mat):
    return (mat + mat.T)/2


def psd(mat, tol=4e-11):
    assert np.max(np.abs(mat-mat.T)) <= tol
    val = float(np.linalg.eigvalsh(sym(mat))[0])
    assert val >= -tol, val


def finite_wilson():
    # A single spatial link species on a 1^3 x 6 abelian Wilson circle.
    # Each of its temporal plaquettes is a nearest-neighbour Ising bond.
    n = 6
    spins = list(product((-1, 1), repeat=n))
    size = len(spins)
    index = {s: j for j, s in enumerate(spins)}
    mass = np.array([2**sum(x[i] == x[(i+1) % n] for i in range(n))
                     for x in spins], dtype=float)
    mass /= mass.sum()
    root = np.sqrt(mass)
    ident = np.eye(size)
    cache = {}
    def project(frozen):
        frozen = tuple(sorted(frozen))
        if frozen not in cache:
            groups = defaultdict(list)
            for j, x in enumerate(spins):
                groups[tuple(x[i] for i in frozen)].append(j)
            out = np.zeros_like(ident)
            for group in groups.values():
                tmp = root[group]
                out[np.ix_(group, group)] = np.outer(tmp, tmp)/(tmp @ tmp)
            assert np.max(np.abs(out @ out-out)) < 1e-12
            cache[frozen] = out
        return cache[frozen]
    positions = set(range(n))
    def keep_out(side):
        return project(positions - set(side))
    tau = ident[[index[x[1:] + x[:1]] for x in spins]]
    alt = sum((-1)**j * np.linalg.matrix_power(tau, j) for j in range(n))
    assert np.max(np.abs(alt @ alt-n*alt)) < 1e-12
    layouts = Counter()
    for perm in permutations(range(n)):
        chosen = tuple(i for i in range(n)
                       if perm[i] < min(perm[i-1], perm[(i+1) % n]))
        layouts[chosen] += 1
    probs = {layout: F(a, math.factorial(n)) for layout, a in layouts.items()}
    for i, j in product(range(n), repeat=2):
        dist = min((i-j) % n, (j-i) % n)
        joint = sum(p for layout, p in probs.items() if i in layout and j in layout)
        assert joint == {0: F(1, 3), 1: 0, 2: F(2, 15), 3: F(1, 9)}[dist]
    q = [ident-keep_out((i,)) for i in range(n)]
    h = sum(q)
    update = np.zeros_like(ident)
    moment = np.zeros_like(ident)
    for layout, prob in probs.items():
        pi = keep_out(layout)
        hi = sum(q[i] for i in layout)
        assert np.max(np.abs(pi @ hi)) < 1e-12
        ordered = ident
        for i in layout:
            ordered = ordered @ (ident-q[i])
        assert np.max(np.abs(pi-ordered)) < 1e-12
        update += float(prob)*pi
        moment += float(prob)*(hi @ hi)
    psd(update)
    psd(ident-update)
    assert np.max(np.abs(tau @ update-update @ tau)) < 1e-12
    assert np.max(np.abs(alt @ h @ alt/n-alt.T @ q[0] @ alt)) < 1e-12
    # One-dimensional version of c_w, priority radius one.
    c = 3+5-2
    psd(h @ h+c*h-9*moment)
    psd(np.block([[ident-update, h], [h, h @ h + c*h]]))
    _, vecs = np.linalg.eigh(alt/n)
    anti = vecs[:, -round(np.trace(alt/n)):]
    gamma = np.linalg.eigvalsh(sym(anti.T @ h @ anti))[0]
    delta = np.linalg.eigvalsh(sym(anti.T @ (ident-update) @ anti))[0]
    assert delta >= gamma/(gamma+c)-1e-11 and gamma > 0
    print(f"Finite Wilson 1^3 x 6: {len(layouts)} priority layouts, odd dimension {anti.shape[1]}, "
          f"gamma {gamma:.9f}, delta {delta:.9f}, dual bound {gamma/(gamma+c):.9f}")
    # Exact wall at even sites. The odd sites are conditionally independent.
    wall = {0, 2, 4}
    ewall = project(wall)
    resid = sum(q[i] for i in positions-wall)
    psd(resid-(ident-ewall))
    combined = np.zeros_like(ident)
    for z in wall:
        # One odd site to its right and the two adjacent sites of the even pin.
        large = {(z-1) % n, z, (z+1) % n}
        r = keep_out(large)
        t = keep_out({(z+1) % n})
        coarse = ewall-project(wall-{z})
        assert np.max(np.abs(r @ coarse)) < 1e-12
        psd((ident-r)-(ident-t)-coarse)
        combined += (ident-r)-coarse
    psd(combined-(ident-ewall))
    # Show one small exact semidefinite dual on two equally weighted states.
    mat = np.array([[1., -1.], [-1., 1.]])/4
    dual = np.diag([0.5, 0.5])
    psd(dual-mat)
    assert np.array([1, -1]) @ mat @ np.array([1, -1]) == np.trace(dual)
    print("K5 and K7: all-vector conditional PSD comparisons hold in the ring example")


# Multiplication of permutations in S4, and rational unit quaternions in SU(2).
allperm = list(permutations(range(4)))
unit = allperm[0]


def parity(g):
    return sum(g[i] > g[j] for i, j in permutations(range(4), 2) if i < j) % 2


even = [g for g in allperm if parity(g) == 0]


def mul(*args):
    out = unit
    for g in args:
        out = tuple(out[j] for j in g)
    return out


def inv(g):
    return tuple(g.index(i) for i in range(4))


def transport(x, y, h):
    return mul(inv(x), h, y)


def flip(g, h):
    return mul(g, inv(h), g)


def quat(q, q2):
    a, b, c, d = q
    u, v, w, z = q2
    return (a*u-b*v-c*w-d*z, a*v+b*u+c*z-d*w,
            a*w-b*z+c*u+d*v, a*z+b*w-c*v+d*u)


def qprod(qs):
    x = (F(1), F(0), F(0), F(0))
    for y in qs:
        x = quat(x, y)
    return x


def along(t, axis):
    out = [(1-t*t)/(1+t*t), F(0), F(0), F(0)]
    out[axis] = 2*t/(1+t*t)
    return tuple(out)


def d2(q, qp):
    return sum((a-b)**2 for a, b in zip(q, qp))


def finite_kernel():
    checks = 0
    for x in allperm:
        for y in allperm:
            if parity(x) != parity(y):
                continue
            for gx in even:
                gy = transport(x, y, gx)
                assert gy in even
                for h in even:
                    assert transport(x, y, flip(gx, h)) == flip(gy, transport(x, y, h))
                    assert transport(inv(x), inv(y), transport(x, y, h)) == h
                    checks += 1
    # Arbitrary new edge formula, without a match at either endpoint.
    for trial in range(900):
        x, k, gx, gy = rng.choice(allperm), rng.choice(even), rng.choice(even), rng.choice(even)
        y = mul(k, x)
        v = mul(gx, y, inv(gy))
        vp = mul(inv(gx), x, gy)
        assert mul(gx, vp, inv(gy)) == x and mul(inv(gx), v, gy) == y
        for h in even:
            assert transport(v, vp, h) == flip(gy, transport(x, y, flip(gx, h)))
    # Product embedding SU(2) tensor permutation representation, with kernel A4.
    # On a mixed face its finite permutation holonomies are all the identity.
    ratios = []
    for n, r, trial in product((150, 300, 600), (1, 2), range(36)):
        t = F(1, n)
        eta = 2*t
        x = [rng.choice(allperm) for j in range(3)]
        x.append(inv(mul(*x)))
        gx = [rng.choice(even) for _ in range(4)]
        hy = [g if j <= r else rng.choice(even) for j, g in enumerate(gx)]
        y = [mul(inv(hy[i]), x[i], hy[(i+1) % 4]) for i in range(4)]
        assert mul(*x) == mul(*y) == unit
        yp = [mul(gx[i], y[i], inv(gx[(i+1) % 4])) for i in range(4)]
        assert yp[:r] == x[:r]
        assert mul(*(x[:r]+yp[r:])) == mul(*(yp[:r]+x[r:])) == unit
        q = [along(F(rng.randrange(-2, 3) if trial else 0, 5), rng.randint(1, 3))
             for i in range(4)]
        qp = [quat(u, along(t, rng.randint(1, 3) if trial else 1)) for u in q]
        assert all(d2(u, v) <= eta**2 for u, v in zip(q, qp))
        a, b = qprod(q[:r]), qprod(q[r:])
        aa, bb = qprod(qp[:r]), qprod(qp[r:])
        assert d2(a, aa) <= 4*eta**2
        assert d2(b, bb) <= 36*eta**2
        assert d2(quat(a, b), quat(aa, bb)) <= 16*eta**2
        diff = abs(quat(a, b)[0]+quat(aa, bb)[0]-quat(a, bb)[0]-quat(aa, b)[0])
        assert diff <= 12*eta**2
        if not trial and r == 1:
            ratios.append(float(diff/eta**2))
    assert all(2.99 < val < 3.01 for val in ratios)
    print(f"A4 normal in S4: {checks} exact affine identities, 900 unmatched edges, "
          f"216 mixed SU(2) faces, quadratic ratios {','.join(f'{x:.6f}' for x in ratios)}")


def exterior_shell():
    # One-sided caps in a small repair box never disconnect the frozen surface.
    grid = list(product(range(4), repeat=4))
    boundary = {x for x in grid if any(v in (0, 3) for v in x)}
    adjacency = {}
    for x in boundary:
        cand = {x[:i]+(x[i]+sign,)+x[i+1:] for i, sign in product(range(4), (1, -1))}
        adjacency[x] = cand & boundary
    def cap(v, point):
        return (point < 0 and v <= -point-1) or (point > 0 and v >= 4-point)
    count = 0
    for caps in product((-2, -1, 0, 1, 2), repeat=4):
        ext = {x for x in boundary if any(cap(v, c) for v, c in zip(x, caps))}
        if not ext:
            continue
        seen = set()
        stack = [next(iter(ext))]
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v)
            stack.extend((adjacency[v] & ext)-seen)
        assert ext == seen
        count += 1
    print(f"K4: frozen intersection connected for all {count} nonempty cap choices")


def shift(point, step, size):
    axis, sign = step
    return point[:axis]+((point[axis]+sign) % size,)+point[axis+1:]


def path_boundary(start, word, size):
    point = start
    edges = Counter()
    for axis, sign in word:
        nxt = shift(point, (axis, sign), size)
        edges[point if sign == 1 else nxt, axis] += sign
        point = nxt
    return point, edges


def rounded_y(k, n, m):
    angle = 2*math.pi*(k+0.5)/(n*m)
    return (math.floor(n*(0.5+0.1*math.cos(angle))),
            math.floor(n*(0.5+0.1*math.sin(angle))))


def helix_path(n, m):
    start = (0,)+rounded_y(0, n, m)
    word = []
    for k in range(n*m):
        prev = rounded_y(k, n, m)
        nxt = rounded_y((k+1) % (n*m), n, m)
        word.append((0, 1))
        for j in (0, 1):
            diff = nxt[j]-prev[j]
            word.extend([(j+1, 1 if diff > 0 else -1)]*abs(diff))
    return start, word


def helix_filling(n, m):
    # An explicit two-chain by sorting oriented lattice steps.
    start, word = helix_path(n, m)
    end, target = path_boundary(start, word, n)
    assert end == start
    assert [sum(s for j, s in word if i == j) for i in range(3)] == [n*m, 0, 0]
    cells = Counter()
    cur = start
    # Insertion sort. The common two-step endpoints do not change.
    for p in range(len(word)):
        cur = shift(cur, word[p], n)
        j = p
        local_end = cur
        while j and word[j-1][0] > word[j][0]:
            a, b = word[j-1:j+1]
            back_a = (a[0], -a[1])
            back_b = (b[0], -b[1])
            corner = shift(shift(local_end, back_b, n), back_a, n)
            origin = corner
            if a[1] < 0:
                origin = shift(origin, a, n)
            if b[1] < 0:
                origin = shift(origin, b, n)
            cells[origin, a[0], b[0]] += a[1]*b[1]
            local_end = shift(corner, b, n)
            word[j-1], word[j] = b, a
            j -= 1
    assert all(word[j-1][0] <= word[j][0] for j in range(1, len(word)))
    _, rest = path_boundary(start, word, n)
    assert all(x % m == 0 for x in rest.values())
    actual = Counter()
    for (corner, a, b), mult in cells.items():
        _, bd = path_boundary(corner, [(a, 1), (b, 1), (a, -1), (b, -1)], n)
        for edge, sign in bd.items():
            actual[edge] += sign*mult
    assert all((target[e]-actual[e]) % m == 0 for e in target.keys() | actual.keys())
    return sum(x % m != 0 for x in cells.values())


def topology():
    a, b, c, d = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [1, 1, 1, 0], [0, 0, 0, 1]])
    assert abs(round(np.linalg.det(np.stack([a, b, c, d])))) == 3
    rotate = lambda u: u[[2, 0, 1, 3]]
    for u, v in [(a, b), (b, -a-b), (c, c), (d, d)]:
        assert np.array_equal(rotate(u), v)
    for j in (2, 3):
        states = list(range(1, j*j, j))
        if j == 2:
            assert all((-h) % 4 != h and (-h) % 2 == 1 for h in states)
        else:
            for u, v in product(states, repeat=2):
                image = (v, (-u-v) % 9)
                assert image != (u, v) and image[1] % 3 == 1
    table = []
    for m in (2, 3, 5, 7):
        assert not any((m*h) % (m*m) == 0 for h in range(1, m*m, m))
        boxes = helix_filling(48, m)
        n = 8192
        half = n//4096
        closest = n
        for k in range(n):
            layers = [rounded_y(k+j*n, n, m) for j in range(m)]
            centers = [(round(n*(0.5+0.1*math.cos(2*math.pi*(k+j*n)/(n*m)))),
                        round(n*(0.5+0.1*math.sin(2*math.pi*(k+j*n)/(n*m)))))
                       for j in range(m)]
            for j, center in enumerate(centers):
                # The oriented x-edge crossing integer slice k started half a step earlier.
                prev = rounded_y((k+j*n-1) % (n*m), n, m)
                assert max(abs(y+0.5-x) for x, y in zip(center, prev)) < half
                assert max(abs(u-v) for u, v in zip(prev, layers[j])) <= 1
                for h in range(j):
                    gap = max(abs(x-y) for x, y in zip(center, centers[h]))
                    closest = min(closest, gap)
        assert closest > 100*half
        table.append((m, boxes, closest))
    print("Center twisting: determinant 3, no fixed lifts. Helix (order, filling faces, separation)", table)


def winding():
    n = 12
    seed = np.random.default_rng(87)
    gauge = seed.integers(0, 2, size=(n,)*4, dtype=np.uint8)
    pure = np.stack([gauge ^ np.roll(gauge, -1, axis=i) for i in range(4)])
    def curvature(x):
        return np.stack([x[i] ^ np.roll(x[j], -1, axis=i) ^
                         np.roll(x[i], -1, axis=j) ^ x[j]
                         for i in range(4) for j in range(i+1, 4)])
    def periods(x):
        assert not curvature(x).any()
        values = []
        for i in range(4):
            arr = np.bitwise_xor.reduce(x[i], axis=i)
            assert arr.min() == arr.max()
            values.append(int(arr.flat[0]))
        return tuple(values)
    assert periods(pure) == (0, 0, 0, 0)
    seam = np.zeros_like(pure)
    seam[0, n-1] = 1
    assert periods(seam) == (1, 0, 0, 0)
    defects = np.zeros_like(pure)
    for edge in ((2, 2, 2, 2, 2), (3, 8, 8, 8, 8)):
        defects[edge] = 1
    field = pure ^ seam ^ defects
    assert curvature(field).sum() == 12
    assert periods(field ^ defects) == (1, 0, 0, 0)
    # A local change to the chosen one-cochain correction by a coboundary.
    site = np.zeros_like(gauge)
    site[2, 3, 2, 2] = 1
    alt = defects ^ np.stack([site ^ np.roll(site, -1, axis=i) for i in range(4)])
    assert np.array_equal(curvature(defects), curvature(alt))
    for axis in range(4):
        assert periods(np.roll(field ^ alt, 3, axis=axis+1)) == (1, 0, 0, 0)
    assert periods(field ^ alt ^ seam) == (0, 0, 0, 0)
    print("Z2 cochains on 12^4: two local syndromes, alternate correction, translations and seam")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-root", help="Read-only upstream tree containing YM and SOURCES.sha256")
    params = ap.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to keep the assertions enabled.")
    verify_sources(params.source_root)
    time_circle()
    angular()
    finite_wilson()
    finite_kernel()
    exterior_shell()
    topology()
    winding()
    import checks_extra, checks_bridge
    checks_extra.main()
    checks_bridge.main()
    print("PASS. These checks establish no positive continuum gap or uniform bridge bound.")


if __name__ == "__main__":
    main()

