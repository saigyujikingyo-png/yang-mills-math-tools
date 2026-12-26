"""Reproducible checks of NT. No sampling from a Wilson chain."""
from itertools import combinations, permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe)\b", src)
    env = {**os.environ, "LEAN_PATH": os.pathsep.join(map(str, libs))}
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)], env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Twins212\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results += [(name, "") for name in re.findall(
        r"'Twins212\.(\w+)' does not depend on any axioms", proc.stdout)]
    declared = re.findall(r"^theorem\s+(\w+)", src, re.MULTILINE)
    printed = re.findall(r"^#print axioms\s+(\w+)", src, re.MULTILINE)
    assert len(declared) == len(set(declared)) == 54
    assert sorted(declared) == sorted(printed) == sorted(name for name, _ in results)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for _, ax in results)


def close(a, b, tol=3.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def half_circle():
    # Binary nearest-neighbour x-circle, two arms from base 0 to base 2.
    # Weights include the two endpoint halves of the site potential.
    W = list(product(range(2), repeat=2))
    R = np.eye(16).reshape(16, 4, 2, 2).swapaxes(-1, -2).reshape(16, 16)
    length = 3
    S = np.zeros_like(R)
    E = np.diag([float((i//2) % 2 == i//8 and i % 2 == 1) for i in range(16)])
    sl = [slice(4*i, 4*i+4) for i in range(4)]

    def strip(x, y):
        u, v = W[x]
        r, t = W[y]
        base = 2.**((u == r)+(v == t))
        return base, np.array([[3.**(a == b)*2.**((a == u)+(a == v)+(b == r)+(b == t))
                                for b in range(2)] for a in range(2)])

    for i, j in product(range(4), repeat=2):
        base, M = strip(i, j)
        S[sl[i], sl[j]] = base*np.kron(M, M)
    close(S, S.T)
    close(S@R, R@S)
    B = np.linalg.matrix_power(S, length)
    F = S@E@S@S
    Z = np.sum(B*B)
    h = (B@R)/B
    close(np.sum(B**2*h**2)/Z, 1)
    theta = np.sum(B**2*h)/Z
    assert 0 < theta <= 1
    p = np.sum(F*B)/Z
    tp = np.sum(F*(B@R))/Z
    assert tp**2 <= p
    close(tp, np.sum((F@R)*B)/Z)

    # Retain W explicitly, replace *only* the weight of the two internal
    # histories by their crossed weight, including an event on that pair.
    direct = np.zeros_like(R)
    switched = np.zeros_like(R)
    switch_F = np.zeros_like(R)
    second = 0.
    for w in product(range(4), repeat=length+1):
        i0, j0 = w[0], w[-1]
        M = np.eye(2)
        A = np.eye(4)
        z = 1.
        for k, (i, j) in enumerate(zip(w, w[1:])):
            b, m = strip(i, j)
            M = M@m
            z *= b
            A = A@np.kron(m, m)
            if k == 0:
                A = A@E[sl[j], sl[j]]
        d = z*np.kron(M, M)
        c = d@R[:4, :4]
        ix = sl[i0], sl[j0]
        direct[ix] += d
        switched[ix] += c
        switch_F[ix] += z*A@R[:4, :4]
        second += np.sum(c*c/d*B[ix])/Z
    close(direct, B)
    close(switched, B@R)
    close(switch_F, F@R)
    assert second > 1.00001
    print("half-circle W", 4**(length+1), "theta p twist(F) E[L^2]",
          *(f"{x:.12g}" for x in (theta, p, tp, second)))


def qmul(a, b):
    a, b = np.broadcast_arrays(a, b)
    r = a[..., 0]*b[..., 0]-np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    v = (a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]
         + np.cross(a[..., 1:], b[..., 1:]))
    return np.concatenate([r[..., None], v], axis=-1)


def inv(a):
    return np.asarray(a)*np.array([1, -1, -1, -1])


def unit(a):
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def shift(v, axis, n):
    return tuple(x+(n if j == axis else 0) for j, x in enumerate(v))


def rod(axis, d, s):
    v = (3, 0, 0, 4)
    w = shift(v, axis, d)

    def ear(x, sign):
        return [x, shift(x, 0, 1), shift(shift(x, 0, 1), 3, sign), shift(x, 3, sign)]

    line = [shift(v, axis, j) for j in range(d+1)]
    a = [shift(x, 3, s) for x in line]
    b = [shift(x, 3, -s) for x in line]
    return [line, [v]+a+[w], ear(v, s)[:-1]+a+[w],
            [v]+b+[w], [v]+b[:-1]+ear(w, -s)[::-1]]


def simple_cycle(p, q):
    while p[1] == q[1]:
        p, q = p[1:], q[1:]
    while p[-2] == q[-2]:
        p, q = p[:-1], q[:-1]
    cycle = p+q[-2::-1]
    assert cycle[0] == cycle[-1] and len(set(cycle)) == len(cycle)-1
    return cycle


def oriented_edges(p):
    return list(zip(p, p[1:]))


def key(a, b):
    assert sum(abs(i-j) for i, j in zip(a, b)) == 1
    return (a, b) if a < b else (b, a)


def paths():
    rng = np.random.default_rng(212031)
    n = 0
    err = 0.
    unit_loops = set()
    for axis, s, d in product((1, 2), (-1, 1), (1, 2, 7, 43)):
        P = rod(axis, d, s)
        edges = [{key(*k) for k in oriented_edges(p)} for p in P]
        for i in range(5):
            assert len(edges[i]-set().union(*(edges[j] for j in range(5) if j != i))) >= 1
        loops = {ij: simple_cycle(P[ij[0]], P[ij[1]]) for ij in combinations(range(5), 2)}
        assert len(loops[1, 2]) == len(loops[3, 4]) == 5
        if d == 1:
            unit_loops.update(len(c)-1 for c in loops.values())
        batch = 24
        field = {e: unit(rng.normal(size=(batch, 4))) for e in sorted(set.union(*edges))}
        gauges = {v: unit(rng.normal(size=(batch, 4))) for v in sorted(set(sum(P, [])))}
        new = {(a, b): qmul(qmul(gauges[a], u), inv(gauges[b])) *
               rng.choice([-1, 1], size=(batch, 1)) for (a, b), u in field.items()}

        def value(p, U):
            r = np.array([1., 0, 0, 0])
            for a, b in oriented_edges(p):
                x = U[key(a, b)]
                r = qmul(r, x if a < b else inv(x))
            return r

        Q = np.stack([value(p, field) for p in P], axis=1)
        G = Q@Q.swapaxes(-1, -2)
        close(np.linalg.det(G), 0)
        for (i, j), c in loops.items():
            tr = value(c, field)[:, 0]
            abs_gauge = abs(value(c, new)[:, 0])
            err = max(err, np.max(abs(tr-G[:, i, j])), np.max(abs(abs(tr)-abs_gauge)))
            n += batch
    assert err < 2.e-13 and unit_loops == {4, 6, 8, 10}
    print("4D simple loops", n, "unit lengths", sorted(unit_loops), "error", f"{err:.4g}")


def gram_mod(u, modulus):
    # Rational stereographic unit quaternions. Reduction is valid since
    # every denominator is invertible in Z / modulus.
    Q = []
    for a, b, c in u:
        r2 = a*a+b*b+c*c
        q = [(1-r2), 2*a, 2*b, 2*c]
        invden = pow(1+r2, -1, modulus)
        Q.append([(invden*t) % modulus for t in q])
    Q = np.array(Q, dtype=np.int64)
    # 4*(modulus-1)^2 < 2^63.
    g = (Q@Q.T) % modulus
    assert np.all(np.diag(g) == 1)
    return g


def determinants_mod(m, p):
    # Permutation form avoids division and pivot tests.
    a = np.zeros(len(m), dtype=np.int64)
    for perm in permutations(range(5)):
        invs = sum(perm[i] > perm[j] for i, j in combinations(range(5), 2))
        prod = m[:, 0, perm[0]]
        for i in range(1, 5):
            prod = (prod*m[:, i, perm[i]]) % p
        a += (-1 if invs % 2 else 1)*prod
    return a % p


def mixed_tables():
    p = 1000000007
    assert 4*(p-1)**2 < 2**63
    g = np.stack([gram_mod(t, p) for t in [
        [(2, 3, -7), (13, -5, -4), (-7, 11, 1), (-23, -11, 9), (5, 42, -11)],
        [(-8, -17, 7), (19, 6, 23), (-1, 3, 14), (7, 9, 15), (2, -8, -13)]]])
    close(determinants_mod(g, p), 0)
    pairs = [(i, j) for i, j in combinations(range(5), 2) if (i, j) not in ((1, 2), (3, 4))]
    num = 0
    for first in (0, 1):
        idx = np.arange(4**len(pairs), dtype=np.int64)
        m = np.broadcast_to(g[first], (len(idx), 5, 5)).copy()
        m[:, 3, 4] = m[:, 4, 3] = g[1-first, 3, 4]
        for i, j in pairs:
            m[:, i, j] = m[:, j, i] = ((1-2*(idx//2 % 2))*g[idx % 2, i, j]) % p
            idx //= 4
        det = determinants_mod(m, p)
        assert np.all(det != 0), int(np.sum(det == 0))
        num += len(det)

    a = np.vstack([np.eye(4), [.5]*4])
    b = np.vstack([np.eye(4), [.8, 0, 0, .6]])
    good = np.vstack([np.eye(4), [.5, .5, math.sqrt(7/50), .6]])
    c = a@a.T
    c[3, 4] = c[4, 3] = (b@b.T)[3, 4]
    close(np.linalg.det(c), -11/100)
    c[2, 4] = c[4, 2] = math.sqrt(7/50)
    close(good@good.T, c)
    close(np.linalg.det(c), 0)
    print("signed mixed tables, all determinants nonzero modulo", p, "count", num,
          "missing 24 test -11/100 to zero")



def lift():
    rng = np.random.default_rng(212917)
    n = 0
    maxerr = 0.
    maxratio = 0.
    dissociated = []

    def correct(V, q, D, b):
        # Column 3 of V is k. The omitted pairing is (k,j), with q = q_j.
        H = np.linalg.solve(V.T, D/2)
        B = V.copy()
        B[:, 3] = q
        u = np.linalg.solve(B.T, b-H.T@(q-V[:, 3]))
        return np.column_stack((H, H[:, 3]+u))

    def pack(D):
        return D[:4, :4], np.r_[D[:3, 4]-D[:3, 3], (D[4, 4]-D[3, 3])/2]

    for eps in (1/8, 1/32, 1/256, 1/1024, 1/4096):
        for case in range(72):
            # Some macroscopic directions and some almost degenerate configurations.
            while True:
                V = unit(rng.normal(size=(4, 4)))
                if case % 2:
                    V = unit(V[:1]+eps*rng.normal(size=(4, 4)))
                V = V.T
                q = unit(V[:, 3]+eps*rng.normal(size=4))
                W = np.column_stack((V[:, :3], q))
                if min(np.linalg.svd(x, compute_uv=False)[-1] for x in (V, W)) > .08*eps:
                    break
            Q = np.column_stack((V, q))
            scale = .00002*eps*eps
            D = rng.uniform(-1., 1., (5, 5))
            D = np.triu(D, 1)*scale
            D += D.T
            D[3, 4] = D[4, 3] = 0
            H = np.zeros_like(Q)
            for i in range(24):
                H = correct(V, q, *pack(D-H.T@H))
            residual = Q.T@H+H.T@Q+H.T@H-D
            residual[3, 4] = residual[4, 3] = 0
            err = np.max(abs(residual))/scale
            maxerr = max(maxerr, err)
            maxratio = max(maxratio, np.linalg.norm(H)*eps/scale)
            assert err < 3.e-9
            n += 1

        # Removing the closeness hypothesis is unsafe for the displayed corrector.
        V = np.eye(4)
        V[:, 1] = [math.cos(eps), math.sin(eps), 0, 0]
        V[:, 2] = [math.cos(eps), 0, math.sin(eps), 0]
        q = unit(np.array([0., 1., 1., 1.]))
        D = np.zeros((4, 4))
        D[1, 2] = D[2, 1] = eps**2
        dissociated.append(np.linalg.norm(correct(V, q, D, np.zeros(4))))
    assert min(dissociated) > .3
    print("lift", n, "relative residual", f"{maxerr:.4g}", "max correction/scale", f"{maxratio:.5g}",
          "nonclose omitted pair", f"{dissociated[-1]:.6g}")


def smoothing():
    # Symmetric rotations about the six signed coordinate axes. All inserted
    # rotations are integrated, including those on oppositely oriented edges.
    rng = np.random.default_rng(212032)
    moves = np.column_stack((np.full(6, .6), .8*np.vstack([np.eye(3), -np.eye(3)])))
    largest = 0.
    trials = 0
    for mask in product((0, 1), repeat=4):
        indexes = np.array(list(product(range(6), repeat=sum(mask))), dtype=int)
        for rep in range(7):
            q = unit(rng.normal(size=(4, 4)))
            base = out = np.array([1., 0, 0, 0])
            k = 0
            for j, (x, bit) in enumerate(zip(q, mask)):
                y = qmul(x, moves[indexes[:, k]]) if bit else x
                k += bit
                base = qmul(base, x if j < 2 else inv(x))
                out = qmul(out, y if j < 2 else inv(y))
            err = np.max(abs(out.reshape(-1, 4).mean(axis=0) - base*.6**k))
            largest = max(largest, err)
            trials += len(indexes)
    assert largest < 1.e-13
    print("four-sided rotations", trials, "error", f"{largest:.4g}")


def dual_path(C, R, col, rng=None):
    # Vertices (x,y), x=0..C and y=0..R-1. The two exterior dual vertices
    # are split top/bottom, with no dual exits on the left and right.
    bottom, top = -1, C*R
    graph = {}

    def join(x, y, p, q):
        if col[x] == col[y]:
            return
        graph.setdefault(p, []).append((q, (x, y)))
        graph.setdefault(q, []).append((p, (x, y)))

    for i in range(C):
        for j in range(R):
            join((i, j), (i+1, j), bottom if j == 0 else (j-1)*C+i,
                 top if j == R-1 else j*C+i)
    for i in range(1, C):
        for j in range(R-1):
            join((i, j), (i, j+1), j*C+i-1, j*C+i)
    assert {x for x, adj in graph.items() if len(adj) % 2} == {bottom, top}
    reached = {bottom: None}
    visit = [bottom]
    for x in visit:
        for y, e in graph[x]:
            if y not in reached:
                reached[y] = (x, e)
                visit.append(y)
    assert top in reached
    edges = []
    x = top
    while x != bottom:
        x, e = reached[x]
        edges.append(e)
    assert len(edges) == len(set(edges)) >= R
    defects = set()
    if rng is not None:
        for e in rng.choice(len(edges), size=(R-1)//8, replace=False):
            defects.add(edges[e][0])
    bad = [e for e in edges if not defects.intersection(e)]
    assert 2*len(bad) >= len(edges)
    seen = set()
    matching = 0
    for e in bad:
        if not seen.intersection(e):
            matching += 1
            seen.update(e)
    assert 7*matching >= len(bad) and 14*matching >= len(edges)


def grids():
    count = 0
    for C in range(1, 6):
        for R in range(1, 5):
            col = {(i, j): int(i == C) for i in (0, C) for j in range(R)}
            xy = list(product(range(1, C), range(R)))
            for bits in product((0, 1), repeat=len(xy)):
                col.update(zip(xy, bits))
                dual_path(C, R, col)
                count += 1
    rng = np.random.default_rng(212807)
    for rep in range(500):
        C, R = int(rng.integers(1, 18)), int(rng.integers(9, 90))
        bits = rng.integers(2, size=(C+1, R))
        bits[0] = 0
        bits[-1] = 1
        dual_path(C, R, bits, rng)
    print("dual cut exhaustive", count, "plus 500 defect tests")


def dispersion():
    # Three colours, either physical polarization. No harmonic mode.
    vals = []
    for k in range(4, 16):
        a = 2.**(-k)
        cube, rod = [2/a*math.asinh(math.sin(math.pi*a/x)) for x in (1., 2.**k)]
        assert abs(cube-2*math.pi) <= 21*a*a and 0 < rod <= 2*math.pi*a
        vals.append((cube, rod))
    print("free dispersion", len(vals), "last", *(f"{x:.10g}" for x in vals[-1]))



def abelian_triangles():
    # Absolute cosines for the two 3-cycles sharing edge 13.
    p = 1000000007

    def circle(t):
        r = pow(1+t*t, -1, p)
        return (r*(1-t*t) % p, 2*t*r % p)

    w = [[circle(t) for t in row] for row in ((3, 7, -8, 23), (-18, 2, 19, 41))]
    n = 0
    for tri in ((0, 1, 2), (0, 2, 3)):
        for choices in product(range(4), repeat=3):
            vals = []
            for (i, j), mask in zip(combinations(tri, 2), choices):
                a, b = w[mask % 2][i], w[mask % 2][j]
                vals.append((1-2*(mask//2))*(a[0]*b[0]+a[1]*b[1]) % p)
            x, y, z = vals
            det = (1-x*x-y*y-z*z+2*x*y*z) % p
            if len(set(v % 2 for v in choices)) > 1:
                assert det != 0
                n += 1
            elif sum(v//2 for v in choices) % 2 == 0:
                assert det == 0
    print("U(1) signed mixed triangles", n)


def conditional_cost():
    # Independent real check of the angular and alphabet implications.
    rng = np.random.default_rng(212418)
    count = 8192
    a, b = [unit(rng.normal(size=(count, 4))) for _ in range(2)]
    pa, pb = [np.arccos(abs(x[:, 0])) for x in (a, b)]
    direct = np.hypot(abs(a[:, 0])-abs(b[:, 0]),
                      np.linalg.norm(a[:, 1:], axis=1)-np.linalg.norm(b[:, 1:], axis=1))
    close(direct, 2*np.sin(abs(pa-pb)/2))
    assert np.all(direct >= (2/math.pi)*abs(pa-pb)-1.e-14)
    B, h = 7., .01
    beta = rng.uniform(25, 1.e5, size=count)
    lower = rng.integers(0, 700, size=count)*h
    u, v = [(lower+h*rng.uniform(size=count))/np.sqrt(beta) for _ in range(2)]
    assert np.max(beta*abs(np.cos(u)-np.cos(v))) <= B*h
    print("angle and bin tests", count)



def conditional_lines():
    rng = np.random.default_rng(212219)
    xor = np.arange(8)[:, None] ^ np.arange(8)[None, :]
    dep = 0.
    count = 0
    for d in (1, 2, 4, 9, 16):
        for _ in range(72):
            grid = rng.integers(1, 90, size=(d, 2, 2, 2)).astype(float)
            joint = np.eye(8)[0]
            for W in grid:
                joint = W.ravel()[xor]@joint/W.sum()
            bounds = []
            actual = joint.reshape(2, 2, 2)
            product_law = 1.
            for i in range(3):
                a, b = grid.swapaxes(0, i+1)
                loss = abs(a-b)/(a+b)
                bounds.append(1-np.prod(loss.reshape(d, -1).max(axis=1)))
                product_law = product_law*actual.sum(axis=tuple(j for j in range(3) if j != i),
                                                     keepdims=True)
            assert 8*joint.min() >= math.prod(bounds)-1.e-13
            dep = max(dep, abs(actual-product_law).max())
            count += 1
    assert dep > .1
    print("three jointly dependent product lines", count, "max nonfactorization", f"{dep:.5g}")


def rowdot(a, b):
    return np.sum(a*b, axis=-1)


def frame_matrix(a, b):
    n = len(a)
    A, B = np.sqrt(1-a*a), np.sqrt(1-b*b)
    M = np.broadcast_to(np.eye(7), (n, 7, 7)).copy()
    M[:, 1, 0], M[:, 1, 1] = A, a
    M[:, 4, 3], M[:, 4, 4] = A, a
    M[:, 5, 3], M[:, 5, 5] = B, b
    M[:, 6, 2], M[:, 6, 6] = B, b
    for j in (1, 2):
        m = 5+j
        ratio = np.linalg.det(M[:, :m, :m])/(a*a*b**j)
        close(ratio, 1)
    return M


def seven_reports():
    rng = np.random.default_rng(212399)
    n = 2048
    a = 10**rng.uniform(-3, -.01, n)
    A = np.sqrt(1-a*a)
    lo, hi = np.sort(10**rng.uniform(-4, -.01, (2, n)), axis=0)
    BL, BH = np.sqrt(1-lo*lo), np.sqrt(1-hi*hi)
    pairs = ((0, 1), (0, 2), (0, 3), (1, 3), (2, 3), (1, 4), (0, 4), (2, 4))

    def reports(Q):
        G = Q@Q.swapaxes(-1, -2)
        return np.column_stack([G[:, i, j] for i, j in pairs])

    # Start with actual quaternion left and right actions. The seven
    # coordinates are reconstructed from the two orthogonal frames.
    p, q1, q3, left, right = unit(rng.normal(size=(5, n, 4)))
    nx, ny = unit(rng.normal(size=(2, n, 3)))
    q2 = qmul(np.column_stack((A, a[:, None]*nx)), q1)
    q4 = qmul(q3, np.column_stack((BL, lo[:, None]*ny)))
    Q = np.stack((p, q1, q2, q3, q4), axis=1)
    G = reports(Q)
    Q = qmul(qmul(left[:, None], Q), inv(right[:, None]))
    close(reports(Q), G)
    p, u1, q2, v1, q4 = Q.swapaxes(0, 1)
    u2 = (q2-A[:, None]*u1)/a[:, None]
    v2 = (q4-BL[:, None]*v1)/lo[:, None]
    for x, y in ((u1, u2), (v1, v2)):
        close(rowdot(x, y), 0)
        close(rowdot(y, y), 1)
    w = np.column_stack([rowdot(x, y) for x, y in
                         ((p, u1), (p, u2), (p, v1), (u1, v1), (u2, v1), (u1, v2), (p, v2))])
    close((frame_matrix(a, lo)@w[:, :, None])[:, :, 0], G[:, :7])

    # Invert the X,Z,Y chart to genuine columns for each of the two right amplitudes.
    Z, X, Y = [rng.uniform(-1/16, 1/16, size=(n, k)) for k in (3, 2, 2)]
    D = np.column_stack((X[:, 0], Z[:, 2]))
    Ylarge = (lo[:, None]*Y+(BL-BH)[:, None]*D)/hi[:, None]
    assert abs(Ylarge).max() <= 1/8
    e = np.broadcast_to(np.eye(4), (n, 4, 4))
    u1, u2 = e[:, 0], e[:, 1]
    v1 = np.column_stack((X, np.sqrt(1-rowdot(X, X)), np.zeros(n)))
    p3 = (Z[:, 2]-rowdot(Z[:, :2], X))/v1[:, 2]
    p = np.column_stack((Z[:, :2], p3, np.sqrt(1-rowdot(Z[:, :2], Z[:, :2])-p3*p3)))
    basis = np.stack((v1, u1, p), axis=1)
    gram = basis@basis.swapaxes(-1, -2)
    normal = np.linalg.svd(basis, full_matrices=True)[2][:, 3, :]
    outputs = []
    for y, b, B, sign in ((Y, lo, BL, -1), (Ylarge, hi, BH, 1)):
        target = np.column_stack((np.zeros(n), y))
        dual = np.linalg.solve(gram, target[:, :, None])
        v2 = (basis.swapaxes(-1, -2)@dual)[:, :, 0]
        v2 += sign*np.sqrt(1-rowdot(v2, v2))[:, None]*normal
        close(rowdot(v1, v2), 0)
        close(rowdot(v2, v2), 1)
        Q = np.stack((p, u1, A[:, None]*u1+a[:, None]*u2, v1,
                      B[:, None]*v1+b[:, None]*v2), axis=1)
        g = reports(Q)
        M = frame_matrix(a, b)
        raw = (M@np.column_stack((Z, X, y))[:, :, None])[:, :, 0]
        close(g[:, :7], raw)
        close(g[:, 7]-g[:, 4]-g[:, 5]+g[:, 3], rowdot(Q[:, 2]-u1, Q[:, 4]-v1))
        outputs.append(g)
    diff = abs(outputs[0]-outputs[1])
    close(diff[:, :7], 0)
    assert np.all(diff[:, 7] <= 2*a*(hi+lo)+1.e-14)
    assert np.max(diff[:, 7]) > .1
    print("seven-report chart", n, "both signs, max common error", f"{diff[:, :7].max():.5g}",
          "max last difference", f"{diff[:, 7].max():.5g}")



def selected_walls():
    # Show the six incident faces per selected z-link are distinct and
    # avoid every right t,z-face. Includes a one-step x interval.
    num = masks = 0
    for H, Y, Z, d, s in product((5, 9), (7, 9), (8, 12), (1, 3), (-1, 1)):
        n = (2*H, 10, Y, Z)
        for t in (1, H-2):
            def site(w):
                return tuple(v % p for v, p in zip(w, n))

            def faces(v):
                for axis in range(3):
                    yield axis, site(v)
                    yield axis, site(shift(v, axis, -1))

            star = set()
            rights = set()
            for y, z, orient in product(range(Y//3), range(Z//3), (1, -1)):
                v = (orient*t, 0, 3*y, 3*z+min(0, s))
                w = (orient*t+min(0, orient), d, 3*y, 3*z+min(0, -s))
                f = set(faces(v))
                right = (0, site(w))
                assert len(f) == 6 and not star.intersection(f) and right not in rights
                star.update(f)
                rights.add(right)
                num += 1
            assert not star.intersection(rights)
            assert len(star) == 6*len(rights) == 12*(Y//3)*(Z//3)

    # Exact enumeration over products of varying independent conditional coins.
    for n in range(2, 16):
        m = (n+1)//2
        states = np.array(list(product((0, 1), repeat=m)))
        for p in (.001, .07, .3, .8):
            probs = np.linspace(p, .99, m)
            law = np.prod(np.where(states, probs, 1-probs), axis=1)
            close(law.sum(), 1)
            assert law[states.sum(axis=1) < p*n/8].sum() <= math.exp(-p*n/8)
            assert law@np.exp(-states.sum(axis=1)) <= math.exp(-(1-math.exp(-1))*p*m)+1.e-14
            masks += len(states)
    print("selected wall links", num, "conditional masks", masks)



if __name__ == "__main__":
    if "--lean" in sys.argv:
        lean()
    half_circle()
    paths()
    mixed_tables()
    lift()
    smoothing()
    grids()
    abelian_triangles()
    conditional_cost()
    conditional_lines()
    seven_reports()
    selected_walls()
    dispersion()
