"""NL211. Deterministic finite checks, no Wilson production or downloads."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
import math
import os
from pathlib import Path
import random
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
counts = Counter()
seed = 211081
rng = np.random.default_rng(seed)
pr = random.Random(seed)


def audit():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Mathlib cache missing"
    path = HERE / "Audit.lean"
    src = path.read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(names) == len(set(names)) == 52
    assert re.findall(r"^#print axioms (\w+)", src, re.M) == names
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(proc.stdout, end="")
    proc.check_returncode()
    ax = re.findall(r"'Bonds211\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    ax.extend((s, "") for s in re.findall(
        r"'Bonds211\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(k for k, _ in ax) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in ax)
    print("Lean", release, "checked", len(names))


def files():
    doc = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{NL(\d+)\}", doc)
    assert tags == list(map(str, range(1, len(tags) + 1))) and len(tags) == 52, tags
    assert doc.count(r"\[") == doc.count(r"\]") == len(tags)
    assert doc.count(r"\(") == doc.count(r"\)")
    assert doc.count("{") == doc.count("}")
    links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", doc)
    assert "../physical-seams211/INPUT.md" in links
    for link in links:
        assert (HERE / link).is_file(), link
    print("NL tags", len(tags), "local links", len(links))


def unit(*shape):
    q = rng.standard_normal((*shape, 4))
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def mul(x, y):
    a, c = x[..., :1], y[..., :1]
    b, d = x[..., 1:], y[..., 1:]
    return np.concatenate((a*c-(b*d).sum(-1, keepdims=True),
                           a*d+c*b+np.cross(b, d)), axis=-1)


def inv(x):
    return x*np.array([1, -1, -1, -1])


def pair(x, y, z):
    return mul(mul(x, y), inv(z))


def plaquette(x, y, z, t):
    return mul(pair(x, y, z), inv(t))


def forest():
    # Shape H+1 by X+1 by Y by Z. Discard the terminal x sentinel.
    err = raw = 0.
    for H, X, Y, Z in ((2, 2, 4, 4), (5, 4, 6, 4), (8, 5, 4, 6)):
        shape = (H+1, X+1, Y, Z)
        one = np.array([1., 0., 0., 0.])
        for _ in range(6):
            g = unit(H, X+1, Y, Z)
            u = [unit(*shape) for j in range(3)]
            k = unit(*shape)
            k[[0, -1]] = one
            train = lambda h: pair(h[:-1], g, h[1:])
            rotate = lambda h, m, j: pair(h, m, np.roll(h, -1, j+1))
            k2 = train(k)
            v = [rotate(k, m, j) for j, m in enumerate(u)]
            def project(g, u):
                a = np.empty_like(k)
                a[0] = one
                for j in range(H):
                    a[j+1] = mul(a[j], g[j])
                return a, [rotate(a, m, j) for j, m in enumerate(u)]
            a, e = project(g, u)
            b, f = project(k2, v)
            err = max(err, abs(a[-1]-b[-1]).max(), abs(np.array(e)-np.array(f)).max(),
                      abs(g-mul(inv(a[:-1]), a[1:])).max())
            raw = max(raw, abs(u[1]-v[1]).max())
            for j in range(3):
                sl = (slice(None), slice(0, X if j == 0 else X+1))
                err = max(err, abs(u[j]-rotate(inv(a), e[j], j)).max())
                p = plaquette(u[j][:-1], np.roll(g, -1, j+1), u[j][1:], g)
                q = mul(e[j][:-1], inv(e[j][1:]))
                err = max(err, abs(p[sl][..., 0]-q[sl][..., 0]).max())
                counts["electric"] += len(p[sl].reshape(-1, 4))
                for l in range(j+1, 3):
                    def mag(m):
                        return plaquette(m[j], np.roll(m[l], -1, j+1),
                                         np.roll(m[j], -1, l+1), m[l])
                    p, q = mag(u), mag(e)
                    err = max(err, abs(p[sl][..., 0]-q[sl][..., 0]).max())
                    counts["magnetic"] += len(p[sl].reshape(-1, 4))
    assert err < 2.e-14 and raw > 1.8
    print("SU2 reconstruction error", err, "raw difference", raw)


def finite_orbits():
    # Q8 with exact real half-trace weights k**(1+Re(P)).
    group = np.array([s*v for v in np.eye(4, dtype=int) for s in (1, -1)])
    ids = {tuple(q): i for i, q in enumerate(group)}
    table = [[ids[tuple(mul(a, b))] for b in group] for a in group]
    bar = [ids[tuple(inv(a))] for a in group]
    def word(*xs):
        a = 0
        for x in xs:
            a = table[a][x]
        return a
    def gauge(c, g):
        return word(c[0], bar[g]), word(g, c[1])
    def face(i, a, c, x):
        p = word(base[0], c[0], bar[x], bar[a[0]]) if not i else word(
            x, c[1], bar[base[1]], bar[a[1]])
        return k**(1+int(group[p, 0]))
    def score(a, c, x):
        return face(0, a, c, x)*face(1, a, c, x)
    def compare(fix, flip):
        masses = Counter()
        for x, y in product(range(8), repeat=2):
            c, d = right[flip], right[1-flip]
            xx = word(left[0][0], x, bar[c[0]]) if fix else x
            yy = word(left[1][0], y, bar[d[0]]) if fix else y
            masses[tuple(sorted((xx, yy)))] += score(left[0], c, x)*score(left[1], d, y)
        return masses
    def draw():
        return pr.randrange(8), pr.randrange(8)
    flat = []
    for n in range(129):
        if n:
            base, left, c, g = draw(), (draw(), draw()), draw(), pr.randrange(1, 8)
        else:
            base = c = (0, 0)
            left, g = (c, gauge(c, 2)), 4
        right = c, gauge(c, g)
        assert word(*right[0]) == word(*right[1])
        for k in (2, 4, 16, 32):
            d, t, u, v = [compare(fix, flip) for fix, flip in product((0, 1), repeat=2)]
            mass = sum(d.values())
            assert mass == sum(t.values()) == sum(u.values()) and u == v
            overlap = sum((d & t).values())
            erasure = 0
            for x, y in combinations_with_replacement(range(8), 2):
                weight = (1 if x == y else 2)
                for i in (0, 1):
                    weight *= min(face(i, left[0], right[r], z)*face(
                        i, left[1], right[1-r], w) for r in (0, 1)
                                  for z, w in ((x, y), (y, x)))
                assert weight <= min(d[x, y], t[x, y])
                erasure += weight
                counts["unordered"] += 1
            assert erasure <= overlap <= mass
            if not n:
                flat.append(Fraction(overlap, mass))
            counts["same_orbit"] += 1
    assert flat[-1] < flat[1] < flat[0] and flat[-1] < Fraction(1, 100)
    print("Q8 raw optimal fractions", *flat, "projected", 1)


def paths():
    for X, Y in ((1, 5), (2, 6), (3, 4), (4, 4)):
        f = (1 << (X*Y))-1
        left = sum(1 << (j*X) for j in range(Y))
        right, down, up = left << (X-1), (1 << X)-1, ((1 << X)-1) << (X*(Y-1))
        def flood(mask, a, b, star):
            old = -1
            z = a & mask
            while old != z:
                old = z
                h = z | ((z & ~right) << 1) | ((z & ~left) >> 1)
                v = h if star else z
                z = mask & (h | (v << X) | (v >> X))
            return bool(z & b)
        for g in range(f+1):
            assert flood(g, left, right, False) != flood(f ^ g, down, up, True)
            counts["planar_masks"] += 1
    # Holes in near order, crossing witnesses on actual rectangles.
    for n in range(800):
        X, Y = pr.randrange(1, 8), pr.randrange(4, 18)
        x = [[pr.randrange(2) for j in range(Y+1)] for i in range(X)]
        y = [[pr.randrange(2) for j in range(Y)] for i in range(X+1)]
        y[0] = [0]*Y
        y[X] = [1]*Y
        for _ in range((Y-1)//4):
            p = x if X == 1 or pr.randrange(2) else y
            p[pr.randrange(X) if p is x else pr.randrange(1, X)][pr.randrange(Y)] = 2
        cells = {}
        for i, j in product(range(X), range(Y)):
            s = {x[i][j], x[i][j+1], y[i][j], y[i+1][j]}
            if 2 in s or len(s) > 1:
                cells[i, j] = 2 if 2 in s else pr.randrange(2)
        todo = [(p, [p]) for p in cells if p[1] == 0]
        seen = {p for p, _ in todo}
        for (i, j), path in todo:
            if j == Y-1:
                c = Counter(cells[p] for p in path)
                assert len(path) >= Y and 4*max(c[0], c[1]) >= len(path)
                break
            for a, b in product((-1, 0, 1), repeat=2):
                v = (i+a, j+b)
                if v in cells and v not in seen:
                    seen.add(v)
                    todo.append((v, path+[v]))
        else:
            raise AssertionError("missing dual path")
        counts["hole_paths"] += 1


def trace_test():
    # Two-state positive nearest-neighbour model. It checks cut weights,
    # repeated bases, opposite insertions, and the order of trace factors.
    err = wrong = err3 = 0.
    T, h, full = 3, 3, 5
    for H, V in ((np.array([[1., .43], [.43, .8]]), np.array([[.69, .37], [.37, .95]])),
                 (np.array([[.88, .32], [.32, .7]]), np.array([[.96, .21], [.21, .9]]))):
        def states(n):
            return np.array(list(product((0, 1), repeat=n)))
        def transfer(n, a=H, b=V):
            s = states(n)
            d = a[s, np.roll(s, -1, axis=1)].prod(1)**.5
            return d[:, None]*b[s[:, None], s[None, :]].prod(2)*d[None, :]
        pw = np.linalg.matrix_power
        K, W = transfer(T), transfer(2*T)
        K0 = pw(K, full-h)
        Z, Zout = np.trace(pw(K, full)), np.trace(K0)
        def test(a, b):
            return ((a << 1) + b == mark).astype(float)
        s, t = states(T), states(2*T)
        direct = np.zeros((4, 4, 4, 4))
        L = np.zeros(4)
        for i, j, m, n in product(range(8), repeat=4):
            a = 2*s[j, 0]+s[m, 0]
            c = 2*s[j, 1]+s[m, 1]
            direct[i//2, n//2, a, c] += K[i, j]*K[j, m]*K[m, n]*K0[n, i]
        for i in range(8):
            L[i//2] += K0[i, i]
        assert math.isclose(direct.sum(), Z) and math.isclose(L.sum(), Zout)
        # Extra check for all permutations of three copies using their cycles.
        orders = list(permutations(range(3)))
        cycles = {}
        for sigma in orders:
            parts = []
            for i in range(3):
                if not any(i in part for part in parts):
                    part, j = [], i
                    while j not in part:
                        part.append(j)
                        j = sigma[j]
                    parts.append(part)
            cycles[sigma] = parts
        abc = np.array(list(product(range(4), repeat=6)))
        row, col = abc[:, :3], abc[:, 3:]
        W3 = transfer(3*T)
        powers = {n: [None, a, a @ a, pw(a, h)]
                  for n, a in enumerate((K, W, W3), start=1)}
        blocks = {}
        for length in range(1, 4):
            gap = states(length)
            for l in range(4):
                ind = (2*l+gap) @ (8**np.arange(length-1, -1, -1))
                for u in range(4):
                    target = (2*u+gap) @ (8**np.arange(length-1, -1, -1))
                    out = K0[2*u+gap[None, :], 2*l+gap[:, None]].prod(2)
                    blocks[length, l, u] = (np.ix_(ind, target), out)
        for r, mark in product((1, 2), range(4)):
            w3 = {}
            for n in range(1, 4):
                sn = states(n*T)
                ev = test(sn[:, 0], sn[:, 1])
                w3[n, True] = powers[n][r] @ (ev[:, None]*powers[n][h-r])
                w3[n, False] = powers[n][h]
            total3 = Counter()
            F = test(t[:, 0], t[:, 1])
            Fwrong = test(t[:, 0], t[:, 4])
            wf = pw(W, r) @ (F[:, None]*pw(W, h-r))
            bad = pw(W, r) @ (Fwrong[:, None]*pw(W, h-r))
            def side(R):
                d = 2*R
                B = transfer(d, V, H)
                D = pw(B, T-1)
                u = states(d)
                root = D.diagonal()**.5
                J, J0 = np.zeros(4), np.zeros(4)
                diag = (pw(W, R) @ (F[:, None]*pw(W, R))).diagonal()
                M = test(u[:, R, None], u[None, :, R])
                p = (B*B*M).sum()/np.trace(pw(B, 2))
                for row in range(4):
                    mask = ((2*u[:, 0, None]+u[None, :, 0]) == row)
                    A = mask*B
                    J[row], J0[row] = root @ (A*M) @ root, root @ A @ root
                    inds = [8*2*row + 8*i + 2*row+j for i, j in product(range(2), repeat=2)]
                    q = np.trace((A*M) @ D @ A @ D)
                    assert math.isclose(q, diag[inds].sum(), rel_tol=3e-13)
                    assert q <= J[row]*J0[row]+2e-13
                    counts["turned_diagonals"] += 1
                top = np.trace(D) * math.sqrt(np.trace(pw(B, 2)))
                assert J0.sum() <= top + 1e-12 and J.sum() <= top*math.sqrt(p) + 1e-12
                return ((J*J0)**.5*L, math.sqrt(top)*p**.125,
                        (J*J0**2*L**3)**.5, math.sqrt(top)*p**(1/12))
            E, e, E3, e3 = side(r)
            G, g, G3, g3 = side(h-r)
            integral = 0.
            for l, u in product(range(4), repeat=2):
                M = np.empty((4, 4))
                insert = np.empty_like(M)
                for a, c in product(range(4), repeat=2):
                    q = np.array([l, 2*(a//2)+c//2, 2*(a%2)+c%2, u])
                    vert = V[q[:-1]//2, q[1:]//2]*V[q[:-1]%2, q[1:]%2]
                    mag = H[q//2, q%2]
                    M[a, c] = (vert.prod()*mag[0]*mag[-1])**.5*mag[1]*mag[2]
                    insert[a, c] = float(q[r] == mark)
                cross = 0.
                d = direct[l, u]
                prior = (d/M)[row, col].prod(1)
                for sigma in orders:
                    paths3 = prior*M[row, col[:, sigma]].prod(1)*insert[row[:, 0], col[:, sigma[0]]]
                    cross3 = paths3.sum()
                    joined = 1.
                    for part in cycles[sigma]:
                        ind, background = blocks[len(part), l, u]
                        joined *= (w3[len(part), 0 in part][ind]*background).sum()
                    err3 = max(err3, abs(joined/cross3-1.))
                    assert cross3 <= E3[l]*G3[u]+1.e-13
                    total3[sigma] += cross3**(1/3)/Z
                    counts["three_rejoined"] += 1
                for a, b, c, k in product(range(4), repeat=4):
                    cross += d[a, c]*d[b, k]*M[a, k]*M[b, c]/(M[a, c]*M[b, k])*insert[a, k]
                long = off = 0.
                for i, j, m, n in product(range(2), repeat=4):
                    I = 8*(2*l+i)+2*l+j
                    J = 8*(2*u+m)+2*u+n
                    out = K0[2*u+m, 2*l+i]*K0[2*u+n, 2*l+j]
                    long += wf[I, J]*out
                    off += bad[I, J]*out
                err = max(err, abs(cross/long-1.))
                wrong = max(wrong, abs(cross/off-1.))
                assert cross <= E[l]*G[u]+1.e-12
                integral += math.sqrt(cross)/Z
                counts["cross_bases"] += 1
            assert max(total3.values()) <= Zout/Z*e3*g3+1.e-12
            assert integral <= Zout/Z*e*g+1.e-12
            counts["event_bounds"] += 1
    assert max(err, err3) < 2.e-13 and wrong > .1
    print("rejoined relative error", err, "wrong insertion", wrong, "three", err3)


def center_seams():
    # Sign multipliers of the true links. A shifted stack runs from x=i to x=j
    # by changing time links i+1,...,j, then x links at j above time tau.
    H, X, Y, Z = 5, 9, 3, 4
    for tau, bits in product(range(H), range(8)):
        g = np.ones((H, X, Y, Z), dtype=int)
        u = np.ones((H+1, X, Y, Z), dtype=int)
        sign = np.ones_like(g)
        for b, (i, j) in enumerate(((1, 2), (4, 4), (6, 8))):
            if (bits >> b) & 1:
                g[tau, i+1:j+1] *= -1
                u[tau+1:, j] *= -1
                sign[tau, i] *= -1
        assert np.array_equal(g*np.roll(g, -1, 1)*u[:-1]*u[1:], sign)
        for axis in (2, 3):
            assert np.array_equal(g, np.roll(g, 1, axis))
            assert np.array_equal(u, np.roll(u, 1, axis))
        counts["center_stacks"] += 1
    # Independent signs on four oriented edge values multiply to a central sign.
    q = unit(64, 4)
    q[:, 2:] = inv(q[:, 2:])
    word = lambda a: mul(mul(a[:, 0], a[:, 1]), mul(a[:, 2], a[:, 3]))
    for mask in product((-1, 1), repeat=4):
        assert np.array_equal(word(q*np.array(mask)[None, :, None]), word(q)*math.prod(mask))
        counts["projective_faces"] += len(q)


def local_frames():
    # The two YZ roots lie on one X link. The front and back TZ plaquettes
    # determine an SO(3) frame from their imaginary directions.
    def normalize(p):
        return p/np.linalg.norm(p, axis=-1, keepdims=True)
    def frame(p, q):
        x = normalize(p[..., 1:])
        z = normalize(np.cross(x, q[..., 1:]))
        return np.stack((x, np.cross(z, x), z), axis=-2)
    def adj(q):
        axes = np.eye(4)[1:]
        h = q[..., None, :]
        return pair(h, axes, h)[..., 1:].swapaxes(-1, -2)
    def report(g, u, e):
        g0, g1 = g[:, 0], g[:, 1]
        p = plaquette(g1[:, :, 0], u[:, 2], g1[:, :, 1], u[:, 1])
        q = plaquette(inv(g0[:, :, 0]), u[:, 0], inv(g0[:, :, 1]), u[:, 1])
        R = frame(p, q)
        ans = R[:, 0] @ adj(e) @ R[:, 1].swapaxes(1, 2)
        a, b = g0, mul(g0, g1)
        ut = pair(a[:, :, 0], u[:, 1], a[:, :, 1])
        ub = pair(b[:, :, 0], u[:, 2], b[:, :, 1])
        A = frame(mul(ub, inv(ut)), mul(u[:, 0], inv(ut)))
        et = pair(a[:, 0, 0], e, a[:, 1, 0])
        proj = A[:, 0] @ adj(et) @ A[:, 1].swapaxes(1, 2)
        assert abs(proj-ans).max() < 2.e-11
        return ans
    size = 1024
    g, u, e = unit(size, 2, 2, 2), unit(size, 3, 2), unit(size)
    a = report(g, u, e)
    k = unit(size, 3, 2, 2)
    b = report(pair(k[:, :-1], g, k[:, 1:]),
               pair(k[:, :, :, 0], u, k[:, :, :, 1]),
               pair(k[:, 1, 0, 0], e, k[:, 1, 1, 0]))
    flips = rng.choice((-1, 1), (size, 2, 2, 1, 1))
    c = report(g*flips, u, -e)
    err = max(abs(a-b).max(), abs(a-c).max(), abs(np.linalg.det(a)-1).max())
    assert err < 2.e-11
    changed = u.copy()
    changed[:, 2, 0] = unit(size)
    assert abs(report(g, changed, e)-a).max() > 1.9
    l, r = unit(size), unit(size)
    dot = (l*r).sum(1)
    diff = ((adj(l)-adj(r))**2).sum((1, 2))
    assert abs(diff-8*(1-dot**2)).max() < 1.4e-14
    assert (diff+1.4e-14 >= 4*np.minimum(((l-r)**2).sum(1), ((l+r)**2).sum(1))).all()
    # Perturb both directions, keeping the bound in terms of the original frame.
    p, q = unit(size)[:, 1:], unit(size)[:, 1:]
    p1, q1 = p+1.e-3*unit(size)[:, 1:], q+1.e-3*unit(size)[:, 1:]
    n, n1 = normalize(p), normalize(p1)
    proj = lambda v, w: w-v*(w*v).sum(1, keepdims=True)
    norm = lambda v: np.linalg.norm(v, axis=1)
    m, m1 = normalize(proj(n, q)), normalize(proj(n1, q1))
    assert (norm(n1-n)*norm(p) <= 2*norm(p1-p)+1.e-13).all()
    assert (norm(m1-m)*norm(proj(n,q)) <=
            2*(norm(q1-q)+2*norm(q)*norm(n1-n))+1.e-13).all()
    counts["local_modulus"] += size
    counts["local_frames"] += size
    print("gauge invariant local reports", err)


def tilted_modes():
    # A finite harmonic check. The uniform L2 bound in the text is geometric.
    out = []
    for d in (1, 3):
        spectra = []
        for size in (1024, 2048):
            theta = math.pi*(np.arange(size)+.5)/size
            n = np.arange(1, 129)[:, None]
            chars = np.cos(n*theta) if d == 1 else (
                np.sin((n+1)*theta)/((n+1)*np.sin(theta)))
            all_coeffs = []
            for kappa in (0, .25, 1., 5., 32., 96., 256., 1024.):
                w = np.sin(theta)**(d-1)*np.exp(kappa*(np.cos(theta)-1.))
                coeffs = chars @ (w/w.sum())
                gap = (1+kappa)*(1-np.abs(coeffs).max())
                out.append(gap)
                assert gap > .49
                all_coeffs.append(coeffs)
                counts["tilted_modes"] += len(coeffs)
            spectra.append(np.array(all_coeffs))
        assert abs(spectra[0]-spectra[1]).max() < 2.e-13
    print("finite minimum scaled gap", min(out))


def square_and_dilute():
    for x in (1, 4, 64, 512, 65536):
        for n in (32, 128, 2048, 16384):
            a = 1/n
            energy = 2*math.asinh(math.sin(math.pi*a/x))/a
            assert abs(energy*x-2*math.pi) <= 50*(a/x)**2
            counts["maxwell"] += 1
    print("Y=1 square and elongated", 2*math.asinh(math.sin(math.pi*a))/a, energy)


if __name__ == "__main__":
    assert set(sys.argv[1:]) <= {"--lean"}
    files()
    forest()
    finite_orbits()
    paths()
    trace_test()
    center_seams()
    local_frames()
    tilted_modes()
    square_and_dilute()
    print("NL", dict(sorted(counts.items())))
    if "--lean" in sys.argv:
        audit()
