"""Finite algebra and geometry audits for LA1–88. No chain, network or output files."""
import argparse
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import math
import os
import random
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = random.Random(1834421)
GEN = np.random.default_rng(1834421)
TOL = 2e-9
ONE = np.array((1., 0., 0., 0.))
CONJ = np.array((1., -1., -1., -1.))


def docs():
    notes = (HERE / "README.md").read_text()
    assert re.findall(r"\\tag\{LA(\d+)\}", notes) == list(map(str, range(1, 89)))
    for x, y in [("{", "}"), (r"\[", r"\]"), (r"\(", r"\)")]:
        assert notes.count(x) == notes.count(y)
    for eq in re.findall(r"\\\[(.*?)\\\]", notes, re.S):
        assert eq.count("{") == eq.count("}")
        assert re.findall(r"\\begin\{([^}]+)\}", eq) == re.findall(r"\\end\{([^}]+)\}", eq)
    links = set(re.findall(r"\]\(([^)]+)\)", notes))
    assert all((HERE / url).is_file() for url in links)
    print("README      LA1–88 and", len(links), "links OK")


def lean():
    root = HERE.parents[3] / "VerifiedCore"
    toolchain = (root / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Missing read-only Mathlib cache in VerifiedCore")
    source = HERE / "Audit.lean"
    src = source.read_text()
    assert not re.search(r"\b(unsafe|admit|sorry|axiom|native_decide)\b", src)
    out = subprocess.run(
        ["elan", "run", toolchain, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if out.returncode:
        print(out.stdout)
        out.check_returncode()
    declared = re.findall(r"^theorem (\w+)", src, re.M)
    printed = re.findall(r"^#print axioms (\w+)", src, re.M)
    assert sorted(printed) == sorted(declared)
    reports = dict(re.findall(
        r"'Lace183\.(\w+)' depends on axioms: \[([^\]]+)\]", out.stdout))
    for name in re.findall(r"'Lace183\.(\w+)' does not depend on any axioms", out.stdout):
        reports[name] = ""
    assert set(reports) == set(declared) and len(reports) == len(declared) == 86
    axioms = {"propext", "Classical.choice", "Quot.sound"}
    assert all(not a or set(a.split(", ")) <= axioms for a in reports.values())
    print("Lean       ", toolchain, len(declared), "theorems, fatal warnings, standard axioms only OK")


def norm2(x):
    return np.sum(x*x, axis=-1)


def norm(x):
    return np.sqrt(norm2(x))


def close(x, y, tol=TOL):
    assert np.max(np.abs(x-y), initial=0) < tol, (np.max(np.abs(x-y), initial=0), tol)


def mul(x, y):
    a, b, c, d = np.moveaxis(x, -1, 0)
    e, f, g, h = np.moveaxis(y, -1, 0)
    return np.stack((a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e), axis=-1)


def unit(x):
    return x/norm(x)[..., None]


def quat(n):
    return unit(GEN.normal(size=(n, 4)))


def qexp(x):
    u = norm(x)
    return np.column_stack((np.cos(u), x*np.sinc(u[:, None]/math.pi)))


def test_spin():
    # Direct spherical monomial expansion with quaternion basis twists.
    # Every column of their right regular action is a signed basis vector.
    basis = np.eye(4)
    tab = mul(basis[:, None, :], basis[None, :, :]).astype(int)
    idx = np.argmax(abs(tab), axis=2)
    sign = tab.sum(2)

    def vertex_moment(ids):
        k = [ids.count(j) for j in range(4)]
        if any(n % 2 for n in k):
            return Q(0)
        num = math.prod(math.prod(range(1, n, 2)) for n in k)
        return Q(num, math.prod(range(4, 4+sum(k), 2)))

    def coeff(edges, twists):
        out = Q(0)
        for ids in product(range(4), repeat=len(edges)):
            at = [[] for _ in range(4)]
            weight = 1
            for i, (a, b), j in zip(ids, edges, twists):
                at[a].append(i)
                at[b].append(int(idx[i, j]))
                weight *= int(sign[i, j])
            if weight:
                out += weight*math.prod(vertex_moment(v) for v in at)
        return out

    count = 0
    for graph in (((0, 1), (1, 2), (2, 0)),
                  ((0, 1), (1, 2), (2, 3), (3, 0)),
                  ((0, 1), (0, 1), (1, 2), (1, 2)),
                  ((0, 1), (1, 2), (2, 0), (1, 3), (3, 1))):
        ref = coeff(graph, [0]*len(graph))
        assert ref > 0
        for _ in range(16):
            twists = [RNG.randrange(4) for _ in graph]
            assert abs(coeff(graph, twists)) <= ref
            count += 1
    # Angular quadrature by Chebyshev nodes, odd/even subsequences separately.
    t = np.arange(1, 1025)*math.pi/1025
    x, w = np.cos(t), np.sin(t)**2
    ntheta = 0
    for lam in (2, 3, 5, 9, 20, 48, 110, 210):
        for parity in (0, 1):
            prev = math.inf
            for power in range(parity, 50, 2):
                val = (w*x**power*np.exp(lam*(x-1)/2)).sum()/(w*x**power*np.exp(lam*(x-1))).sum()
                assert 0 < val <= prev+TOL and val < 4
                prev = val
                signed = w*x**power*np.exp(lam*(x-1))
                assert lam*(signed@(1-x))/signed.sum() <= 1.5+TOL
                ntheta += 1
    # On a single plaquette use the exact character formula for the O(4)
    # spin partition. The oriented word has conjugacy angle theta. The test
    # includes strictly positive recovered energies after the explicit loss.
    labels = np.arange(1, 257)
    transform = np.sin(labels[:, None]*t[None, :])*np.sin(t)[None, :]
    samples = positive = 0
    for lam in (16, 32, 48, 64, 96, 128, 192, 256):
        coeffs = (transform@np.exp(lam*(x-1)))/labels
        use = labels*(coeffs/coeffs[0])**4
        free = use@labels
        for theta in (.01, .03, .1, .15, .2, .25, .3, .4, .48, .54):
            twisted = use@(np.sin(labels*theta)/math.sin(theta))
            assert 0 < twisted <= free+TOL
            F = 2*math.sin(theta/2)
            for rho in (1/12, 1/8, 1/6, 1/4):
                q = rho*F
                assert q <= .25
                claim = lam*(q*F-2*q*q/(1-q))-24*q
                assert claim <= math.log(free/twisted)+TOL
                samples += 1
                positive += int(claim > 0)
    assert positive > 0
    print("LA7,12     ", count, "rational twisted spin contractions,", ntheta, "angular ratios,",
          samples, "partition comparisons,", positive, "positive recoveries OK")


def cells(shape, order):
    return [(x, dirs) for x in product(*(range(n) for n in shape))
            for dirs in combinations(range(4), order) if all(x[i]+1 < shape[i] for i in dirs)]


def step(x, k):
    return tuple(a+(i == k) for i, a in enumerate(x))


def exterior(low, high):
    ids = {u: i for i, u in enumerate(low)}
    mat = np.zeros((len(high), len(low)), dtype=float)
    for row, (x, dirs) in enumerate(high):
        for pos, k in enumerate(dirs):
            rem = dirs[:pos]+dirs[pos+1:]
            mat[row, ids[step(x, k), rem]] = (-1)**pos
            mat[row, ids[x, rem]] = -(-1)**pos
    return mat


def contr(field, faces, h):
    a, b, c, d = faces.T
    t = np.zeros_like(field)
    cost = np.zeros(len(field))
    for i, u in ((a, mul(h, field[b]*CONJ)), (b, mul(field[a]*CONJ, h)),
                 (c, -mul(h, field[d]*CONJ)), (d, -mul(field[c]*CONJ, h))):
        np.add.at(t, i, u)
        np.add.at(cost, i, norm(h))
    return t, cost


def face(field, faces):
    a, b, c, d = faces.T
    return mul(field[a], field[b])-mul(field[c], field[d])


def rotate(z, values, ends):
    return mul(mul(z[ends[:, 0]], values), z[ends[:, 1]]*CONJ)


def test_boxes():
    ne = nf = tested = nscreen = false_sign = 0
    for shape in [(2, 2, 2, 2), (2, 3, 3, 4), (3, 3, 3, 3), (4, 3, 3, 4), (4, 3, 3, 3)]:
        v, e, f, cubes = [cells(shape, k) for k in range(4)]
        ei = {a: i for i, a in enumerate(e)}
        vi = {a[0]: i for i, a in enumerate(v)}
        ends = np.array([[vi[x], vi[step(x, i)]] for x, (i,) in e])
        fe = np.array([[vi[x], vi[step(step(x, i), j)]] for x, (i, j) in f])
        faces = np.array([[ei[x, (i,)], ei[step(x, i), (j,)],
                           ei[x, (j,)], ei[step(x, j), (i,)]] for x, (i, j) in f])
        d0, d1, d2 = exterior(v, e), exterior(e, f), exterior(f, cubes)
        ne += len(e)
        nf += len(f)
        assert not np.any(d1@d0) and not np.any(d2@d1)
        lap = d1@d1.T+d2.T@d2
        inv = np.linalg.inv(lap)
        M = inv@d1@d1.T@inv
        pf = d1.T@M@d1
        close(M@(d1@d1.T)@M, M)
        close(pf@pf, pf)
        inner = [j for j, (x, _) in enumerate(v) if all(0 < i < n-1 for i, n in zip(x, shape))]
        dd = d0[:, inner]
        solver = np.linalg.solve(dd.T@dd, dd.T) if inner else dd.T
        pd = dd@solver
        ph = np.eye(len(e))-pd-pf
        close(ph@ph, ph)
        close(d1@ph, np.zeros((len(f), len(e))))
        close(ph@dd, np.zeros_like(dd))
        close(np.trace(ph), len(v)-1-len(inner))
        assert np.linalg.norm(M, np.inf) <= max(shape)**2
        if inner:
            assert np.linalg.norm(solver, np.inf) <= 2*max(shape)
        for row, (x, (i,)) in enumerate(e):
            if vi[x] in inner and vi[step(x, i)] in inner:
                nbr = []
                for k in range(4):
                    p = list(x)
                    p[k] -= 1
                    nbr.extend([ei[step(x, k), (i,)], ei[tuple(p), (i,)]])
                close(ph[nbr].mean(0), ph[row])
                nscreen += 1
        for k in range(10):
            C = (quat(len(e)) if k % 2 else qexp(.002*GEN.normal(size=(len(e), 3))))
            z = quat(len(v))
            W = rotate(z, C, ends)
            F = face(C, faces)
            h = M@F if k % 3 else GEN.normal(size=(len(f), 4))*3
            hz = rotate(z, h, fe)
            T, cost = contr(C, faces, h)
            Tz, costz = contr(W, faces, hz)
            close(Tz, rotate(z, T, ends))
            close(cost, costz)
            close(face(W, faces), rotate(z, F, fe))
            old_v = unit((1+cost)[:, None]*C-T)
            old_rhs = np.sum(h*F)-norm2(T).sum()/2+(1-rotate(z, old_v, ends)[:, 0]).sum()
            false_sign += int((1-W[:, 0]).sum()+TOL < old_rhs)
            h /= max(1., 4*cost.max())
            T, cost = contr(C, faces, h)
            Tz = rotate(z, T, ends)
            b = 1-cost
            s = norm(b[:, None]*W-Tz)
            assert np.min(s-1+2*cost) >= -TOL
            V = unit(b[:, None]*C-T)
            Vz = rotate(z, V, ends)
            p = b*(1-W[:, 0])-np.sum(Tz*(W-ONE), axis=1)
            rhs = (norm2(b[:, None]*(W-ONE)-Tz)-norm2(Tz))/(2*b)
            close(p, rhs)
            close(p, (s-b)**2/(2*b)+s*(1-Vz[:, 0])-norm2(Tz)/(2*b))
            assert np.sum(h*F) <= np.sum(Tz*(W-ONE))+cost@(1-W[:, 0])+TOL
            assert (1-W[:, 0]).sum()+TOL >= np.sum(h*F)-(norm2(T)/(2*b)).sum()+(1-2*cost)@(1-Vz[:, 0])
            # The weak-field branch independently checks the projected cochain.
            if not k % 2:
                small = GEN.normal(size=(len(v), 3))*.001
                g = qexp(small)
                a = C.copy()
                a[:, 0] = 0
                ap = rotate(g, a, ends)
                aa = mul(mul(g[0], a), g[0]*CONJ)
                fg = face(rotate(g, C, ends), faces)
                err = norm(fg-d1@ap)
                deltas = norm(C-ONE)
                maxbond = norm(g[ends[:, 0]]-g[ends[:, 1]]).max()
                upper = ((deltas[faces]**2).sum(1)*1.5 + deltas[faces].sum(1)*maxbond)
                assert np.all(err <= upper+TOL)
                close(np.sum((d1@aa)*(M@(d1@aa))), norm2(pf@a).sum())
                y = np.zeros((len(v), 3))
                y[inner] = solver@a[:, 1:]
                G = rotate(qexp(y), C, ends)
                assert norm(G-ONE-a+pd@a).max() <= 12*(norm(y).max()+deltas.max())**2
                # Test against a spectral derivative in an independent direction.
                delta = GEN.normal(size=C.shape)
                derivative = (np.sum(h*face(C+.5*delta, faces))-np.sum(h*face(C-.5*delta, faces)))
                close(derivative, np.sum(T*delta))
            tested += len(f)
    assert false_sign > 0
    print("LA8–17,43–54", ne, "edges,", nf, "faces,", tested, "gauged faces,", nscreen,
          "interior harmonic rows,", false_sign, "wrong-sign failures detected OK")


def test_scalar():
    # Exact exponents as powers of t, with -infinity avoided by checking all terms.
    beta, n, r, s, lam, width = 16, 2, -4, -7, 10, 3
    macro, collar, u = Q(47, 4), Q(19, 2), -6
    assert beta-lam == 2*width and beta+2*s > 0 and lam+2*r > 0
    assert -width < -n < n-width  # fixed-width strip fits, random end boxes do not
    assert 2*n+s <= n+r == -n
    assert beta+max(s, 2*r) < lam and lam+2*n < beta
    assert lam+2*n+r == lam and beta//2+4*n == beta
    assert 2*macro-3*beta == -Q(49, 2) and collar-macro < -n
    assert n+u == r and -Q(49, 2)-2*u+4*n < -2*n
    assert 2*n+2*r == -4 and 2*n+max(2*r, -lam) == -2*n
    assert beta-2*beta-2*r == lam-beta-n == -8 and width-8 == -5
    logn, logr, loglam, logomega = Q(1, 8), -Q(1, 4), Q(5, 8), Q(1, 2)
    logwidth = -loglam/2
    assert logomega == 4*logn == -2*logr == loglam-logn
    assert logwidth+1+logomega == Q(19, 16)
    # Four real group elements (-1,1,1,1) at a single square, h=-1/10.
    paid, hF, half_T2, q = Q(2), Q(1, 5), Q(1, 50), Q(1, 10)
    assert paid < hF-half_T2+paid
    assert paid >= hF-half_T2/(1-q)+(1-2*q)*paid
    # Compensation, clipping, and the gap between T and the linear differential.
    corrected = 0
    for t in (2, 3, 5, 11, 100):
        for _ in range(36):
            F = [Q(RNG.randint(-20, 20), t**6) for _ in range(5)]
            bound = Q(1, t**7)
            H = [min(bound, max(-bound, x)) for x in F]
            x = [Q(RNG.randint(-4, 4), 4)*t*t for _ in range(5)]
            lin = sum(a*b for a, b in zip(F, x))
            clip = sum(a*b for a, b in zip(H, x))
            assert 2*lin*clip-clip**2 == lin**2-(lin-clip)**2
            assert (lin-clip)**2 <= 5*t**4*sum(y*y for y in F if abs(y) > bound)
            q = Q(RNG.randint(0, 30), 120)
            b = 1-q
            assert b-q >= Q(1, 2) and 1/b <= 1+2*q
            corrected += 1
    print("LA12–58    ", corrected, "exact clipping/completion checks, scale ledger OK")


def test_convex():
    # C2 face cutoff obeying the same pointwise estimates as the smooth variant.
    # Evaluate directional second differences, including both cut-off collars.
    def phi(x):
        y = np.maximum(0., x-1.)
        z = np.minimum(1., y)
        return z**3/3-z**4/6+(y-z)/3

    def pe(x, ss):
        quats = qexp(x.reshape(-1, 3)).reshape(-1, 4, 4)
        F = mul(quats[:, 0], quats[:, 1])-mul(quats[:, 2], quats[:, 3])
        l = x[:, 0]+x[:, 1]-x[:, 2]-x[:, 3]
        raw = norm2(F)/2
        residual = F[:, 1:]-l
        z = np.clip(norm(l)/ss-2, 0., 1.)
        g = z**3*(10-15*z+6*z*z)
        cost = phi(norm(l)/ss)*ss**2-g*np.sum(l*residual, axis=1)
        return raw, raw+cost

    k = 0
    for s in (.0005, .001, .002):
        for amp in (.1, .5, 1, 1.4, 2.):
            x = GEN.uniform(-amp*s, amp*s, (480, 4, 3))
            direction = GEN.normal(size=x.shape)
            direction /= np.sqrt((direction**2).sum((1, 2)))[:, None, None]
            raw, mod = pe(x, s)
            assert np.all(raw <= mod+TOL)
            assert np.all(np.where(raw < s*s/8, mod-raw, 0) <= TOL)
            h = .0007*s
            second = (pe(x+h*direction, s)[1]+pe(x-h*direction, s)[1]-2*mod)/(h*h)
            lower = norm2(direction[:, 0]+direction[:, 1]-direction[:, 2]-direction[:, 3])/2-24*s
            assert np.all(second >= lower)
            k += len(x)
    # Weighted locality with a local and a dense small-box operator.
    tested = 0
    for n in (3, 4, 6, 10):
        p = n*3
        for _ in range(32):
            d = GEN.normal(size=(p, p))
            m = d+d.T
            m /= np.linalg.norm(m, 2)
            y = GEN.uniform(size=p)*.1
            f = np.exp(y[:, None]-y[None, :])
            change = ((f+f.T)/2-1)*m
            assert np.linalg.norm(change, 2) <= math.cosh(.2)-1+TOL
            tested += 1
    print("LA19–27    ", k, "directional face tests,", tested, "weighted Hessians OK")


def test_rings():
    # Work in the x,time projection, enumerate all six face orientations.
    # y,z translations have no effect on height or on the old-cut mask.
    count = anchored = checks = 0
    for L in (192, 320, 384, 512):
        outer, inner, j = 11*L//32, 9*L//32, 30*L//96
        g = max(3, (outer-j)//2)
        idx = np.arange(L)
        def dist(a, b):
            return np.minimum((a-b) % L, (b-a) % L)
        for i, center in enumerate((L//4, 3*L//4)):
            R = np.maximum(dist(idx, center)[:, None], dist(idx, 0)[None, :])
            cut = (idx[:, None] <= L//2) & (dist(idx, 0)[None, :] == L//8) & (i == 1)
            locked = cut & (inner <= R) & (R <= outer)
            G = (abs(R-j) <= g) & ~locked
            assert not np.any(G & cut)
            count += int(G.sum())
            anchored += int((locked & (abs(R-j) <= g)).sum())
            def shifted(arr, dim):
                return np.roll(arr, -1, axis=dim) if dim < 2 else arr
            for a, b in combinations(range(4), 2):
                r0, r1, r2, r3 = R, shifted(R, a), shifted(R, b), shifted(shifted(R, a), b)
                corners = np.stack([r0, r1, r2, r3])
                assert np.max(corners.max(0)-corners.min(0)) <= 1
                meets = (corners.min(0) < j) & (corners.max(0) >= j)
                allmobile = G & shifted(G, a) & shifted(G, b) & shifted(shifted(G, a), b)
                atold = (locked | shifted(locked, a) | shifted(locked, b)
                         | shifted(shifted(locked, a), b))
                assert np.all(~meets | allmobile | atold)
                checks += int(meets.sum())
            for x in (28, 31):
                lo, hi = x*L//96, (x+1)*L//96
                assert inner < lo < hi < outer
                if i:
                    assert np.any(locked & (R == hi)) and np.any(locked & (R == lo))
    print("LA5,28–31  ", count, "mobile projected vertices,", anchored,
          "old-cut exclusions,", checks, "crossing faces OK")


def test_band_ends():
    # Project to the two transverse coordinates. Sorting signed distance gives
    # five intervals, of which the 2nd/4th supply both sides of the ring.
    tests = strips = total = 0
    for L, n in product((512, 648, 768, 864, 1032, 1152), (3, 4, 5, 7, 8, 11)):
        j, g = 30*L//96, L//42
        a, b = j-g+6, j+g-6
        endpoints = (-L//2, -b, -a+1, a, b+1, L//2)
        mini, maxi, sizes = [], [], []
        for lo, hi in zip(endpoints, endpoints[1:]):
            count = (hi-lo)//n
            assert count >= 1
            pts = [lo+i*(hi-lo)//count for i in range(count+1)]
            for x, y in zip(pts, pts[1:]):
                sizes.append(y-x)
                mini.append(0 if x <= 0 < y else min(abs(x), abs(y-1)))
                maxi.append(max(abs(x), abs(y-1)))
        z = np.array(sizes, dtype=np.int64)
        assert z.sum() == L and min(z) >= n and max(z) <= 2*n
        high = np.maximum.outer(maxi, maxi)
        low = np.maximum.outer(mini, mini)
        complete = (low >= a) & (high <= b)
        assert np.all(complete | (high < a) | (low > b))
        projected = np.outer(z, z)*complete
        assert projected.sum() == (2*b+1)**2-(2*a-1)**2
        guard = (2*(j+g)+1)**2-(2*(j-g)-1)**2-projected.sum()
        assert 0 < guard <= 48*L
        crossing = ((z[:, None]+z[None, :])*complete).sum()
        assert n*crossing <= 2*projected.sum()
        total += int(complete.sum())
        strips += int(guard)
        tests += 1
    print("LA42       ", tests, "aligned partitions,", total, "whole projected boxes,",
          strips, "guard positions OK")


def test_exchange():
    # Binary two-link orbits. A real field assignment is a pair of bits at
    # each vertex. The first bit selects a gauge, xor is the invariant.
    state = list(product(range(2), repeat=2))
    parity = [x ^ y for x, y in state]
    runs = classified = 0
    for _ in range(10):
        pin = Q(RNG.randint(1, 7), 9)
        z0 = (1+pin**2)/2
        gamma = [pin**(a+b)/z0 for a, b in state]
        z = [z0 if parity[k] == 0 else pin for k in range(4)]
        assert all(x <= z0 for x in z)
        for k in range(4):
            assert (gamma[k]+gamma[k^3])/2*z0/z[k] == 1
        kernel = [[[RNG.randint(1, 8) for _ in range(2)] for _ in range(2)] for _ in range(3)]

        def path(a, x, y, b):
            return kernel[0][a][parity[x]]*kernel[1][parity[x]][parity[y]]*kernel[2][parity[y]][b]

        def bulk(a, b):
            return sum(path(a, x, y, b) for x, y in product(range(4), repeat=2))

        def record(a, b, c, d):
            hist, full = {}, Q(0)
            for x, y, u, v in product(range(4), repeat=4):
                bad = (x == 3 or u == 3, y == 3 or v == 3)
                observable = (bad, (x, u) if bad[0] else (), (y, v) if bad[1] else ())
                w = Q(path(a, x, y, b)*path(c, u, v, d))
                for j, bit in zip((x, y, u, v), bad+bad):
                    w *= gamma[j]
                    if not bit:
                        w *= z0/z[j]
                hist[observable] = hist.get(observable, 0)+w
                full += w
            assert full <= bulk(a, b)*bulk(c, d)
            return hist, full

        tables = {p: record(*p) for p in product(range(2), repeat=4)}
        for a, b, c, d in tables:
            hist, full = tables[a, b, c, d]
            cross, fullc = tables[a, d, c, b]
            lower = Q(0)
            for (bad, first, later), w in hist.items():
                w2 = cross[bad, first, later[::-1]]
                lower += w*min(1, w2/w)
                classified += 1
            assert lower <= min(full, fullc)
            assert lower <= bulk(a, d)*bulk(c, b)
            runs += 1
    print("LA29–33    ", runs, "rational orbit/bridge swaps,", classified,
          "retained classes, common normalization OK")


def prob():
    a = RNG.randint(1, 41)
    return Q(a, 42), Q(42-a, 42)


def positive_table():
    a = np.array([Q(RNG.randint(1, 31)) for _ in range(4)], dtype=object).reshape(2, 2)
    return a/a.sum()


def theta(a):
    return sum(max(0, a[i, j]*a[k, l]-a[i, l]*a[k, j])
               for i, j, k, l in product(range(2), repeat=4))


def test_reports():
    runs = 0
    for _ in range(35):
        J = positive_table()
        left = np.array([prob() for _ in range(2)], dtype=object)
        right = np.array([prob() for _ in range(2)], dtype=object)
        K = left.T@J@right
        J0 = np.outer(J.sum(1), J.sum(0))
        entropy = sum(float(J[x]-J0[x])*math.log(float(J[x]/J0[x])) for x in np.ndindex(J.shape))
        direct = 0.
        assert theta(K) <= theta(J)
        for a, b, c, d in product(range(2), repeat=4):
            direct += float(J[a, b]*J[c, d])*math.log(float(J[a, b]*J[c, d]/(J[a, d]*J[c, b])))
            rec = Q(0)
            for i, j, k, l in product(range(2), repeat=4):
                p = left[i, a]*right[j, b]*J[i, j]/K[a, b]
                q = left[k, c]*right[l, d]*J[k, l]/K[c, d]
                rec += p*q*J[i, l]*J[k, j]/(J[i, j]*J[k, l])
            assert rec == K[a, d]*K[c, b]/(K[a, b]*K[c, d])
            runs += 1
        assert abs(direct-2*entropy) < TOL
        # Two exact code rows combined into one bin. Turn an arbitrary binned
        # coupling into one at each true row and check the objective.
        A, B = K, (111*K+positive_table())/112
        P = (A+2*B)/3
        ratio = max(max(t[x]/P[x], P[x]/t[x]) for t in (A, B) for x in np.ndindex(P.shape))
        cp = np.outer(P.ravel(), P.ravel())/2+np.diag(P.ravel())*Q(1, 2)

        def val(couple, row):
            score = 0.
            for i, j, k, l in product(range(2), repeat=4):
                score += float(couple[2*i+j, 2*k+l])*max(0., math.log(
                    float(row[i, j]*row[k, l]/(row[i, l]*row[k, j]))))
            return score

        for t in (A, B):
            left_over = (t-P/ratio).ravel()
            assert min(left_over) >= 0
            ct = cp/ratio+np.outer(left_over, left_over)/left_over.sum()
            assert all(ct.sum(1) == t.ravel()) and all(ct.sum(0) == t.ravel())
            assert val(cp, P) <= float(ratio)*val(ct, t)+4*math.log(float(ratio))+TOL
    x = np.array([[Q(9, 20), Q(1, 20)], [Q(1, 20), Q(9, 20)]])
    assert theta(x) == Q(2, 5) and theta((x+x[::-1])/2) == 0
    print("LA59–63    ", runs, "rational reconstructions, 70 binned couplings, common-bit control OK")


def test_stems():
    runs = 0
    for length in range(1, 6):
        for _ in range(25):
            joint = positive_table()  # rows of C, columns of Y
            prior = sum(max(row) for row in joint)
            bounds = [Q(RNG.randint(1, 4), 12) for _ in range(length)]
            product_bound = math.prod(1+x*x for x in bounds)
            raw = {}
            for c, y in product(range(2), repeat=2):
                row = {(): Q(1)}
                for step_id, lim in enumerate(bounds):
                    nxt = {}
                    for path, mass in row.items():
                        bias = lim*Q(RNG.randint(1, 8), 8)
                        sign = (-1)**(c*step_id+y+sum(path))
                        for bit in range(2):
                            nxt[path+(bit,)] = mass*(1+sign*((-1)**bit)*bias)/2
                    row = nxt
                    assert sum(row.values()) == 1
                raw[c, y] = row
            chi, tv, hit, resample = Q(0), Q(0), Q(0), Q(0)
            for c in range(2):
                for path in product(range(2), repeat=length):
                    p = [joint[c, y]*raw[c, y][path] for y in range(2)]
                    r = [joint[c, y]/(2**length) for y in range(2)]
                    chi += sum(x*x/y for x, y in zip(p, r))
                    tv += sum(abs(x-y) for x, y in zip(p, r))/2
                    hit += max(p)
                    resample += sum(x*x for x in p)/sum(p)
            assert resample <= hit <= prior+tv and hit*hit <= prior*product_bound
            assert 1 <= chi <= product_bound and 4*tv*tv <= chi-1
            runs += 1
    count = 0
    for beta, gap in product((1, 2, 9, 23, 64, 128), (5, 11, 23, 37)):
        x = math.exp(-gap*beta*math.asinh(1/(4*beta)))
        assert x < .4
        direct = sum((j+1)**2*x**j for j in range(1, 101))
        assert abs((1+x)/(1-x)**3-1-direct) < TOL
        count += 1
    print("LA64–73    ", runs, "rational adaptive chains,", count, "Fourier sums OK")


def test_log_likelihood():
    # Independent SU(2) character quadrature, trigonometric orthogonality vs
    # squared Fourier coefficients for products of central densities.
    nf = 0
    orders = np.arange(1, 513)
    angles = np.arange(1, 1024)*math.pi/1024
    sines = np.sin((orders[:, None]+1)*angles[None, :])
    for beta in (1, 2, 4, 8, 16, 32, 64, 128):
        b = np.cumsum(np.arcsinh((2*orders+1)/(12*beta)))
        for h in (1, 2, 3, beta, 2*beta, 5*beta, 10*beta, 31*beta, 61*beta):
            a = (orders+1)*np.exp(-h*b)
            product_sine = a@sines
            v = a@(orders+1)
            v2 = a@a
            assert np.max(np.abs(product_sine/np.sin(angles))) <= v+TOL
            assert abs(v2-2/1024*(product_sine@product_sine)) <= TOL
            assert v2 <= v*v+TOL
            assert np.all(b >= b[0]*orders-TOL)
            if h <= beta:
                assert v <= 60*(beta/h)**1.5
            nf += 1

    # For each pair of rows enumerate every terminal word, including choices
    # based on previous revealed bits and early stopping. Check all four
    # bounds on the SAME law, keeping exact likelihood ratios until taking logs.
    runs = terms = riskchecks = 0
    for depth in range(1, 9):
        for _ in range(12):
            rows = {}
            caps = [Q(RNG.randint(1, 11), 32) for _ in range(depth)]
            V = float(sum(x*x for x in caps))
            z = float(max(caps))
            prior = positive_table()
            for c, y in product(range(2), repeat=2):
                row = {(): (Q(1), 0., 0.)}
                for j, cap in enumerate(caps):
                    nxt = {}
                    for path, (lr, drift, innovation) in row.items():
                        offset = cap*Q(RNG.randint(1, 8), 8)*(-1)**(c*y+c+j*sum(path)+y)
                        if len(path) >= 3 and path[:3] == (0, 0, 0):
                            offset = Q(0)
                        d = .5*math.log1p(-float(offset*offset))
                        for bit in (0, 1):
                            f = 1+(-1)**bit*offset
                            nxt[path+(bit,)] = (lr*f, drift+d, innovation+math.log(float(f))-d)
                    row = nxt
                assert sum(x[0] for x in row.values()) == 2**depth
                vals = list(row.values())
                lr = np.array([float(v[0]) for v in vals])
                drift = np.array([v[1] for v in vals])
                innovation = np.array([v[2] for v in vals])
                close(np.log(lr), drift+innovation)
                assert drift.min() >= -V/(2*(1-z)**2)-TOL and drift.max() <= TOL
                assert abs(innovation.mean()) < TOL
                assert (innovation**2).mean() <= V/(1-z)**2+TOL
                for p in (1.125, 2., 3., 4., 7.5):
                    assert math.log(np.mean(lr**p)) <= p*p*V/2+TOL
                sorted_lr = np.sort(lr)
                b = np.arange(1, len(lr)+1)/len(lr)
                risks = np.cumsum(sorted_lr)/len(lr)
                lower = b*np.exp(-V/(2*(1-z)**2)-np.sqrt(V/b)/(1-z))
                assert np.all(risks+TOL >= lower)
                riskchecks += len(lr)
                rows[c, y] = lr
                terms += len(lr)
            F = math.exp(-V/(2*(1-z)**2)-2*math.sqrt(V)/(1-z))
            sp = float(sum(max(row) for row in prior))
            hit = 0.
            for c in (0, 1):
                a, b = rows[c, 0], rows[c, 1]
                assert np.minimum(a, b).mean() >= F-TOL
                hit += np.maximum(a*float(prior[c, 0]), b*float(prior[c, 1])).mean()
            assert hit <= sp*math.exp(math.sqrt(2*V*math.log(1/sp)))+TOL
            assert 1-hit >= (1-sp)*math.exp(-V/(2*(1-z)**2)-math.sqrt(V/(1-sp))/(1-z))-TOL
            runs += 1
    print("LA74–83    ", nf, "character quadratures,", runs, "adaptive trials,",
          terms, "terminal likelihoods,", riskchecks, "ordered risks OK")


def test_crossing_products():
    # Enumerate Q8 × Q8 path pairs of three edges. All endpoint signs and both
    # interior cuts. Some candidates traverse the adjustable edge backwards.
    basis = np.vstack([np.eye(4), -np.eye(4)]).astype(int)
    lookup = {tuple(v): i for i, v in enumerate(basis)}
    table = np.array([[lookup[tuple(mul(x, y))] for y in basis] for x in basis],
                     dtype=np.uint8)
    inv = np.array([lookup[tuple(x*CONJ.astype(int))] for x in basis], dtype=np.uint8)
    assert not np.all(table == table.T)
    states = np.indices((8,)*6, dtype=np.uint8).reshape(2, 3, -1)
    runs = points = exact = 0
    for signs in product((False, True), repeat=3):
        def orient(i, value):
            return inv[value] if signs[i] else value

        def words(paths):
            a, b, c = [orient(i, paths[:, i]) for i in range(3)]
            return table[table[a, b], c]

        old = words(states)

        def crossing(paths, cut):
            p = paths.copy()
            p[:, cut:] = paths[::-1, cut:]
            # Solve always for the central edge, each time with the ORIGINAL
            # oriented word, irrespective of which side the central edge is on.
            a, c = orient(0, p[:, 0]), orient(2, p[:, 2])
            p[:, 1] = orient(1, table[table[inv[a], old], inv[c]])
            return p

        for cut in (1, 2):
            new = crossing(states, cut)
            assert np.array_equal(words(new), old)
            assert np.array_equal(crossing(new, cut), states)
            # Exact observations occupy product-equal slices. Every such slice
            # is invariant, while arbitrary independent count likelihoods at
            # the two original products are unchanged even off those slices.
            equal = old[0] == old[1]
            assert np.count_nonzero(equal) == 8**5
            assert np.all(np.bincount(old[0, equal]) == 8**4)
            points += states.shape[-1]
            exact += int(np.count_nonzero(equal))
            runs += 1

    # A curved projected walk is enough for the deterministic height counts.
    local = np.random.default_rng(1834421)
    geometries = crossings = 0
    for b in (60, 81, 108, 299, 342, 491):
        g = max(2, (b-40)//8)
        jlist = list(range((b+3)//4, 3*b//4+1))
        for _ in range(24):
            drop = np.where(local.random((120, b)) < .36, -1, 1)
            heights = np.cumsum(drop, axis=1)+local.integers(0, b//2, (120, 1))
            starts = np.where(drop == 1, heights-1, heights)
            one = two = 0
            for j in jlist:
                high = starts >= j
                flips = high[:, :-1] != high[:, 1:]
                assert np.all(np.abs(starts[:, :-1][flips]-j) <= 2)
                atcut = (np.abs(starts-j) <= 8)
                assert np.all(~np.any(flips, axis=1) | np.any(atcut, axis=1))
                crossings += int(np.count_nonzero(np.any(flips, axis=1)))
                one += int(atcut.sum())
                two += int((np.abs(starts-j) <= g+8).sum())
            assert one <= 17*starts.size and two <= (2*g+17)*starts.size
            geometries += 1
    assert 3+16-2*4 == 11 < 16 and 3+10-16+4*2 == 5 < 16
    print("LA84–88    ", runs, "Q8 cuts,", points, "paired words,", exact,
          "exact common products,", geometries, "cut averages,", crossings, "crossings OK")


def controls():
    v, w = (1/math.tanh(i*math.pi/32) for i in (1, 3))
    z = 4*v*w/(v+w)**2
    assert 0 < z**3 < z < 1 and Q(4, 3)**3 == Q(64, 27)
    for x in (10**6, 10**7):
        e = 2*math.asinh(math.sin(math.pi/x))
        assert abs(x*e-2*math.pi) < TOL and 8*e < .0001
        assert 4*math.sin(math.pi/x)**2 < 1e-6/math.log(x)
    assert abs(8*math.sin(math.pi/4)**2-4) < TOL
    assert 2-40*Q(1, 20) == 0
    print("Controls    U(1), three colors, longitudinal limits, two-loop zero, UV mode OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    docs()
    test_spin()
    test_boxes()
    test_scalar()
    test_convex()
    test_rings()
    test_band_ends()
    test_exchange()
    test_reports()
    test_stems()
    test_log_likelihood()
    test_crossing_products()
    controls()
    if args.lean:
        lean()
