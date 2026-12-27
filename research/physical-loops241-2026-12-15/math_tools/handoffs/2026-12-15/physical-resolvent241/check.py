"""Finite checks for RSV. No data files, network access or production sampling."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.environ.get("VERIFIED_CORE", here.parents[3] / "VerifiedCore"))
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Resolvent241\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Resolvent241\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 57
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


errors = []
slack = []


def check(x, y, tol=5e-10):
    e = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    errors.append(float(e))
    assert e <= tol, e


def bound(x, y, tol=3e-10):
    e = np.max(np.asarray(x) - np.asarray(y))
    slack.append(float(e))
    assert e <= tol, e


def sv(a):
    return np.linalg.svd(a, compute_uv=False)


def op(a):
    return sv(a)[0]


def finite_geometry(active=False):
    # The x-mouth of column j starts at j*step. The open time interval uses
    # both full end rows and the shortest x-gaps compatible with its mouths.
    faces = mouths = cells = ends = corners = layouts = 0
    for n, q, w, h in product((2, 3, 5), (2, 4, 6), (1, 2, 3), (1, 2, 4)):
        layouts += 1
        width = 1+(n+h) % 2 if active else 2
        start = width+1
        step = n*(w+1)+start+(0 if active else 2)
        T, N = step*q, n*h+(1+(n+w) % 3 if active else 0)
        if active:
            assert T-n*q*w == q*(n+1+width)
        periods = [start+i*(w+1)+j*step for j in range(q) for i in range(n)]
        assert all(a+w < b for a, b in zip(periods, periods[1:] + [periods[0]+T]))

        def quadrant(x, t):
            j, r = divmod(x % T, step)
            i = (t % N)//h
            if i >= n:
                return ("outside", n, None)
            lo = start+i*(w+1)
            if lo <= r < lo+w:
                return ("rectangle", i, j)
            return ("column", i, (j+int(r >= lo+w)) % q)

        def edge(x, t, a):
            j, r = divmod(x % T, step)
            i, s = divmod(t % N, h)
            if active and t % N in (0, n*h) and a != 1:
                return ("fixed", None, None, x % T, t % N, a)
            if i >= n:
                return ("outside", -1, None, x % T, t % N, a)
            lo, hi = start+i*(w+1), start+i*(w+1)+w
            if s == 0 and a != 1:
                if (a == 0 and r < width) or (a != 0 and 0 < r < width):
                    return ("mouth", j, None, x % T, t % N, a)
                return ("fixed", None, None, x % T, t % N, a)
            if (lo <= r < hi if a == 0 else lo < r < hi):
                return ("inside", None, (j, i), x % T, t % N, a)
            owner = (j+int(r >= hi)) % q
            side = "end" if a != 0 and r in (lo, hi) else "block"
            return (side, owner, None, x % T, t % N, a)

        for x, t in product(range(T), range(N)):
            # Every staggered corner gives a fixed yz face and a 1:1:2 split.
            if t % h == 0 and t <= n*h:
                quad = [quadrant(x-i, t-j) for i, j in product(range(2), repeat=2)]
                if len(set(quad)) == 3:
                    assert all(edge(x, t, a)[0] == "fixed" for a in (2, 3))
                    assert sorted(quad.count(v) for v in set(quad)) == [1, 1, 2]
                    assert sum(v[0] == "rectangle" for v in quad) == 1
                    corners += 1
            for a, b in combinations(range(4), 2):
                face = [edge(x, t, a), edge(x, t, b),
                        edge(x+(a == 0), t+(a == 1), b),
                        edge(x+(b == 0), t+(b == 1), a)]
                faces += 1
                mouths += any(z[0] == "mouth" for z in face)
                box = {z[2] for z in face} - {None}
                # A one-by-one xt plaquette belongs to the rectangle even
                # though all four edges are given. There is no internal bond.
                if (w == h == 1 and (a, b) == (0, 1) and t < n
                        and x % step == start+t*2):
                    assert not box and all(v[0] in ("end", "fixed") for v in face)
                    box = {(x//step, t)}
                if not box:
                    assert len({z[1] for z in face} - {None}) <= 1, face
                    continue
                cells += 1
                assert len(box) == 1
                j, i = next(iter(box))
                lo = j*step + start+i*(w+1)
                for tag, owner, _, xx, tt, axis in face:
                    if tag == "inside":
                        continue
                    if tag == "fixed":
                        assert tt in (i*h, (i+1)*h % N) and axis != 1
                        assert lo <= xx <= lo+w-int(axis == 0)
                    else:
                        assert tag == "end" and xx in (lo, lo+w)
                        assert axis != 0 and tt//h == i
                        assert owner == (j+int(xx == lo+w)) % q
                        ends += 1
    assert corners == 4*sum(n*q for n, q in product((2, 3, 5), (2, 4, 6)))*9
    print("open time" if active else "closed time", "layouts", layouts,
          "staggered faces", faces, "mouth faces", mouths, "interiors", cells,
          "end incidences", ends, "corner faces", corners)


def polar(k, r, scales=None):
    a, b = scales if scales is not None else (np.ones(len(k)),)*2
    scale = np.outer(a, b)
    u, s, v = np.linalg.svd(k*scale)
    tail = s[r:]
    x = np.sqrt((u[:, r:]**2) @ tail)
    y = np.sqrt(tail @ (v[r:]**2))
    e = np.outer(x, y)/scale
    h = (u[:, :r]*s[:r]) @ v[:r]/scale + e
    bound(k, h)
    bound(h, k+2*e)
    if scales is None:
        check(op(e), tail.sum())
    bound(sv(h)[r+1:].sum(), 0.)
    return h, e


def spectrum_tests(s, r):
    # Exact primitive integral up to the zero of J(t)-r. No quadrature.
    if r == 0:
        z = np.pi/2*s.sum()
    elif r >= len(s):
        z = 0.
    else:
        a, b = 0., np.linalg.norm(s)*2
        for _ in range(75):
            t = (a+b)/2
            j = (s**2/(s**2+t*t)).sum()
            if j > r:
                a = t
            else:
                b = t
        z = (s*np.arctan(b/s)).sum()-r*b
    bound(.5*s[2*r:].sum(), z)
    bound(z, np.pi/2*s[r:].sum())


def random_arm(rng, d):
    # Observed corner states a,b have size two. Complement c has size two.
    # Strictly positive, nonsymmetric single-bottom kernels, symmetric PSD sum.
    kernels, complements, corners = [], [], []
    for a, b in product(range(2), repeat=2):
        k = rng.uniform(.05, 1, (d, d))
        l = rng.uniform(.05, 1, (2, 2))
        corners.extend([(a, b), (b, a)])
        kernels.extend([k, k.T])
        complements.extend([l, l.T])
    for a in range(2):
        corners.append((a, a))
        kernels.append(5*d*(np.eye(d)+.03))
        complements.append(np.eye(2)+.03)
    C = np.array(corners)
    K, B = np.array(kernels), np.array(complements)

    def lift(ks):
        L = np.zeros((2, 2*d, 2, 2*d))
        for (a, b), k, l in zip(C, ks, B):
            L[a, :, b] += np.kron(k, l)
        return L.reshape(4*d, 4*d)

    B /= op(lift(K))
    G = lift(K)
    check(G, G.T)
    eig = np.linalg.eigvalsh(G)
    assert eig[0] > 0
    check(eig[-1], 1.)
    return C, K, B, lift, G


def reduced(C, K, B, r, p=1):
    out = np.zeros((2, 2, 2, 2))
    for (a, b), k, l in zip(C, K, B):
        tail = sv(k)[r:]
        out[a, :, b] += (np.linalg.norm(tail, ord=p) if tail.size else 0.)*l
    return out.reshape(4, 4)


def joint(C, K, B, V, Z):
    d = len(K[0])
    T = V.reshape(2, d, 2, 2, d, 2)
    vals = []
    for i, (a, b) in enumerate(C):
        for j, (c, e) in enumerate(C):
            if b != e:
                continue
            weight = np.einsum("lirj,ij->lr", T[a, :, :, c], B[i] @ B[j].T)
            block = np.einsum("lr,lm,rm->mlr", weight, K[i], K[j])
            vals.append(block.reshape(d, d*d))
    return np.array(vals)/Z


def info(p):
    return np.log((p*p.sum(axis=(1, 2), keepdims=True)) /
                  (p.sum(axis=1, keepdims=True)*p.sum(axis=2, keepdims=True)))


def rank_domination(p, q, rank):
    # p has mass one, q dominates p without division by q's mass.
    bound(p, q)
    left, right = q.sum(axis=2, keepdims=True), q.sum(axis=1, keepdims=True)
    z = q/np.sqrt(left*right)
    u, s, v = np.linalg.svd(z, full_matrices=False)
    bound(s[:, 0], 1.)
    bound(s[:, rank:].sum(), 0.)
    a = np.sqrt(np.einsum("fij,fj->fi", u**2, s)*left[:, :, 0])
    b = np.sqrt(np.einsum("fij,fi->fj", v**2, s)*right[:, 0])
    mass = q.sum(axis=(1, 2), keepdims=True)
    bound(q/mass, a[:, :, None]*b[:, None, :]/mass)
    bound(a.sum(axis=1)*b.sum(axis=1)/mass[:, 0, 0], rank)
    bound((p*np.exp(info(p)/2)).sum(), np.sqrt(rank*q.sum()))


def arm_checks(rng):
    count = shifted = comp = entries = resolver = 0
    for d, rep in product((2, 3, 5), range(16)):
        C, K, B, lift, G = random_arm(rng, d)
        # Compose the two open arms BEFORE summing over the common bottom.
        pairs = [(i, j) for i, j in product(range(len(K)), repeat=2) if C[i, 1] == C[j, 0]]
        C2 = np.array([[C[i, 0], C[j, 1]] for i, j in pairs])
        K2 = np.array([K[i] @ K[j] for i, j in pairs])
        B2 = np.array([B[i] @ B[j] for i, j in pairs])
        for r1, r2 in ((0, 0), (1, 0), (0, 1), (1, 1), (1, 2)):
            for p1, p2, p0 in ((2, 2, 1), (1, np.inf, 1), (np.inf, np.inf, np.inf)):
                bound(reduced(C2, K2, B2, r1+r2, p0),
                      reduced(C, K, B, r1, p1) @ reduced(C, K, B, r2, p2))
                comp += 1
        powers = (1, 3, 8, 21)
        for r in range(d+1):
            for k in K:
                spectrum_tests(sv(k), r)
                resolver += 1
            scales = [(np.exp(rng.normal(size=d)), np.exp(rng.normal(size=d))) for k in K]
            for factors in ([None]*len(K), scales):
                H, E = map(np.array, zip(*(polar(k, r, v) for k, v in zip(K, factors))))
                A, U = lift(E), lift(H)
                compressed = reduced(C, K, B, r)
                if factors is not scales:
                    bound(op(A), op(compressed))
                else:
                    shifted += 1
                bound(op(U), 1+2*op(A))
                prev, prevZ = np.inf, np.inf
                for m in powers:
                    V = np.linalg.matrix_power(G, m)
                    Z = np.trace(G @ G.T @ V)
                    p = joint(C, K, B, V, Z)
                    q = joint(C, H, B, V, Z)
                    entries += p.size
                    check(p.sum(), 1.)
                    check(q.sum(), np.trace(U @ U.T @ V)/Z)
                    rank_domination(p, q, (r+1)**2)
                    a2 = np.trace(A @ A.T @ V)
                    bound(a2, prev)
                    bound(Z, prevZ)
                    prev, prevZ = a2, Z
                    e = np.sqrt(a2/Z)
                    bound(e, op(A)*np.sqrt(np.trace(V)/Z))
                    bound(q.sum(), (1+2*e)**2)
                    tilted = p*np.exp(2*rng.normal(size=p.shape))
                    tilted /= tilted.sum()
                    kl = (tilted*np.log(tilted/p)).sum()
                    bound((tilted*info(tilted)).sum(), kl+2*np.log((r+1)*(1+2*e)))
                    count += 1
    print("two-arm tests", count, "joint entries", entries, "positive rescalings", shifted,
          "block inequalities", comp, "resolvent integrals", resolver)


def central_checks(rng):
    cases = entries = windows = 0
    comparisons = scalar = 0
    for d, r in product((2, 3, 4), range(3)):
        C, K, B, lift, G = random_arm(rng, d)
        H, E = map(np.array, zip(*(polar(k, r) for k in K)))
        U, A = lift(H), lift(E)
        # Each outer modified arm is followed by one completely unmodified arm.
        pairs = [(i, j) for i, j in product(range(len(K)), repeat=2)
                 if C[i, 1] == C[j, 0]]
        C2 = np.array([[C[i, 0], C[j, 1]] for i, j in pairs])
        K2 = np.array([K[i] @ K[j] for i, j in pairs])
        B2 = np.array([B[i] @ B[j] for i, j in pairs])
        D2 = np.array([H[i] @ K[j] for i, j in pairs])
        for m in (2, 6):
            V = np.linalg.matrix_power(G, m)
            Z = np.trace(G @ G @ G @ G @ V)
            p = joint(C2, K2, B2, V, Z)
            q = joint(C2, D2, B2, V, Z)
            check(p.sum(), 1.)
            check(q.sum(), np.trace(U @ G @ G @ U.T @ V)/Z)
            rank_domination(p, q, (r+1)**2)
            bound(np.sqrt(q.sum()), 1+2*np.sqrt(np.trace(A @ G @ G @ A.T @ V)/Z))
            entries += p.size
            cases += 1
        vals, vecs = np.linalg.eigh(G)
        energy = -np.log(vals)
        for Y in (A, U):
            matrix = vecs.T @ Y @ vecs
            previous = np.inf
            for a, z in ((0, 1), (1, 1), (2, 3), (4, 9), (8, 12)):
                value = np.trace(Y @ np.linalg.matrix_power(G, a) @ Y.T @
                                 np.linalg.matrix_power(G, z))
                check(value, (vals**z) @ (matrix**2) @ (vals**a))
                bound(value, previous)
                previous = value
                if not a:
                    continue
                for s in {1, min(a, z)}:
                    W = np.linalg.matrix_power(G, s)
                    ds = np.sqrt(W.diagonal())
                    N = ds @ G @ ds
                    bound(1., N)
                    bound(N, W.trace())
                    bound(np.sqrt(value), ds @ Y @ ds)
                    weights = ds.reshape(2, d, 2)
                    # Normalize the one-arm comparison measure explicitly.
                    ext = np.array([weights[i] @ l @ weights[j].T
                                    for (i, j), l in zip(C, B)])
                    law = ext*K/N
                    check(law.sum(), 1.)
                    repl = H if Y is U else E
                    check((law*(repl/K)).sum(), ds @ Y @ ds/N)
                    norm = np.trace(W @ G)
                    rec = W.reshape(2, d, 2, 2, d, 2)
                    corr = np.array([np.einsum("lirj,ij->lr", rec[i, :, :, j], l)
                                     for (i, j), l in zip(C, B)])
                    true = corr*K/norm
                    check(true.sum(), 1.)
                    bound(true*norm/N, law)
                    bound(.5*np.abs(law-true).sum(), 1-norm/W.trace())
                    check((true*(ext/corr)*(repl/K)).sum()*norm/N, (law*(repl/K)).sum())
                    scalar += 1
                for cutoff in (1.e-5, .1, .5, 1.5):
                    low = energy <= cutoff
                    bound(low.sum(), np.exp(cutoff)*np.trace(G))
                    core = (matrix[low][:, low]**2).sum()
                    tail = 2*np.trace(G)*np.exp(-cutoff*(min(a, z)-1))*op(Y)**2
                    bound(value, core+tail)
                    windows += 1
                    short = a//2
                    heated = (vals**short) @ (matrix**2) @ (vals**short)
                    bound(value, core+np.exp(-cutoff*(min(a, z)-short))*heated)
                    comparisons += 1
    print("central segments", cases, "central entries", entries, "energy windows", windows,
          "heated bounds", comparisons, "scalar lifts", scalar)


def dual_checks(rng):
    # The full 2x2 optimum can be computed with no numerical optimizer.
    count = interior = edge = 0
    for nf, _ in product((1, 2, 4, 7), range(80)):
        p = np.exp(rng.normal(size=(nf, 2, 2)))
        p /= p.sum()
        k = 1.5*rng.normal(size=p.shape)
        delta = k[:, 0, 0]+k[:, 1, 1]-k[:, 0, 1]-k[:, 1, 0]
        slack = np.zeros_like(k)
        for i, a in enumerate(delta):
            j = int(a > 0)  # the two cells whose residuals must sum to |a|
            z = (abs(a)+np.log(p[i, 1, 1-j]/p[i, 0, j]))/2
            if 0 < z < abs(a):
                interior += 1
            else:
                edge += 1
            z = np.clip(z, 0., abs(a))
            slack[i, 0, j] = z
            slack[i, 1, 1-j] = abs(a)-z
        phi = k+slack
        check(phi, phi[:, :1, :]+phi[:, :, :1]-phi[:, :1, :1])
        tilt = p*np.exp(slack)
        cost = np.log(tilt.sum())
        tilt /= tilt.sum()
        swapped = tilt.copy()
        for i, a in enumerate(delta):
            j = int(a > 0)
            b = min(tilt[i, 0, j], tilt[i, 1, 1-j])
            swapped[i] += np.sign(a)*b*np.array([[1., -1.], [-1., 1.]])
        check(swapped.sum(axis=1), tilt.sum(axis=1))
        check(swapped.sum(axis=2), tilt.sum(axis=2))
        bound(0., swapped)
        check(cost, ((swapped-tilt)*k).sum()-(tilt*np.log(tilt/p)).sum())
        count += 1
    print("one-arm primal/dual pairs", count, "interior optima", interior, "end optima", edge)


def dtc(p):
    d = (p.ndim-1)*np.log(p)
    for axis in range(p.ndim):
        d = d-np.log(p.sum(axis=axis, keepdims=True))
    return d


def parity(p):
    q = p.ndim
    return p.transpose(tuple(range(0, q, 2))+tuple(range(1, q, 2))).reshape(
        4**(q//2), 4**(q//2))


def cycle_checks(rng):
    trials = entries = 0
    for q, n, trial in product((2, 4, 6), (2, 3, 5), range(12)):
        # One value of the observed rows. Each vertex is A_j=(C_j,H_j).
        a = np.indices((4,)*q).reshape(q, -1)
        code = (2**np.arange(q)[::-1]) @ (a//2)
        p = np.ones(a.shape[1])
        u = np.ones_like(p)
        R = 1
        for j in range(q):
            v = rng.uniform(.1, 2., 4)
            p *= v[a[j]]
            u *= v[a[j]]
            for i in range(n):
                k = rng.uniform(.25, 2., (3, 3))
                r = int((i+j+trial) % (q*n+1) == 0) if trial % 3 else 0
                h, _ = polar(k, r)
                L = rng.integers(0, 3, 4)[a[j]]
                J = rng.integers(0, 3, 4)[a[(j+1) % q]]
                p *= k[L, J]
                u *= h[L, J]
                R *= r+1
        u /= p.sum()
        p /= p.sum()
        ap = p.reshape((4,)*q)
        pp = parity(ap)
        uq = parity(u.reshape(ap.shape))
        rank_domination(pp[None], uq[None], R)
        check(parity(dtc(ap)), info(pp[None])[0])
        dA = dtc(ap).ravel()
        C = np.bincount(code, weights=p)
        dC = dtc(C.reshape((2,)*q)).ravel()
        cond = np.bincount(code, weights=p*dA)/C
        bound(dC, cond)
        bound(C @ np.exp(dC/2), p @ np.exp(dA/2))
        bound(p @ np.exp(dA/2), np.sqrt(R*u.sum()))
        # Arbitrary tilt of the smaller table, with the original expansion kernel.
        sig = C*np.exp(rng.normal(size=len(C)))
        sig /= sig.sum()
        bound(sig @ dC, np.log(R*u.sum())+2*sig @ np.log(sig/C))
        trials += 1
        entries += p.size
    print("even cycles", trials, "expanded samples", entries)


def holder_checks(rng):
    count = nproducts = 0
    for d, q, n, trial in product((2, 3), (2, 4, 6), (2, 4), range(8)):
        C, K, B, lift, G = random_arm(rng, d)
        lengths = rng.integers(1, 4, n*q)
        holder = np.trace(np.linalg.matrix_power(G, sum(lengths)))
        exact = holder
        M = np.eye(len(G))
        for delta in lengths:
            # Independently rotate the modified arm in the full wall space.
            H, E = map(np.array, zip(*(polar(k, int(rng.integers(0, d))) for k in K)))
            J, A = lift(H), lift(E)
            # The same orthogonal relabelling leaves op norm unchanged.
            perm = rng.permutation(len(G))
            J = J[perm][:, perm]
            M = M @ J @ np.linalg.matrix_power(G, int(delta))
            exact *= op(J)
            holder *= 1+2*op(A)
            nproducts += 1
        bound(np.trace(M)/exact, 1.)
        bound(exact/holder, 1.)
        count += 1
    print("Holder traces", count, "insertions", nproducts)


def endpoint_checks():
    # Y consists of two correlated bits. A shared label biases the observed
    # part of each inner row. The missing q bits per row have noisy parity U,
    # where U is the first bit of Y. Deleting any column erases this parity.
    cases = samples = projections = 0
    for m, q, rho in product((1, 2, 3), (2, 3, 4), (.25, .7, .95, .999)):
        size = 2**m
        words = np.arange(size)
        bits = (words[:, None] >> np.arange(m)) & 1
        label = np.array([1., 2.])/3.
        disagree = np.array([.002, .007])
        y = np.array([1-disagree, disagree, disagree, 1-disagree]).T/2
        bias = np.array([.14, .71])

        def row_mass(prob):
            return np.prod(np.where(bits, prob, 1-prob), axis=-1)

        observed = np.stack([row_mass(value) for value in bias])
        py = label @ y
        yz = (y.T*label) @ observed
        qyz = py[:, None]*row_mass(label @ bias)
        shape = (4, size)+(size,)*q
        # Column words, each a string of m bits, share these bit positions.
        parity_words = np.bitwise_xor.reduce(np.indices((size,)*q), axis=0)
        response = (1+rho*(1-2*bits[parity_words])).prod(axis=-1)
        # Flipping just one word changes every row parity, including for even q.
        opposite = np.flip(response, axis=0)
        p = yz.reshape((4, size)+(1,)*q) * np.stack(
            [response, response, opposite, opposite])[:, None]/size**q
        ref = np.broadcast_to(qyz.reshape((4, size)+(1,)*q)/size**q, shape)
        check(p.sum(), 1.)
        check(ref.sum(), 1.)
        check(ref.reshape(4, -1).sum(axis=1), py)
        indices = np.indices((size,)*(q+1)).reshape(q+1, -1)
        for position in range(m):
            code = (2**np.arange(q+1)) @ ((indices >> position) & 1)
            check(np.bincount(code, weights=p.sum(axis=0).ravel()),
                  np.bincount(code, weights=ref.sum(axis=0).ravel()))
        axes = tuple(range(2, 2+q))
        pz = p.sum(axis=axes, keepdims=True)
        qz = ref.sum(axis=axes, keepdims=True)
        check(pz.squeeze(), yz)
        score = (q-1)*np.log(p/pz)
        score_ref = (q-1)*np.log(ref/qz)
        change = (q-1)*np.log(p/ref)+np.log(pz/qz)
        caps = []
        for axis in axes:
            pm = p.sum(axis=axis, keepdims=True)
            qm = ref.sum(axis=axis, keepdims=True)
            check(pm, pz/size**(q-1))
            bound(pm, 4**m*qm)
            score -= np.log(pm/pz)
            score_ref -= np.log(qm/qz)
            change -= np.log(pm/qm)
            caps.append(4**m*qm)
            projections += 1
        check(score_ref, 0.)
        check(score-score_ref, change)
        binary_kl = ((1+rho)*np.log1p(rho)+(1-rho)*np.log1p(-rho))/2
        check((p*score).sum(), m*(q-1)*binary_kl)

        # Add an outlier to a subprobability, clip every projected density
        # in turn and verify both common dominance and the total mass loss.
        sub = .91*p
        sub[(1,)+(0,)*(1+q)] += .025
        initial = sub.sum()
        loss = sum(np.maximum(sub.sum(axis=a, keepdims=True)-cap, 0.).sum()
                   for a, cap in zip(axes, caps))
        for axis, cap in zip(axes, caps):
            sub *= np.minimum(1., cap/sub.sum(axis=axis, keepdims=True))
        assert sub.sum() < initial
        bound(initial-sub.sum(), loss)
        for axis, cap in zip(axes, caps):
            bound(sub.sum(axis=axis, keepdims=True), cap)
        cases += 1
        samples += p.size
    for d in (2, 5, 9, 17):
        pair = np.eye(d)/d
        separate = np.outer(pair.sum(axis=0), pair.sum(axis=1))
        check((pair/separate).max(), d)
    print("correlated end pairs", cases, "entries", samples, "deletions", projections)


def anchored_checks(rng):
    # Original finite transfer on a whole time circle. Compare its true
    # two-end law with the product law only on the interior of the interval.
    cases = rows = 0
    for dim, k, j, p in product((2, 5, 9), (5, 7, 11), (1, 2, 3), (2, 3, 5)):
        S = rng.uniform(.1, 1., (dim, dim))
        S = np.eye(dim)+S @ S.T/dim
        S /= op(S)
        roots, vec = np.linalg.eigh(S)
        energy = -k*np.log(roots)
        N = 4*k
        assert p*j < N
        w = roots**N
        w /= w.sum()
        law = np.linalg.matrix_power(S, N)
        Z = law.trace()
        pi = law.diagonal()/Z
        v = vec*np.sqrt(w)/np.sqrt(pi[:, None])
        check((v*v).sum(axis=1), 1.)
        check(v.T @ (pi[:, None]*v), np.diag(w))
        dist2 = ((v[:, None]-v[None, :])**2).sum(axis=2)
        pair = np.linalg.matrix_power(S, j)*np.linalg.matrix_power(S, N-j).T/Z
        end = np.linalg.matrix_power(S, p*j)*np.linalg.matrix_power(S, N-p*j).T/Z
        check(end.sum(axis=1), pi)
        bound((pair*dist2).sum(), 4*(j/k)*(w @ energy))
        for B in (.25, 1., 5., 9.):
            M = v**2 @ np.minimum(-np.log(w), B)
            log_test = M[:, None]-8*B*dist2-np.log(8*np.e)
            Fxy = np.exp(log_test)
            bound(Fxy @ pi, 1.)
            ball = (dist2[:, None, :] <= dist2[:, :, None]) @ pi
            bound(ball, 4*np.e*np.exp(4*B*dist2-M[:, None]))
            # Anchor only the left endpoint. No transition to the last
            # endpoint is included in the product of test functions.
            m = p-1
            leaf = np.linalg.matrix_power(Fxy*pi, m).sum(axis=1)
            bound((end*leaf[:, None]).sum(), 1.)
            expectation = m*(pair*log_test).sum()
            H = -w @ np.log(w)
            eps = w @ np.maximum(-np.log(w)-B, 0.)
            bound(m*(H-eps-32*B*(j/k)*(w @ energy)-np.log(8*np.e)), expectation)
            rows += dim
            cases += 1
    print("anchored chain tests", cases, "row bounds", rows)


def heated_trace_checks(rng):
    # Circulant thermal transfer with an exact zero mode (even dimension).
    # The trial rules are related by the same cyclic shifts as the rectangles.
    cases = insertions = halves = 0
    for dim, p, q, T, a in product((4, 6, 8), (2, 3, 5), (2, 4), (9, 10), (0, 1, 3)):
        step = (np.eye(dim)+np.roll(np.eye(dim), 1, axis=0))/2
        S = .85*(step @ step.T)+.15*np.ones((dim, dim))/dim
        roots, vec = np.linalg.eigh(S)
        assert abs(roots[0]) < 1.e-12 and roots[1] > 1.e-8
        roots[0] = 0.

        def thermal(length):
            if not length:
                return np.eye(dim)
            return (vec*roots**length) @ vec.T

        g = 2
        z = T-2*g-a
        scales = rng.uniform(.45, 1.65, (2, dim))
        U, _ = polar(np.linalg.matrix_power(S, g), 1, scales)
        heat = thermal(z/2) @ U @ thermal(a/2)
        weighted = np.trace(U @ np.linalg.matrix_power(S, a) @ U.T @
                            np.linalg.matrix_power(S, z))
        check(weighted, (heat**2).sum())
        norm = op(heat)
        bound(norm, np.sqrt(weighted))
        lengths = (T-2*g)//2+rng.integers(1, 4, p*q)
        L = p*q*g+sum(lengths)
        residual = L-p*q*T//2
        assert residual >= 1
        orig = changed = np.eye(dim)
        for i, delta in enumerate(lengths):
            arm = np.roll(U, (i % p, i % p), axis=(0, 1))
            heated = thermal(z/2) @ arm @ thermal(a/2)
            check(op(heated), norm)
            rest = delta-(a+z)/2
            assert rest > 0.
            orig = orig @ (arm/norm) @ np.linalg.matrix_power(S, int(delta))
            changed = changed @ (heated/norm) @ thermal(rest)
            insertions += 1
            halves += int(rest % 1 != 0.)
        check(orig.trace(), changed.trace())
        bound(changed.trace(), thermal(residual).trace())
        cases += 1
    print("redistributed traces", cases, "insertions", insertions, "half-step gaps", halves)


def parameter_checks():
    rounded = widths = choices = windows = 0
    for A, T, ratio, extra in product((1, 3, 8), (4, 7, 32), (4, 5, 16, 63, 100), (0, 1, 7)):
        n = A*T*ratio+extra
        L = n//A
        for k in (3*n+1, 7*n+3, 100*n+13):
            j = (4*k)//n
            if (4*k) % n:
                assert (n-1)*j < 4*k and 4*k-(n-1)*j > j
                rounded += 1
        for q, d in product((2, 4, 10), (F(1, 16), F(2, 3), F(5), F(17))):
            p = min(A*L//2, int(F(L, 2*q)/d))
            if p >= 2:
                assert 4*p <= 2*n and 2*p*q*d <= L
                widths += 1
        p = q = 2*isqrt(L//(4*T))
        assert p >= 2 and 4*p <= 2*n and p*q*T <= L
        factor = (1-F(1, p))*(1-F(1, q))
        assert (L*(1-factor))**2 <= 16*L*T
        choices += 1
    for T, p, q, extra in product((4, 7, 32), (2, 3, 7, 12), (2, 4, 6, 16), (0, 1, 7)):
        L = 16*T*p*q+extra
        sharp = 2*(L//(2*p*q))
        assert L-p*q*sharp//2 >= F(L, 2)
        for g in (F(1, 4), F(T, 8), F(T, 2)-F(1, 8)):
            span = F(sharp, 2)-g
            assert L >= 16*T and 2*T-g >= T
            assert span >= F(L, 4*p*q) and span-T >= F(L, 8*p*q)
            windows += 1
    print("nondivisible cases", rounded, "fixed widths", widths, "p=q choices", choices,
          "fixed energy-window lengths", windows)


def binary_model():
    # Direct sums at rational single-plaquette weights. The full torus has
    # only the product-one constraint among the Abelian plaquette signs.
    exact = geom = 0
    for size in (4, 6, 8, 10):
        states = [z for z in product((-1, 1), repeat=size) if np.prod(z) == 1]
        for x in (F(1, 3), F(2, 3), F(4, 5), F(8, 9)):
            wt = [(1+x)**z.count(1)*(1-x)**z.count(-1) for z in states]
            assert sum(wt) == (1+x**size)*2**(size-1)
            for area in range(1, size):
                mean = sum(w*(-1)**z[:area].count(-1) for z, w in zip(states, wt))/sum(wt)
                assert mean == (x**area+x**(size-area))/(1+x**size)
                assert mean >= x**area
                v = float(mean)
                mi = ((1+v)*np.log1p(v)+(1-v)*np.log1p(-v))/2
                bound(v*v/2, mi)
                exact += 1
    for jmax, d, h in product((1, 4, 9, 32), (.25, 1, 2), (.01, .125, .25)):
        j = np.arange(1, jmax+1)
        u = np.exp(-d*h*j)
        check((u*u).sum(), -np.expm1(-2*d*h*jmax)/np.expm1(2*d*h))
        if jmax <= 9:
            vals = np.array([u[np.array(v, dtype=bool)].prod()
                             for v in product((0, 1), repeat=jmax)])
            check(vals.sum(), np.prod(1+u))
        geom += 1
    # A second model has a rank-one unconditional transfer, independent of D.
    for d in (2, 3, 7):
        for eps in (F(1, 9), F(1, 23)):
            k = np.array([[[eps/d + (1-eps)*int((x+u-y) % d == 0)
                           for y in range(d)] for x in range(d)]
                          for u in range(d)], dtype=object)
            assert np.all(k.sum(axis=0)/d == F(1, d))
            for g in (1, 2, 5):
                m = np.eye(d, dtype=object)
                for t in range(g):
                    m = m @ k[t % d]
                z = (1-eps)**g
                assert np.all(m == (1-z)/d + z*np.roll(np.eye(d, dtype=object),
                                                 sum(range(g)) % d, axis=1))
    print("rational Abelian areas", exact, "geometric spectra", geom, "flat models", 18)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Run python3 -IB check.py [--lean] without optimization")
    rng = np.random.default_rng(24105)
    np.seterr(all="raise")
    finite_geometry()
    arm_checks(rng)
    cycle_checks(rng)
    holder_checks(rng)
    binary_model()
    central_checks(rng)
    dual_checks(rng)
    finite_geometry(active=True)
    endpoint_checks()
    anchored_checks(rng)
    heated_trace_checks(rng)
    parameter_checks()
    print("RSV maximum absolute residual %.5g, positive inequality excess %.5g" %
          (max(errors), max(0., max(slack))))
    if "--lean" in sys.argv[1:]:
        lean()
