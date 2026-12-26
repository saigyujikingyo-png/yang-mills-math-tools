"""NG207. Deterministic algebra and quadrature only, offline, no chain generation."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

for _thread_flag in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_thread_flag] = "1"

import numpy as np


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Lean -- Mathlib cache missing"
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    axioms = re.findall(r"'Reverse207\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms.extend((key, "") for key in re.findall(
        r"'Reverse207\.(\w+)' does not depend on any axioms", proc.stdout))
    src = path.read_text()
    declarations = re.findall(r"^theorem (\w+)", src, flags=re.MULTILINE)
    prints = re.findall(r"^#print axioms (\w+)", src, flags=re.MULTILINE)
    assert len(set(declarations)) == len(declarations) == len(axioms) == 40
    assert declarations == prints
    assert sorted(declarations) == sorted(k for k, _ in axioms)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in axioms)
    print("Lean 4.32.0 checked declarations", len(axioms))


def close(a, b, tol=2.e-9):
    assert np.allclose(a, b, rtol=tol, atol=tol), np.max(abs(np.asarray(a)-np.asarray(b)))


def positive(a, tol=2.e-9):
    close(a, a.T, tol)
    assert np.linalg.eigvalsh(a)[0] >= -tol


def rational():
    cases = 0
    for N in (8, 16, 32, 80, 144, 256):
        t = F(1, N*N)
        a = 1-F(1, N)
        for r, k in product((max(1, N//16), N//4, N), range(25)):
            z = F(k, 24)
            p, q = 1, 2*z-1
            terms = [p]
            for _ in range(r):
                p, q = q, 2*(2*z-1)*q-p
                terms.append(p)
            # Direct grouped double sum, then the two endpoints.
            double = 1-a**(2*r)
            double += 2*sum(a**j*(1-a**(2*(r-j)))*terms[j] for j in range(1, r))
            lhs = double/(1-a*a)*(1-a)**2/(1-a**r)**2
            rhs = (1+a**(2*r)-2*a**r*p)/(1-a**r)**2/(1+4*a*N*N*(1-z))
            assert lhs == rhs
            mass = 1/(1+N*N*(1-z))
            assert mass/4 <= lhs <= ((1+a**r)/(1-a**r))**2*mass
            assert lhs == 1 if z == 1 else lhs < 1 or r == 1
            cases += 1
        for i in range(100):
            x = F(i*i, 77)
            assert 1/(t+x/(1+x)) <= 1/(t+x)+1
            assert 1 <= 1/(t+x)+x
    print("Exact damped Chebyshev sums", cases, "scalar bounds", 1200)


def unit(rng, *shape):
    v = rng.normal(size=(*shape, 4))
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def mul(x, y):
    a, b = x[..., :1], y[..., :1]
    c, d = x[..., 1:], y[..., 1:]
    return np.concatenate((a*b-(c*d).sum(-1, keepdims=True),
                           a*d+b*c+np.cross(c, d)), axis=-1)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def sphere_pairs():
    rng = np.random.default_rng(207123)
    errors = []
    min_gain = 10.
    for _ in range(300):
        x, y, p, b = unit(rng, 4)
        a = -y+rng.uniform(0, 1/12)*p
        b *= rng.uniform(0, 5)
        vel = np.linalg.svd(np.stack([x, y]))[2][-1]
        close(vel @ x, 0)
        close(vel @ y, 0)

        def cost(t):
            u = np.cos(t)*x+np.sin(t)*vel
            v = np.cos(t/6)*y+np.sin(t/6)*vel
            return u @ (v+a)+b @ v

        d = .0003
        inc = (cost(d)+cost(-d)-2*cost(0))/(d*d)
        exact = 1/3-x@(y+a)-y@(x+b)/36
        assert exact >= 1/12
        min_gain = min(min_gain, exact)
        errors.append(abs(exact-inc))
    assert max(errors) < 2.e-7
    # Integrate the OTHER spin with a possibly vanishing field |y+a|.
    # a=alpha*e0, b=-b0*e0. y contributes its scalar coordinate z.
    # Compare a direct radial integral over x to I(t)=2*I_1(t)/t
    # via its power series, including the t=0 limit.
    probs = []
    residual = 0.
    tests = 0
    k = 180
    th = np.pi*np.arange(1, k+1)/(k+1)
    w, z = 2*np.sin(th)**2/(k+1), np.cos(th)
    for alpha, b0, beta in product((.979, 1., 1.015), (0., 2., 5.), (1., 8., 16., 32., 64.)):
        r = np.sqrt(1+alpha*alpha+2*alpha*z)
        t = r*beta
        direct = np.exp(np.outer(t, z)) @ w
        terms = np.ones(k)
        accum = terms.copy()
        for j in range(1, 210):
            terms *= (t*t)/(4*j*(j+1))
            accum += terms
        residual = max(residual, np.max(np.abs(direct/accum-1)))
        dens = w*np.exp(-beta*b0*(1+z))*direct
        probs.append(dens[r <= 1/24].sum()/dens.sum())
        tests += 1
    assert residual < 1.e-12
    print("Joint sphere Hessians", len(errors), "max error", max(errors),
          "least upward variation", min_gain, "pair quadratures", tests,
          "max radial relative error", residual, "max sampled small-staple mass", max(probs))


def lattice(shape):
    positions = list(product(*(range(v) for v in shape)))
    dims = len(shape)

    def move(x, i):
        return x[:i]+((x[i]+1) % shape[i],)+x[i+1:]

    links = [(a, i) for a in positions for i in range(dims)]
    lookup = {k: j for j, k in enumerate(links)}
    key = lambda a, i: lookup[(a, i)]
    plaquettes = []
    for a, i in links:
        for j in range(i+1, dims):
            plaquettes.append([key(a, i), key(move(a, i), j), key(move(a, j), i), key(a, j)])
    return positions, links, plaquettes, move


def geometry():
    rng = np.random.default_rng(20701)
    count, edges, tested = 0, 0, 0
    errors = []
    for shape in ((8, 4, 6, 4), (16, 4, 4, 6), (24, 6, 6, 6)):
        pos, links, cells, _ = lattice(shape)
        n = len(links)
        colors = [2*i+sum(a) % 2 for a, i in links]
        active = set(j for j, (a, i) in enumerate(links) if a[0] or not i)
        nb = {j: set() for j in active}
        faces = {j: [] for j in active}
        for cell in cells:
            assert len(set(colors[j] for j in cell)) == 4
            for j in set(cell) & active:
                faces[j].append(cell)
                others = (set(cell) & active)-{j}
                assert not (nb[j] & others)
                nb[j].update(others)
        assert min(map(len, nb.values())) >= 6 and max(map(len, nb.values())) == 18
        assert all(len(fs) == 6 for fs in faces.values())
        assert all(any(links[b][1] == links[j][1] for b in group) for j, group in nb.items())
        count += len(cells)
        edges += len(active)
        n0 = shape[0]//2
        support = {j for j, (a, i) in enumerate(links) if (a[0] == 0 and not i)
                   or (a[0] == 1 and i)}
        target = {j for j, (a, i) in enumerate(links) if a[0] == n0 and i}
        reached = support.copy()
        for k in range(n0):
            assert bool(reached & target) == (k == n0-1)
            reached |= set().union(*(nb[j] for j in reached))
        field = unit(rng, n)
        for idx in rng.choice(sorted(active), size=60, replace=False):
            j = int(rng.choice(sorted(nb[idx])))
            local = np.unique(np.asarray(faces[idx]+faces[j]), axis=0)
            common = np.array([c for c in local if idx in c and j in c])
            assert len(common) == 1

            def measured(x, y):
                field[idx], field[j] = x, y
                u, v, w, z = (field[local[:, k]] for k in range(4))
                return mul(mul(u, v), inv(mul(z, w)))[:, 0].sum()

            # Evaluate the multilinear extension at zero and the standard basis.
            q0 = np.zeros(4)
            bases = np.eye(4)
            a = np.array([measured(x, q0) for x in bases])
            b = np.array([measured(q0, y) for y in bases])
            rot = np.array([[measured(x, y) for y in bases] for x in bases])-a[:, None]-b
            close(rot.T @ rot, bases)
            assert max(np.linalg.norm(a), np.linalg.norm(b)) <= 5.00001
            x, y = unit(rng, 2)
            errors.append(abs(measured(x, y) - x @ a - y @ b - x @ rot @ y))
            tested += 1
    print("4d faces", count, "active links", edges, "actual Wilson pairs", tested,
          "max field decomposition error", max(errors))
    assert max(errors) < 1.e-12


def horizontal():
    rng = np.random.default_rng(207041)
    pos, links, _, move = lattice((4, 4, 4))
    src = np.array([pos.index(a) for a, i in links])
    end = np.array([pos.index(move(a, i)) for a, i in links])
    basis = np.eye(4)[1:]
    m = len(pos)
    n = len(src)

    def horiz(x):
        op = np.zeros((n, 4, m, 3))
        op[np.arange(n), :, src] = mul(basis[None, :, :], x[:, None, :]).transpose(0, 2, 1)
        op[np.arange(n), :, end] = -mul(x[:, None, :], basis[None, :, :]).transpose(0, 2, 1)
        a = op.reshape(4*n, 3*m)
        w = rng.normal(size=x.shape)
        w -= np.sum(w*x, axis=-1, keepdims=True)*x
        w = w.ravel()-a @ np.linalg.lstsq(a, w.ravel(), rcond=1.e-12)[0]
        w /= np.linalg.norm(w)
        close(a.T @ w, 0)
        return w.reshape(n, 4)

    ratios, errors = [], []
    for eps in (.001, .01, .2, 1.):
        for _ in range(12):
            x, g = unit(rng, n), unit(rng, m)
            v = x+eps*unit(rng, n)
            v /= np.linalg.norm(v, axis=1, keepdims=True)
            y = mul(mul(inv(g[src]), v), g[end])
            s, w = horiz(x), horiz(y)
            tw = mul(mul(g[src], w), inv(g[end]))
            grad = np.zeros((m, 3))
            for k, t in enumerate(basis):
                a = np.sum(s*mul(t, v)+x*mul(t, tw), axis=-1)
                b = -np.sum(s*mul(v, t)+x*mul(tw, t), axis=-1)
                np.add.at(grad[:, k], src, a)
                np.add.at(grad[:, k], end, b)
            amp = np.sum(np.sum((x-v)**2, axis=1) * np.sum(s*s+w*w, axis=1))
            ratios.append(np.sum(grad**2)/amp)
            d = rng.normal(size=(m, 3))
            d /= np.linalg.norm(d, axis=1, keepdims=True)

            def val(t):
                h = mul(np.column_stack((np.full(m, np.cos(t)), np.sin(t)*d)), g)
                return np.sum(s*mul(mul(h[src], y), inv(h[end]))+
                              x*mul(mul(h[src], w), inv(h[end])))

            step = .00002
            fd = (val(step)-val(-step))/(2*step)
            errors.append(abs(np.sum(grad*d)-fd))
    assert max(errors) < 2.e-8 and max(ratios) < 24
    print("Horizontal endpoint derivatives", len(errors), "max error", max(errors),
          "max gradient square divided by local electric cost", max(ratios))


def projection(probs, words, keep):
    if not keep:
        return np.outer(np.sqrt(probs), np.sqrt(probs))
    _, lab = np.unique(words[:, keep], axis=0, return_inverse=True)
    lab = lab.reshape(-1)
    r = np.sqrt(probs/np.bincount(lab, probs)[lab])
    return (lab[:, None] == lab[None, :])*np.outer(r, r)


def pin_chain(rng, m, q):
    words = np.array(list(product([-1, 1], repeat=m)))
    n = len(words)
    couplings = rng.uniform(.18, 1.3, size=m-1)
    field = rng.normal(size=m)*.45
    energy = (words[:, :-1]*words[:, 1:])@couplings+words@field
    p = np.exp(energy)/np.exp(energy).sum()
    blocks = [projection(p, words, [i for i in range(m) if i % q != c]) for c in range(q)]
    h = np.eye(n)
    ell = np.zeros_like(h)
    for j in range(m):
        ell += h-projection(p, words, [i for i in range(m) if i != j])
    src = np.sqrt(p)*(words[:, 0]-p@words[:, 0])
    last = projection(p, words, [m-1])
    return ell, blocks, src, last


def dilate(blocks):
    q = len(blocks)
    n = len(blocks[0])
    big = (q+1)*n
    eye = np.eye(n)
    R = -np.eye(big)
    R[:n, :n] = eye
    U = np.eye(big)
    for j, p in enumerate(blocks, start=1):
        seg = slice(j*n, (j+1)*n)
        a, b = U[:n].copy(), U[seg].copy()
        U[:n] = p@a + (eye-p)@b
        U[seg] = p@b + (eye-p)@a
    W = R @ U.T @ R @ U
    close(W @ W.T, np.eye(big))
    K = U[:n, :n].T @ U[:n, :n]
    return W, K


def damped(W, X, N, r):
    a = 1-1/N
    z = X.copy()
    for _ in range(r-1):
        z = X+a*(W @ z)
    return z*((1-a)/(1-a**r))


def lifts():
    rng = np.random.default_rng(207409)
    spent, checked, runs, breaches, branch = 0, 0, 0, 0, 0
    leak, err, safe = [], [], []
    for m, q, rep in product((3, 4, 5, 6), (2, 3), range(5)):
        l, blocks, c, y = pin_chain(rng, m, q)
        W, k = dilate(blocks)
        eye = np.eye(len(k))
        h = eye-k
        positive(2*q*l-h)
        positive(18*h-l @ np.linalg.inv(eye+l))
        positive(4*h-(eye-h) @ l @ (eye-h))
        baseline = y @ c
        a = np.zeros(len(W))
        a[:len(k)] = c
        cur, old, p = c, c, a
        for j in range(1, 16):
            p = W @ p
            t = (2*k-eye) @ cur
            prev, cur = cur, t if j == 1 else 2*t-old
            old = prev
            close(p[:len(k)], cur, 1.e-11)
            spent += 1
            delta = np.linalg.norm(y @ cur-baseline)
            if 2*q*j <= m-1:
                safe.append(delta)
            else:
                leak.append(delta)
                breaches += int(delta > .0001)
        z, v = np.linalg.eigh(k)
        theta = np.arccos(np.clip(2*z-1, -1, 1))
        for N, r in product((8, 32, 56), (2, 7, 21)):
            coef = 1-1/N
            filt = (1+coef**(2*r)-2*coef**r*np.cos(r*theta))/(1-coef**r)**2
            filt /= 1+4*coef*N**2*(1-z)
            first = a.copy()
            for d in (1, 2, 3):
                first = damped(W, first, N, r)
                diff = abs(first @ first - (filt**d) @ (v.T @ c)**2)
                err.append(diff)
                checked += 1
            if q == 2:
                res = c-blocks[0] @ c
                close(k @ res, 0.)
                close(c @ np.linalg.solve(eye+N*N*h, c),
                      (c-res) @ np.linalg.solve(eye+N*N*h, c-res) +
                      res @ res/(1+N*N))
                branch += 1
        runs += 1
    assert safe and max(safe) < 1.e-12 and breaches > 0
    print("Lifts", runs, "Chebyshev compressions", spent,
          "local projection error", max(safe), "beyond cone losses", breaches,
          "max beyond cone loss", max(leak), "first-block removals", branch,
          "power checks", checked, "max error", max(err))
    assert max(err) < 2.e-10

    # Longer Bernoulli chain. A single insertion is attached to the
    # first variable, so the bound applies before a color can touch the last.
    errs, upper = [], []
    for _ in range(4):
        _, blocks, c, y = pin_chain(rng, 8, 2)
        W, K = dilate(blocks)
        a = np.zeros(len(W))
        a[:len(K)] = c
        for r in (2, 3):
            b = damped(W, a, 16, r)
            errs.append(np.linalg.norm(y@(b[:len(K)]-c)))
            upper.append(b@b - (y@c)@(y@c))
    assert min(upper) > -1.e-10 and max(errs) < 1.e-11
    print("Short-cone averages", len(errs), "max projection error", max(errs))


def global_shift():
    # Finite square-gradient model with g independent across temporal layers
    # conditional on all spatial variables. No marginal derivative is dropped.
    rng = np.random.default_rng(207191)
    errors, gx, gy = [], [], []
    for m, ng, n, rep in product((2, 3, 5), (2, 3, 4), (8, 24, 64), range(5)):
        words0 = np.array(list(product([-1., 1.], repeat=ng)))
        g = np.tile(words0, (m, 1))
        loc = np.repeat(np.arange(m), len(words0))
        words = np.column_stack((loc, g))
        e = rng.normal(size=(m, ng))
        odds = np.tanh(e)
        conditional = ((1+odds[loc]*g)/2).prod(axis=1)
        px = rng.uniform(.1, 1., m)
        px /= px.sum()
        p = px[loc]*conditional
        sq = np.sqrt(p)
        J = (loc[:, None] == np.arange(m))*np.sqrt(conditional)[:, None]
        close(J.T @ J, np.eye(m))
        eye = np.eye(len(p))
        parts = [eye-projection(p, words, [j for j in range(ng+1) if j != i+1])
                 for i in range(ng)]
        A = sum((.3+.2*j)*P for j, P in enumerate(parts))
        close(A @ J, 0)
        # Multiplying a conditional innovation at time j by arbitrary spatial
        # coefficients does not spoil conditional orthogonality.
        noise = []
        for j, P in enumerate(parts):
            u = sq*(g[:, j]-odds[loc, j])*rng.normal(size=m)[loc]
            noise.append(u)
            close(P @ u, u)
            close(J.T @ u, 0.)
        slope = rng.normal(size=(m, ng))
        Dx = rng.normal(size=(m, m))
        Dx -= np.outer(Dx @ np.sqrt(px), np.sqrt(px))
        G = J @ Dx @ J.T+J @ slope @ np.array(noise)
        close(G @ J, J @ Dx)
        close(G @ sq, 0)
        H = A + G.T @ G
        S = rng.normal(size=(m, 3))
        S -= np.outer(np.sqrt(px), np.sqrt(px) @ S)
        forcing = rng.normal(size=3)
        C = J @ S + np.outer(noise[0], forcing)
        B = np.eye(m)+n*n*Dx.T @ Dx
        f = np.linalg.solve(B, S)
        M = eye+n*n*H
        ct = C-M @ J @ f
        pieces = [-np.outer(u, slope[:, j] @ Dx @ f)*n*n for j, u in enumerate(noise)]
        pieces[0] += np.outer(noise[0], forcing)
        close(sum(pieces), ct, 2.e-8)
        close(J.T @ ct, 0, 2.e-8)
        x = C.T @ np.linalg.solve(M, C)
        b = S.T @ f
        z = ct.T @ np.linalg.solve(M, ct)
        up = sum(cc.T @ np.linalg.solve(eye+n*n*A, cc) for cc in pieces)
        errors.append(np.linalg.norm(x-b-z))
        gx.append(np.linalg.eigvalsh(z)[-1])
        gy.append(np.linalg.eigvalsh(up-z)[-1])
        positive(x-b, 2.e-7)
        positive(up-z, 2.e-7)
    print("Full marginal identities", len(errors), "max error", max(errors),
          "largest hidden cost", max(gx), "largest saving vs posterior only", max(gy))
    assert max(errors) < 2.e-7 and min(max(gx), max(gy)) > .001


def maxwell():
    results = []
    for N, mu in product((8, 16, 32, 64, 128), (0., .008, .1, 1., 4.)):
        step = np.arange(1, N)
        off = -np.ones(N-2)
        A = (2+mu*mu)*np.eye(N-1)+np.diag(off, 1)+np.diag(off, -1)
        j = np.linalg.inv(A)
        y = j[0, -1]
        compare = j[0, N//2-1]**2/j[N//2-1, N//2-1]
        close(y, compare)
        angle = np.pi*step/N
        la = mu**2+4*np.sin(angle/2)**2
        R = np.linalg.solve(np.eye(N-1)+N*N*A, j)[0, 0]
        close(N*R, 2*np.sum(np.sin(angle)**2/(la*(1+N*N*la))))
        assert N*y <= 1+1.e-12 and N*R < 1
        results.append(N*R)
    print("Pinned free oscillators", len(results), "largest N times one-sided cost", max(results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError("Assertions must be enabled.")
    rational()
    sphere_pairs()
    geometry()
    horizontal()
    lifts()
    global_shift()
    maxwell()
    if args.lean:
        audit()
    print("NG finite checks passed. No production sampling.")
