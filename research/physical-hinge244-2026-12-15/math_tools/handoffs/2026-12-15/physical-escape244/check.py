"""Finite ESC checks. Read-only Lean invocation. No production samples."""
from fractions import Fraction as Fr
from itertools import combinations, product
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
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("cached Mathlib required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    checks = re.findall(r"'Escape244\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks += [(x, "") for x in re.findall(
        r"'Escape244\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert len(checks) == 26
    assert sorted(n for n, _ in checks) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not used or set(used.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, used in checks)
    print("Lean 4.32", len(checks), "finite statements verified")



TOL = 3e-10
RNG = np.random.default_rng(244)


def close(x, y):
    assert np.allclose(x, y, atol=TOL, rtol=TOL), np.max(abs(x-y))


def proj(n, d):
    a, _ = np.linalg.qr(RNG.normal(size=(n, d)))
    return a @ a.T


def marginal(p, coords):
    assert list(coords) == sorted(set(coords))
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in coords))


def corr(p, i, j):
    q = marginal(p, [i, j])
    return q / np.sqrt(np.outer(q.sum(1), q.sum(0)))


def along(fac):
    p = fac[0]
    for a in fac[1:]:
        p = p[..., None]*a
    return p / p.sum()


def diameter(a):
    log = np.log(a)
    return np.ptp(log[:, None, :] - log[None, :, :], axis=-1).max()


def double_arc():
    # The two arcs only meet at their endpoints. A mark selects rows 0 and 2
    # of the first wall. Different factors stand for different fixed bottoms.
    pairs = np.array(list(product(range(2), repeat=2))).T
    nodes = (1, 3, 5)
    nsub = ndir = cuts = 0
    for _ in range(64):
        ar = []
        for _arc in range(2):
            ar.append([RNG.integers(1, 52, size=sz).astype(float)
                       for sz in [(3, 2)]+[(2, 2)]*4+[(2, 3)]])
        ff = [ar[0][0][:, pairs[0]]*ar[1][0][:, pairs[1]]]
        ff[0] = ff[0][[0, 2]]
        for j in range(1, 5):
            ff.append(np.kron(ar[0][j], ar[1][j]))
        ff.append(ar[0][-1][pairs[0], :]*ar[1][-1][pairs[1], :])
        p = along(ff)
        end = (np.linalg.multi_dot(ar[0])*np.linalg.multi_dot(ar[1]))[[0, 2]]
        close(marginal(p, [0, 6]), end/end.sum())
        # Omitting the return arc no longer works.
        naive = np.linalg.multi_dot(ar[0])[[0, 2]]
        assert np.max(abs(end/end.sum()-naive/naive.sum())) > 1e-8
        k = corr(p, 0, 6)
        ks = [corr(p, i, i+1) for i in range(6)]
        close(k, np.linalg.multi_dot(ks))
        dhs = np.sum(k*k)
        prob = marginal(p, [0, 6])
        prod = np.outer(prob.sum(1), prob.sum(0))
        score = np.log(prob/prod)
        close(dhs, (prob*np.exp(score)).sum())
        U = [corr(p, i, 6) for i in range(6)] + [np.eye(3)]
        _, sv, vh = np.linalg.svd(k, full_matrices=False)
        w = RNG.dirichlet(np.ones(len(U)))
        ps = [proj(len(u), 1) for u in U]
        budget = sum(t*np.sum(a*a) for t, a in zip(w, ps))
        obs = 0.
        for s, v in zip(sv, vh):
            cols = [u @ v for u in U]
            obs += s**2*sum(t*np.linalg.norm(a@z)**2/np.linalg.norm(z)**2
                            for t, a, z in zip(w, ps, cols))
            cost = 0.
            for i in range(6):
                r = marginal(p, [i, i+1])
                x, y = cols[i]/np.sqrt(r.sum(1)), cols[i+1]/np.sqrt(r.sum(0))
                cost += np.sum(r*(x[:, None]-y[None, :])**2)
            close(cost, 1-s*s)
        assert obs <= budget+TOL
        for mask in range(1, 32):
            h = ks[0]
            for i in range(1, 6):
                if mask >> (i-1) & 1:
                    h = h @ (np.eye(4)-ps[i])
                h = h @ ks[i]
            assert np.linalg.matrix_rank(k-h, tol=1e-9) <= mask.bit_count()
            for threshold in (0., .2, 1.):
                gap = np.sum(((k-h)*np.sqrt(prod))[score > threshold])
                assert abs(gap) <= 2*math.sqrt(mask.bit_count()*math.exp(-threshold))+TOL
                cuts += 1
        # The observation channel at each W_j is strictly positive.
        noisy = marginal(p, [0, *nodes, 6])
        dd, delta = {}, {}
        for pos, i in enumerate(nodes, 1):
            r = np.eye(4)+.003*RNG.random((4, 4))
            r /= r.sum(axis=1, keepdims=True)
            noisy = np.moveaxis(np.tensordot(noisy, r, axes=(pos, 0)), -1, pos)
            a = marginal(p, [i])
            t = np.sqrt(a[:, None])*r/np.sqrt(a@r)
            dd[i] = t@t.T
            delta[i] = max(diameter((ff[i-1]*r[:, y])@ff[i])
                           for y in range(4))
        assert abs(noisy.sum()-1.) < TOL
        for q in range(1, 4):
            for selected in combinations(nodes, q):
                nc = [0]+[(i+1)//2 for i in selected]+[4]
                keep = marginal(noisy, nc)
                markov = along([marginal(keep, [i, i+1])/
                                (marginal(keep, [i])[:, None] if i else 1.)
                                for i in range(q+1)])
                loss = sum(delta[i] for i in selected)
                assert np.max(abs(np.log(keep/markov))) <= loss + TOL
                ky = np.eye(2)
                ix = 0
                eig = []
                for j in selected:
                    ky = ky @ corr(p, ix, j) @ dd[j]
                    eig.append(np.linalg.eigvalsh(dd[j])[::-1])
                    ix = j
                ky = ky @ corr(p, ix, 6)
                close(ky, corr(markov, 0, q+1))
                assert np.max(abs(np.log(ky/k))) <= loss + TOL
                assert np.linalg.norm(k-ky, 2) <= math.expm1(loss)+TOL
                ub1 = np.sum(np.prod(np.array(eig)**2, axis=0))
                ub2 = np.prod(np.sum(np.array(eig)**(2*q), axis=1))**(1./q)
                assert dhs <= np.exp(2*loss)*np.sum(ky**2)+TOL
                assert np.sum(ky**2) <= ub1 + TOL and ub1 <= ub2 + TOL
                nsub += 1
        for _v in range(12):
            v = RNG.normal(size=3)
            v /= np.linalg.norm(v)
            loss = total = 0.
            for j in nodes:
                prev, g, after = (U[a]@v for a in (j-1, j, j+1))
                pred = g@dd[j]@g
                err = np.expm1(2*delta[j])
                assert prev@prev <= pred + err*(after@after)+TOL
                total += 1-pred/(g@g)
                loss += err
            assert total <= -math.log(np.linalg.norm(k@v)**2) + loss + TOL
            ndir += 1
    print("ESC2–9/18–25/32–33", 64, "double arcs,", cuts, "residuals,",
          nsub, "selected products,", ndir, "directions")


def replicas():
    n = 0
    for m in range(2, 11):
        # Test a translation-covariant matrix on independent binary rows.
        x = np.array(list(product((-1., 1.), repeat=m)))
        angles = 2.*np.pi*np.arange(m)/m
        r = np.stack((np.cos(angles), np.sin(angles)), axis=1)
        z = np.column_stack([x@r, (x*np.roll(x, -1, axis=1))@r])
        z = z.reshape((-1, 2, 2))
        v = []
        for row in x.T:
            v.append(np.stack([z[row == i].mean(0) for i in row]) - z.mean(0))
        v = np.reshape(v, (m, -1))
        gram = v@v.T/len(x)
        close(gram, gram[0, 0]*np.eye(m))
        assert np.trace(gram) <= np.sum(z*z)/len(x)+TOL
        n += m*m
    print("ESC11", n, "replica inner products")


def sphere():
    # Gauss-Chebyshev quadrature for S^3 and an explicit conditional channel
    # on the axial coordinate. It samples zonal functions, not the whole group.
    n = 120
    theta = np.arange(1, n+1)*math.pi/(n+1)
    z, w = np.cos(theta), 2*np.sin(theta)**2/(n+1)
    close(w.sum(), 1.)
    cnt = 0
    for beta in (.01, .03, .08, .19, .35):
        lam = 114*beta
        transverse = np.sin(theta)
        arg = lam*np.outer(transverse, transverse)
        numerator = np.exp(lam*np.outer(z, z))*np.sinh(arg)/arg
        r = numerator*w/(w@np.exp(lam*z))
        close(r.sum(axis=1), 1.)
        for a in np.linspace(0., 6*beta, 8):
            prior = w*np.exp(a*z)
            prior /= prior.sum()
            y = prior@r
            cond = np.sqrt(prior[:, None])*r/np.sqrt(y)
            d = cond@cond.T
            v = np.sqrt(prior)
            close(d@v, v)
            c = 1/(1+15*lam**2/(lam-6*beta))
            assert np.linalg.eigvalsh(d-np.outer(v, v))[-1] <= 1-c + TOL
            h = np.sqrt(a*a+lam*lam+2*a*lam*z)
            norm = np.exp(np.outer(h, z))@w
            close(y, norm*w/(w@norm))
            # z decreases, so slopes of the concave log moment increase.
            assert np.min(np.diff(np.diff(np.log(norm))/np.diff(z))) > -2e-9
            cnt += 1
    checks = 0
    for b in (1.5, 3., 6., 10., 18., 30., 42.):
        base = np.exp(b*(z-1.))*w
        p = base/base.sum()
        assert 1-(p@z)**2 <= 3/b + TOL
        for j in range(1, 51):
            chi = np.sin((j+1)*theta)/((j+1)*np.sin(theta))
            xi = p@chi
            assert -TOL <= xi <= 1-.05/b
            checks += 1
    print("ESC15/27–29/35", cnt, "polar channels,", checks, "character averages")


def exact():
    n = heat = 0
    for t in range(2, 30):
        for i in range(1, 70):
            a = Fr(i, 70)
            b = a*t*t
            if b < 1:
                continue
            assert (b-1)*(1-a)/(b-a) <= Fr(t-1, t+1)
            n += 1
    for h in range(3, 70):
        for p in range(1, h):
            wt = Fr(2, 2**(h-p))
            assert 18*Fr(3, 114-6)*(2*wt) == wt
            assert 2*18*2*Fr(1, 2**(h-1)) == Fr(72, 2**(h-1))
            heat += 1
    # Unbiased lifts with independent errors, including exact product bound.
    sign = 0
    for m in range(1, 6):
        for e in product((Fr(0), Fr(1, 60), Fr(1, 3), Fr(3, 4)), repeat=m):
            a = math.prod(abs(1-2*x) for x in e)
            assert a >= 1-2*sum(e)
            sign += 1
    print("ESC14–16/37–38", heat, "weight checks,", sign,
          "sign products,", n, "likelihood bounds")


def geometry():
    # x=0 and x=6 are the endpoint walls. The two width-four bands
    # [1,5] and [7,11] are traversed in opposite directions.
    dims = (4, 12, 3, 3)
    points = list(product(*(range(d) for d in dims)))
    edges = [(p, d) for p in points for d in range(4)]

    def step(p, j):
        q = list(p)
        q[j] = (q[j]+1) % dims[j]
        return tuple(q)

    faces = [((p, i), (step(p, i), j), (step(p, j), i), (p, j))
             for p in points for i, j in combinations(range(4), 2)]
    given = {(p, d) for p, d in edges if p[0] in (0, 2) and
             ((d == 1 and p[1] < 6) or (d in (2, 3) and p[1] <= 6))}

    def layer(e):
        p, d = e
        x = p[1]+.5*(d == 1)
        return min(x, 12-x)

    for j in range(1, 6):
        for face in faces:
            ll = [layer(e) for e in face if e not in given]
            assert not (ll and min(ll) < j < max(ll))
    active = {e for e in edges if 1 < layer(e) < 5 and e not in given}
    touch = {e: [] for e in active}
    for face in faces:
        for e in set(face) & active:
            for b in set(face)-{e}:
                touch[e].append(b)
                assert abs(layer(e)-layer(b)) <= 1
                assert b in active or b in given or layer(b) in (1, 5)
    colors = {}
    for e in sorted(active):
        assert len(touch[e]) == 18
        colors[e] = min(set(range(19))-{colors.get(b) for b in touch[e]})
    assert all(colors[e] != colors.get(b) for e in active for b in touch[e])
    print("ESC2/14–16/30", len(faces), "faces,", len(active), "free band links,",
          len(set(colors.values())), "colors")


def bath():
    # Three spins in the band, a hidden exterior bit and two colors.
    # The exterior is averaged in the posterior but fixed by each block update.
    count = 0
    for _ in range(36):
        a = RNG.random((2, 2, 2))+.05
        b = RNG.random((2, 2, 2))+.05
        p = a[:, :, :, None]*b[:, None, :, :]
        p /= p.sum()
        w = p.sum(0).ravel()
        R = np.zeros((8, 8))
        for known in ((2,), (1, 3)):
            joint = np.zeros((8, 2**(1+len(known))))
            for x in product(range(2), repeat=4):
                idx = 4*x[1]+2*x[2]+x[3]
                key = x[0]
                for j in known:
                    key = 2*key+x[j]
                joint[idx, key] += p[x]
            h = joint / np.sqrt(np.outer(w, joint.sum(0)))
            R += .5*(h@h.T)
        vals, cols = np.linalg.eigh(R)
        for eps in (.05, .11, .25):
            noise = np.array([[1-eps, eps], [eps, 1-eps]])
            nn = np.kron(noise, np.kron(noise, noise))
            h = np.sqrt(w[:, None])*nn/np.sqrt(w@nn)
            D = h@h.T
            c = 1-(1-2*eps)**2
            assert np.linalg.norm(D@R-R@D) > 1e-10
            assert np.linalg.eigvalsh((1-c)*np.eye(8)+c*R-D)[0] >= -TOL
            for q in (1, 2, 8, 60):
                lhs = np.sum(np.linalg.eigvalsh(D)**(2*q))
                rhs = np.diag(cols.T@D@cols) @ np.exp(-(2*q-1)*c*(1-vals))
                assert lhs <= rhs+TOL
                count += 1
    print("ESC30–31", count, "noncommuting block traces")


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    geometry()
    double_arc()
    replicas()
    sphere()
    bath()
    exact()
    if "--lean" in sys.argv:
        lean()
