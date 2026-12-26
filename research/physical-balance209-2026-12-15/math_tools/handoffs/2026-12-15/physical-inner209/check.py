"""NJ209. Deterministic algebra and quadrature only, offline, no chain generation."""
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
    axioms = re.findall(r"'Inner209\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms.extend((key, "") for key in re.findall(
        r"'Inner209\.(\w+)' does not depend on any axioms", proc.stdout))
    src = path.read_text()
    declarations = re.findall(r"^theorem (\w+)", src, flags=re.MULTILINE)
    prints = re.findall(r"^#print axioms (\w+)", src, flags=re.MULTILINE)
    assert len(set(declarations)) == len(declarations) == len(axioms) == 48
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



def files():
    here = Path(__file__).resolve().parent
    doc = (here / "README.md").read_text()
    tags = re.findall(r"\\tag\{NJ(\d+)\}", doc)
    assert tags == list(map(str, range(1, 49))), tags
    links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", doc)
    assert '../physical-balance209/INPUT.md' in links
    for link in links:
        assert (here / link).is_file(), link
    assert doc.count(r'\[') == doc.count(r'\]') == len(tags)
    assert doc.count(r'\(') == doc.count(r'\)')
    assert doc.count('{') == doc.count('}')
    print("NJ tags", len(tags), "links", len(links))


def imag(x):
    return np.concatenate((np.zeros_like(x[..., :1]), x), axis=-1)


def expq(x):
    t = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), x*np.sinc(t/np.pi)), axis=-1)


def ad(q, v):
    return mul(mul(q, imag(v)), inv(q))[..., 1:]


def exact():
    # Rational proof checks include a strictly coupled two-colour table with
    # independent, nonuniform auxiliary probes in both coordinates.
    updates = []
    for n, m in product(range(2, 6), range(3, 6)):
        p = np.array([[F(1+(13*i*j+3*i+4*j) % 11) for j in range(m)]
                      for i in range(n)])
        p = p/p.sum()
        def emission(size):
            a = np.array([[F(3+i+4*j+(i == j)*17) for j in range(size)]
                          for i in range(size)])
            return a/a.sum(axis=1)[:, None]
        a, b = emission(n), emission(m)
        out = p * 0
        for l, r in product(range(n), range(m)):
            joint = p*a[:, l, None]*b[None, :, r]
            mid = joint/joint.sum(0) * joint.sum(0)
            # Each step uses the posterior for the current other colour.
            mid2 = np.zeros_like(mid)
            for i in range(n):
                mid2[i, :] = sum(joint[j, :] * joint[i, :] / joint.sum(0)
                                 for j in range(n))
            assert np.array_equal(mid, mid2)
            for j in range(m):
                out[:, j] += sum(mid2[:, k] * joint[:, j] / joint.sum(1)
                                 for k in range(m))
        assert np.array_equal(p, out)
        updates.append(p.size)
    shell = []
    for m in range(1, 154):
        q = [F(2*j-1, m*m) for j in range(1, m+1)]
        assert sum(q) == 1
        assert sum(j*j for j in q) == F(4*m*m-1, 3*m**3)
        assert sum((j-F(1, m))**2 for j in q) == F(m*m-1, 3*m**3)
        shell.append(q[-1])
    for v, l in product([F(1, 2**j) for j in range(12)],
                        [F(i, 13) for i in range(56)]):
        assert 1 <= 1/(v+l)+l
        assert (v/(v+l))**2 + v*l/(v+l)**2 == v/(v+l)
    print("NJ9-12,17,20 rational posterior tables", len(updates),
          "shells", len(shell), "mass tests", 12*56)


def quadrature(order):
    # Normalized Chebyshev weight of the second kind is the S^3 radial law.
    angle = np.arange(1, order+1)*np.pi/(order+1)
    return np.cos(angle), 2/(order+1)*np.sin(angle)**2


def radial(s, order=80):
    z, w = quadrature(order)
    t = np.linalg.norm(s, axis=-1, keepdims=True)
    tilted = w*np.exp((z-1)*t)
    z0 = tilted.sum(-1, keepdims=True)
    mean = (tilted@z)[..., None]/z0
    return (np.log(z0)+t)[..., 0], s*mean/t


def spheres():
    # Test the scaled inverse for a nonzero tilt, independently in the
    # radial and first spherical harmonic sectors. Use a projected Poisson
    # equation, then compare the energy against higher quadrature order.
    results, errors, bern = [], [], []
    for beta, length, mode in product((1., 2., 5., 9.), (6., 12., 18.), (0, 1)):
        t = beta*length
        for order in (92, 164):
            z, w = quadrature(order)
            q = 1-z*z
            w *= np.exp(t*(z-1))
            w /= w.sum()
            # basis 1,z,... shifted about the tilt maximum
            u = t*(z-1)
            b = np.column_stack([u**i for i in range(9)])
            d = np.column_stack([np.zeros_like(z)] + [t*i*u**(i-1)
                                                       for i in range(1, 9)])
            if mode == 0:
                var = w@((z-w@z)**2)
                grad = w@q
                b -= w@b
                b, d = b[:, 1:], d[:, 1:]
                M = (b.T*w) @ b
                H = (d.T*(w*q)) @ d/beta
                c = np.sqrt(beta)*((w*z)@b)
            else:
                # f(y) = y_1 P(z). E[y_1^2 | z] = (1-z^2)/3.
                var = w@q/3
                grad = 1-var
                M = (b.T*(w*q/3)) @ b
                H = ((b.T*(w*(1-q/3)))@b + (d.T*(w*q*q/3))@d -
                     (b.T*(w*q*z/3))@d - (d.T*(w*q*z/3))@b)/beta
                c = np.sqrt(beta)*((w*q/3)@b)
            bern.append(grad/(var*(6+2*t)))
            assert 0 < bern[-1] <= 1.
            # Scale columns before the Rayleigh comparison to avoid a
            # numerical test dominated by the highest raw moments.
            scale = np.diag(M)**-.5
            A = (H*scale)*scale[:, None]
            B = (M*scale)*scale[:, None]
            positive(A - (2+t/2)/beta * B)
            bill = (c*scale)@np.linalg.solve(A, c*scale)
            assert 0 < bill <= 1/9
            if order == 92:
                coarse = bill
            else:
                errors.append(abs(bill-coarse))
                results.append(bill)
    assert max(errors) < 3.e-10
    print("NJ12,33 S3 sectors", len(results), "energy error", max(errors),
          "largest projected cost", max(results), "max inverse ratio", max(bern))


def graph(rng, n, degree=8):
    # Fixed deterministic examples. Verify the needed gap directly.
    pairs = [(i, j) for k in range(degree)
             for i, j in enumerate(rng.permutation(n)) if i != j]
    B = np.zeros((n, len(pairs)))
    for k, (i, j) in enumerate(pairs):
        B[i, k], B[j, k] = 1., -1.
    R = B.T @ np.linalg.pinv(B@B.T, hermitian=True)
    close(B@R, np.eye(n)-np.ones((n, n))/n)
    assert max(np.sum(np.abs(B), axis=1)) <= 48
    assert np.linalg.eigvalsh(B@B.T)[1] >= 3/32
    assert np.linalg.norm(R, ord=2)**2 <= 32/3
    return B, R


def metrics():
    rng = np.random.default_rng(209138)
    ratios = []
    for m, blocks, leftover in product((3, 7, 12), (4, 7, 10), (0, 2, 4)):
        r = m*blocks+leftover
        groups = np.array_split(np.arange(r), blocks)
        t = np.zeros((r, r))
        for g, h in zip(groups, groups[1:]):
            both = np.r_[g, h]
            B, _ = graph(rng, len(both))
            t[np.ix_(both, both)] += B@B.T
        assert max(np.diag(t)) <= 96.
        assert max(abs(a-b) for a, b in zip(*np.where(t != 0))) <= 4*m
        D = -np.diff(np.eye(r), axis=0)
        delta = D@D.T+np.eye(r-1)/m**2
        P = D.T@np.linalg.solve(delta, D)
        X = np.linalg.inv(np.eye(r) + m*m*D.T@D)
        close(P, (np.eye(r)-X)@(np.eye(r)-X)+m*m*X@D.T@D@X)
        val, u = np.linalg.eigh(P)
        u = u[:, 1:]/np.sqrt(val[1:])
        ev = np.linalg.eigvalsh(u.T@t@u)
        assert ev[0] > 1/400 and ev[-1] < 10000.
        ratios.append([ev[0], ev[-1]])
        G = np.diag(rng.normal(size=r-1))
        M = np.eye(r-1)-G@np.linalg.solve(delta+G.T@G, G.T)
        close(M, np.linalg.inv(np.eye(r-1)+G@np.linalg.solve(delta, G.T)))
        # Check the discrepancy for the unmodified old trial on one
        # nonzero spatial singular vector.
        l1 = 4*np.sin(np.pi/(2*r))**2
        z = np.sin(np.pi*np.arange(1, r)/r)
        for a in (0., 1/m**2):
            R = np.linalg.solve(D@D.T+(a+3)*np.eye(r-1), z)
            close(z@(z-3*R)/(z@z), (l1+a)/(l1+a+3))
    print("NJ6-8,28 sparse degrees checked", len(ratios), "Rayleigh range",
          np.min(ratios), np.max(ratios))


def cums(q):
    out = np.empty_like(q)
    out[0] = np.array([1., 0., 0., 0.])
    for j in range(len(q)-1):
        out[j+1] = mul(out[j], q[j])
    return out


def augmented_divergences():
    rng = np.random.default_rng(209741)
    div_errors, score_errors, omitted, vertices = [], [], [], []
    for sizes, reverse in product(((4, 4, 5), (6, 7, 6, 6), (5, 4, 5, 4, 5)), (False, True)):
        n = sum(sizes)
        beta = 1.35
        # Work at one site of the first colour with all six incident
        # electric matrices from genuine unit quaternions. Other neighbours
        # of the second colour are held fixed. K includes their normalizers.
        x, v = unit(rng, n, 6), unit(rng, n, 6)
        M = mul(mul(inv(x)[..., None, :], np.eye(4)), v[..., None, :])
        M = np.swapaxes(M, -1, -2)
        close(np.swapaxes(M, -1, -2) @ M, np.broadcast_to(np.eye(4), M.shape))
        # The terms below are independent fixed inputs for local tests.
        old = unit(rng, n, 6)
        s0 = beta*(12*unit(rng, n)+np.einsum('nbij,nbi->nj', M, old))
        tails = beta*(12*unit(rng, n, 6) + unit(rng, n, 6, 5).sum(-2))
        yb = unit(rng, n, 6)
        y = unit(rng, n)
        h = 1.8e-5
        H = cums(y)
        # Derivative probes act on exactly one key, not on all aligned
        # variables after that key. The order has already been reversed
        # when reverse=True.
        total = 1+6*n
        t = np.broadcast_to(y[:, None, :], (n, total, 4)).copy()
        idx = 1+6*np.arange(n)[:, None] + 2*np.arange(3)
        for sign in (1, -1):
            a = mul(mul(inv(H)[:, None], expq(sign*h*np.eye(3))), H[:, None])
            t[np.arange(n)[:, None], idx+(sign == -1)] = mul(a, y[:, None])
        pref = cums(t)
        reg = inv(t) if reverse else t
        s1 = tails[:, None]+beta*np.einsum('nbij,ntj->ntbi', M, reg)
        logz, mean = radial(s1)
        logdens = (reg*s0[:, None]).sum(-1)+((s1*yb[:, None]).sum(-1)-logz).sum(-1)
        grad = s0[:, None]+beta*np.einsum('nbij,ntbi->ntj', M, yb[:, None]-mean)
        bad = s0[:, None]+beta*np.einsum('nbij,nbi->nj', M, yb)[:, None]
        if not reverse:
            # The true initial time key remains unupdated.
            s = beta*np.einsum('bij,bi->j', M[0], old[0])
            logdens[0] = reg[0] @ s
            grad[0] = s
            bad[0, 0] = s
        else:
            grad, bad = inv(grad), inv(bad)
        score = -ad(pref, mul(grad, inv(t))[..., 1:])
        errscore = -ad(H, mul(bad[:, 0], inv(y))[..., 1:])
        fd = -(logdens[np.arange(n)[:, None], idx] -
               logdens[np.arange(n)[:, None], idx+1])/(2*h)
        score_errors.append(abs(fd-score[:, 0]).max())
        omitted.append(abs(fd-errscore).max())
        close(fd, score[:, 0], 3.e-8)

        # Use source velocities with true coordinate dependence.
        blocks = np.split(np.arange(n), np.cumsum(sizes)[:-1])
        root = blocks[0]
        source = ad(pref[root], ad(t[root], rng.normal(size=(len(root), 1, 3))))
        demand = -source.sum(axis=0)
        expected = np.zeros_like(score)
        expected[root] = source
        raw = source.copy()
        bills, div_sum = [], 0.
        realized = np.zeros_like(score)
        for j in range(1, len(blocks)):
            b, a = blocks[j-1], blocks[j]
            left = np.concatenate((raw, np.broadcast_to(demand/len(a), (len(a), total, 3))))
            close(left.sum(0), 0.)
            B, R = graph(rng, len(left))
            p = np.einsum('ab,btc->atc', R, left)
            both = np.r_[b, a]
            realized[both] += np.einsum('ab,btc->atc', B, p)
            pos = both[np.argmax(B, axis=0)]
            neg = both[np.argmin(B, axis=0)]
            vertices.append(len(pos))
            def divergence(ends):
                der = ((p[np.arange(len(p))[:, None], idx[ends], np.arange(3)] -
                        p[np.arange(len(p))[:, None], idx[ends]+1, np.arange(3)])/(2*h)).sum(-1)
                return (score[ends, 0]*p[:, 0]).sum(-1)-der
            d = divergence(pos)-divergence(neg)
            div_sum += d.sum()
            bills.append(d@d)
            if j == len(blocks)-1:
                expected[a] = demand/len(a)
                break
            future = -.5*np.cross(demand, score[a].mean(0))
            profile = (2*np.arange(len(a))+1)/len(a)**2
            expected[a] = profile[:, None, None]*demand-future/len(a)
            raw = expected[a]-demand/len(a)
            demand = future
        close(realized, expected)
        close(realized.sum(0), 0.)
        ds = (score[root, 0]*source[:, 0]).sum()
        ds -= ((source[root[:, None], idx[root], np.arange(3)] -
                source[root[:, None], idx[root]+1, np.arange(3)])/(2*h)).sum()
        ds += (score[blocks[-1], 0]*expected[blocks[-1], 0]).sum()
        assert all(np.isfinite(bills))
        div_errors.append(abs(div_sum-ds))
    assert max(div_errors) < 1.e-4
    assert min(omitted) > 1.
    print("NJ14-24 oriented augmented scores", sum(3*sum(x) for x in
          ((4, 4, 5), (6, 7, 6, 6), (5, 4, 5, 4, 5)))*2,
          "max error", max(score_errors), "normalizer omission", max(omitted),
          "sparse interval contributions", sum(vertices),
          "divergence error", max(div_errors))


def loop(q):
    return mul(mul(q[..., 0, :], q[..., 1, :]),
               mul(q[..., 2, :], q[..., 3, :]))


def magnetic(q, d):
    ans = 0.
    for j in range(4):
        ins = q.copy()
        ins[..., j, :] = mul(imag(d[..., j, :]), q[..., j, :])
        ans += loop(ins)[..., 0]
    return ans


def mixed(q, d, i, j):
    qq = np.broadcast_to(q[:, None, None], (len(q), 3, 3, 4, 4)).copy()
    e = imag(np.eye(3))
    qq[..., i, :] = mul(e[:, None, :], qq[..., i, :])
    qq[..., j, :] = mul(e[None, :, :], qq[..., j, :])
    return magnetic(qq, d[:, None, None])


def rotations():
    rng = np.random.default_rng(209411)
    count = 360
    q = unit(rng, count, 4)
    A = rng.normal(size=(count, 4, 3))
    B = rng.normal(size=(count, 4, 3))
    defect = A-np.roll(B, 1, axis=1)
    speed = mul(imag(A), q)-mul(q, imag(B))
    h = 1.e-6
    d = (loop(q+h*speed)-loop(q-h*speed))[:, 0]/(2*h)
    close(d, magnetic(q, defect))
    x, u, y = q[:, 0], q[:, 1], q[:, 2]
    v = mul(imag(A[:, 1]), u)
    w2 = mul(imag(A[:, 2]), y)
    def om(z):
        return mul(imag(A[:, 0]), z)-mul(z, imag(B[:, 0]))
    l = v-om(u)-om(y)+w2
    close((l*y).sum(-1), ((v-om(u))*y).sum(-1))
    close((l*x).sum(-1), (v*x+(u+y)*om(x)+w2*x).sum(-1))

    # Rotate fixed basepoint frames and transport all colour insertions.
    pq = np.ones_like(q)
    pq[..., 1:] = 0.
    pq[:, 3] = loop(q)
    starts = np.swapaxes(cums(np.swapaxes(q, 0, 1)), 0, 1)
    newdef = ad(starts, defect)
    close(magnetic(pq, newdef), d)
    # Include center-valued, traceless and completely flat tests.
    pq[:40, 3] = np.eye(4)[0]
    pq[40:80, 3] = -np.eye(4)[0]
    pq[80:120, 3] = np.eye(4)[1]
    lhs = mixed(pq, newdef, 0, 2)-mixed(pq, newdef, 0, 1)
    axis = newdef[:, 2]
    P = pq[:, 3]
    rhs = mul(mul(imag(np.eye(3))[:, None, :],
                  imag(2*np.cross(axis[:, None, None, :], np.eye(3)))),
              P[:, None, None])[..., 0]
    close(lhs, rhs)
    exact = 4*((1+P[:, 0]**2)*(axis**2).sum(1)+(P[:, 1:]*axis).sum(1)**2)
    close((lhs**2).sum((1, 2)), exact)
    assert np.all((lhs**2).sum((1, 2)) >= 4*(axis**2).sum(1)-1.e-10)
    # Opposite pairs (0,1),(2,3),(4,5) are the only absent star edges.
    a = rng.normal(size=(count, 6, 3))
    diff = sum(((a[:, i]-a[:, j])**2).sum(-1)
               for i in range(6) for j in range(i+1, 6) if i//2 != j//2)
    assert np.all(diff >= 4*((a-a.mean(1, keepdims=True))**2).sum((1, 2)))
    print("NJ34-40 oriented loops/stars", count, "max mixed difference",
          abs(lhs-rhs).max(), "action derivative error", abs(magnetic(q, defect)-d).max())


def spectrum():
    rng = np.random.default_rng(209119)
    errs = []
    for n, nproj, N in product((8, 11), (3, 5, 12), (4, 7, 16)):
        prob = rng.uniform(.2, 1., size=n)
        prob /= prob.sum()
        Ps = []
        for _ in range(nproj):
            group = rng.permutation(n)//2
            a = np.sqrt(prob/np.bincount(group, weights=prob)[group])
            P = np.outer(a, a)*(group[:, None] == group[None, :])
            close(P@P, P)
            Ps.append(P)
        P = np.mean(Ps, axis=0)
        c = np.column_stack((rng.normal(size=(n, 2)), np.sqrt(prob)))
        runs = nproj*N*N
        d = runs/(1+runs)
        exact = c.T@np.linalg.solve(np.eye(n)+runs*(np.eye(n)-P), c)
        close(exact[-1, -1], 1.)
        z = np.zeros_like(c)
        for _ in range(runs):
            z = c+d*P@z
        short = (1-d)*c.T@z
        positive(exact-short)
        positive(short-(1-math.exp(-.5))*exact)
        L = math.sqrt(runs)
        a = 1-1/L
        m = math.ceil(L)
        buf = np.tile(c, (nproj, 1, 1))
        z = np.zeros_like(buf)
        for _ in range(m):
            z = a*z+buf
            buf = 2*np.matmul(Ps, buf)-buf
            buf = 2*buf.mean(0)-buf
        z *= (1-a)/(1-a**m)
        direct = sum(y.T@y for y in z)/nproj
        lam, U = np.linalg.eigh(P)
        T = np.cos(m*np.arccos(np.clip(2*lam-1, -1., 1.)))
        rho = (1+a**(2*m)-2*a**m*T)/((1-a**m)**2*(1+4*a*runs*(1-lam)))
        formula = c.T@(U*rho)@U.T@c
        errs.append(abs(direct-formula).max())
        positive(direct-exact/4)
        positive(((1+math.exp(-1))/(1-math.exp(-1)))**2*exact-direct)
    assert max(errs) < 1.e-9
    print("NJ29, NH51-53 noncommuting projection tests", len(errs), "error", max(errs))


def maxwell():
    bills = []
    for N, theta, mu in product((32, 48, 64, 96), (.15, .25, .4), (0., .003, .1, .7)):
        r = int(theta*N)
        diag = 2+mu**2
        H = np.diag(np.full(N-1, diag))-np.eye(N-1, k=1)-np.eye(N-1, k=-1)
        S = np.linalg.inv(H)
        g = 2*np.arcsinh(mu/2)
        def hj(j):
            return np.sinh(g*j)/np.sinh(g) if g else j
        close(S[0, -1], 1/hj(N))
        B = S[0, r-1]**2/S[r-1, r-1]
        close(B, hj(N-r)/(hj(r)*hj(N)))
        s = np.pi*np.arange(1, r)/r
        d = mu**2+4*np.sin(.5*s)**2
        J = (2/r)*np.sum(np.sin(s)**2/(d*(1+N*N*d)))
        G = H[:r-1, :r-1]
        close(J, np.linalg.inv(G+N*N*G@G)[0, 0])
        assert N*(B+J) <= N/r + r/N
        bills.append(N*(B+J))
    nc = 2**16
    energy = lambda x: 2*nc*np.arcsinh(np.sin(np.pi/(nc*x)))
    assert abs(energy(1)-2*np.pi) < 1.e-7 and energy(nc) < 1.e-4
    print("NJ42 pinned oscillators", len(bills), "max NQ", max(bills),
          "two length orders", energy(1), energy(nc))


def parallel_groups():
    rng = np.random.default_rng(209813)
    errs, fails, masks = [], [], []
    # Different groups act on tensor factors. Projections within a group
    # are weighted conditional expectations and need not commute.
    for m1, m2, N in product((3, 5, 8), (3, 7), (5, 12, 27)):
        def family(m, n):
            p = rng.uniform(.15, 1., size=n)
            p /= p.sum()
            result = []
            for _ in range(m):
                idx = rng.permutation(n)//2
                w = np.sqrt(p / np.bincount(idx, weights=p)[idx])
                P = (idx[:, None] == idx[None, :])*np.outer(w, w)
                close(P@np.sqrt(p), np.sqrt(p))
                result.append(P)
            return result
        A, B = family(m1, 5), family(m2, 6)
        a, b, I = np.eye(5), np.eye(6), np.eye(30)
        terms = [np.kron(P, b) for P in A] + [np.kron(a, P) for P in B]
        L = sum(I-P for P in terms)
        P1 = [np.kron(A[i] if i < m1 else a, B[i] if i < m2 else b)
              for i in range(max(m1, m2))]
        P2 = np.kron(np.linalg.matrix_power(np.mean(A, 0), m1),
                     np.linalg.matrix_power(np.mean(B, 0), m2))
        positive(L-sum(I-P for P in P1))
        positive(L-(I-P2))
        cap = I-np.linalg.inv(I+L)
        positive(I-P2-cap)
        # Test the dual bound with exact minimizing split.
        f = rng.normal(size=30)
        g = (I-cap)@f
        close(f@cap@f, (f-g)@(f-g)+sum(np.linalg.norm(g-P@g)**2 for P in terms))
        d = np.array([(I-P)@rng.normal(size=30) for P in terms])
        dsum = d.sum(0)
        assert (f@dsum)**2 <= (dsum@dsum+(d*d).sum())*(f@cap@f)
        # Apply the squared polynomial directly to a positive contraction,
        # with no claim that 2P2-I is an involution.
        fails.append(np.linalg.norm((2*P2-I)@(2*P2-I)-I))
        M = 2*P2-I
        u0, u1 = f, M@f
        x = 1-1/N
        coeff = np.array([x**k for k in range(N)])
        coeff /= coeff.sum()
        y = (coeff@coeff)*u0
        for k in range(1, N):
            y += 2*(coeff[k:]@coeff[:-k])*u1
            u0, u1 = u1, 2*M@u1-u0
        lam, U = np.linalg.eigh(P2)
        T = np.cos(N*np.arccos(np.clip(2*lam-1., -1., 1.)))
        rho = (1+x**(2*N)-2*x**N*T)/((1-x**N)**2*(1+4*x*N*N*(1-lam)))
        errs.append(abs(f@y-(U.T@f)**2@rho))
        n = m1+m2
        J, R = graph(rng, n, degree=16)
        vals = rng.normal(size=(n, 4))
        labels = rng.integers(0, m1, size=J.shape[1])
        amount = 0.
        for k in range(m1):
            pick = labels == k
            amount += np.linalg.norm(J[:, pick]@(R[pick]@vals))**2
        masks.append(amount/(vals*vals).sum())
        assert masks[-1] <= 1024
    assert max(errs) < 1.e-9 and min(fails) > .1
    print("NJ43-48 grouped projections", len(errs), "masked ratio", max(masks),
          "squared polynomial error", max(errs), "involution failure", min(fails))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError("Assertions must be enabled.")
    files()
    exact()
    spheres()
    metrics()
    augmented_divergences()
    rotations()
    spectrum()
    maxwell()
    parallel_groups()
    if args.lean:
        audit()
    print("NJ209 finite checks passed. No production sampling.")
