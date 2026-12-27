"""EXH finite tests. Use --lean to read the existing Lean and Mathlib cache."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import asinh, exp, factorial, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def check_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    f = here / "Audit.lean"
    text = f.read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit|native_decide|set_option|opaque)\b", text)
    names = re.findall(r"^(?:theorem|def) (\w+)", text, re.M)
    assert len(names) == len(set(names)) == 95
    assert len(re.findall(r"^theorem ", text, re.M)) == 91
    assert re.findall(r"^#print axioms Heatline221\.(\w+)$", text, re.M) == names
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    proc = subprocess.run(["elan", "run", version, "lean", "-j2",
                           "-DwarningAsError=true", str(f)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    axioms = re.findall(r"'Heatline221\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms += [(name, "") for name in re.findall(
        r"'Heatline221\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(k for k, _ in axioms) == sorted(names)
    assert all(not t or set(t.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for k, t in axioms)
    print("Lean names and permitted axiom sets", len(names))


def near(a, b, tol=3.e-10):
    e = float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert e <= tol, e
    return e


def mul(a, b):
    s = a[..., 0:1]*b[..., 0:1] - (a[..., 1:]*b[..., 1:]).sum(axis=-1, keepdims=True)
    v = a[..., 0:1]*b[..., 1:] + a[..., 1:]*b[..., 0:1] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([s, v], axis=-1)


def inv(a):
    return a*np.array([1., -1., -1., -1.])




def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def score_perms(a, perms):
    return a[np.arange(a.shape[0]), perms].sum(axis=1)


def perm_products(a, perms):
    return a[np.arange(a.shape[0]), perms].prod(axis=1)


def scale(a, tol=2.e-12):
    assert np.min(a) > 0.
    b = a.copy().astype(float)
    r = np.ones(len(a))
    c = np.ones(len(a))
    for iteration in range(2000):
        x = b.sum(1)
        r /= x
        b /= x[:, None]
        y = b.sum(0)
        c /= y
        b /= y
        if np.max(abs(b.sum(1)-1.)) < tol:
            near(b, r[:, None]*a*c, 5.e-10)
            return b, r, c
        if iteration >= 200:
            # Near-reducible positive tables need the joint Newton correction.
            # Fix the final column potential to remove the scalar ambiguity.
            row, col = b.sum(1), b.sum(0)[:-1]
            H = np.block([[np.diag(row), b[:, :-1]], [b[:, :-1].T, np.diag(col)]])
            step = np.linalg.solve(H, 1.-np.r_[row, col])
            step /= max(1., np.max(abs(step)))
            r *= np.exp(step[:len(r)])
            c[:-1] *= np.exp(step[len(r):])
            b = r[:, None]*a*c
    raise AssertionError("Scaling did not converge")


def folds():
    # A deterministic near-flat field and exact changes of vertex frames.
    # Each root changes only free vertices at the left endpoint.
    one = np.array([1., 0., 0., 0.])
    faces = cross = stages = 0
    err = 0.
    cols = np.array(list(permutations(range(3))))
    for k in (1, 2):
        n = 2*k
        side = (4*k, 4*k, 8*k, 32*k)
        t = np.arange(np.prod(side)*16).reshape(side+(4, 4))
        U = unit(one + .001*(np.sin(t*.119)+.7*np.cos(t*.083)))
        for axis, pins in ((1, (0,)), (1, (n,)), (1, (0, n)), (0, (0, n))):
            order = [axis, 1-axis, 2, 3]
            W = np.transpose(U, order+[4, 5])[..., order, :]
            selected = (slice(1, n, 2), slice(None, None, 2), slice(None, None, 2))
            fw = []
            for root in range(3):
                G = np.empty(side+(4,))
                G[:] = one
                G[(0,)+selected] = np.eye(4)[root]
                V = np.empty_like(W)
                for d in range(4):
                    V[..., d, :] = mul(mul(G, W[..., d, :]), inv(np.roll(G, -1, axis=d)))
                if axis == 1:
                    # Positive row(s) fixed in the x experiment, including normal keys.
                    err = max(err, near(V[:n, pins, ..., 0, :], W[:n, pins, ..., 0, :]))
                    err = max(err, near(V[1:n, pins, ..., 2:, :], W[1:n, pins, ..., 2:, :]))
                    if len(pins) == 2:
                        err = max(err, near(V[[0, n]][:, pins, ..., 2:, :],
                                            W[[0, n]][:, pins, ..., 2:, :]))
                else:
                    err = max(err, near(V[:, pins][..., [0, 2, 3], :],
                                        W[:, pins][..., [0, 2, 3], :]))
                ends = []
                for sign in (1, -1):
                    ix = (sign*np.arange(n+1)) % (2*n)
                    links = V[ix, ..., 1:, :]
                    normal = V[ix[:-1], ..., 0, :] if sign == 1 else inv(V[ix[1:], ..., 0, :])
                    R = np.empty_like(links[..., 0, :])
                    R[0] = one
                    for j in range(n):
                        R[j+1] = mul(R[j], normal[j])
                    err = max(err, near(mul(mul(R[:-1], normal), inv(R[1:])), one))
                    H = np.empty_like(links)
                    for d in range(3):
                        r2 = np.roll(R, -1, axis=1+d)
                        e = links[..., d, :]
                        H[..., d, :] = mul(mul(R, e), inv(r2))
                        p = mul(normal, e[1:])
                        q = mul(e[:-1], np.roll(normal, -1, axis=1+d))
                        e1 = (p*q).sum(axis=-1)
                        e2 = (H[1:, ..., d, :]*H[:-1, ..., d, :]).sum(axis=-1)
                        err = max(err, near(e1, e2))
                        faces += e1.size
                        # Recover the same untransported terminal wall in both arms.
                        err = max(err, near(mul(mul(inv(R[-1]), H[-1, ..., d, :]), r2[-1]),
                                            W[n, ..., 1+d, :]))
                    for d, e in combinations(range(3), 2):
                        def tangential(A):
                            x = A[..., d, :]
                            y = A[..., e, :]
                            p = mul(x, np.roll(y, -1, axis=d+1))
                            q = mul(y, np.roll(x, -1, axis=e+1))
                            return (p*q).sum(-1)
                        w = tangential(links)
                        err = max(err, near(w, tangential(H)))
                        faces += w.size
                    ends.append(R[-1])
                    if sign == 1:
                        mark = H[(slice(None),)+selected+(1, slice(None))].reshape(n+1, -1, 4)
                        assert mark.shape == (n+1, 64*k**3, 4)
                        fw.append(mark)
                assert abs(ends[0]-ends[1]).max() > 1.e-5
            slots = np.array([np.roll(np.arange(3), 2*j+j*j) for j in range(n+1)])
            M = np.array(fw).transpose(1, 0, 2, 3)
            M = M[np.arange(n+1)[:, None], slots]
            P = np.eye(3)
            for j in range(n):
                s = np.einsum('ijd,kjd->ik', M[j], M[j+1])/M.shape[2]
                row = slots[j+1].argsort()[slots[j]]
                assert np.all(s[np.arange(3), row] > .999)
                assert np.max(s[np.eye(3)[row] == 0]) < .04
                match = cols[np.argmax(score_perms(s, cols))]
                assert np.array_equal(row, match)
                P = P @ np.eye(3)[match]
                stages += 1
                cross += s.size
            near(P, np.eye(3)[slots[-1].argsort()[slots[0]]])
    print("quaternion faces", faces, "ordered steps", stages,
          "slot pairs", cross, "max residual %.3g" % err)


def quaternion_convolution():
    # On Q_8 the central weights at beta = log(b) are b,1/b or 1.
    # Test removal of an entire factor on an electric step by exact arithmetic.
    x = np.vstack((np.eye(4), -np.eye(4)))
    dots = x @ x.T
    margins = n = 0
    for b in (2, 3, 5, 8, 11):
        weights = np.array([Q(b)**int(t-1) for t in dots.flat], object).reshape(8, 8)
        c = weights[0].sum()/8
        C = weights / (8*c)
        U = np.full((8, 8), Q(1, 8), object)
        for seed in range(8):
            v = np.array([Q((i*i+3*seed*i+5*seed) % 13-6) for i in range(8)], object)
            assert v @ C @ v >= v @ U @ v
            r = np.diag(np.array([Q(1+(seed*i+2*i+seed) % 7, 7)
                                  for i in range(8)], object))
            T, T0 = r @ (c*C) @ r, r @ U @ r
            power = np.eye(8, dtype=object)
            for step in range(1, 6):
                power = power @ T
                assert c*np.trace(T0 @ power) <= np.trace(T @ power)
                margins += 1
            n += 1
    print("Q8 exact kernels", n, "ordinary step comparisons", margins)


def contacts():
    rng = np.random.default_rng(918273)
    n = analytic = 0
    mingap, worst = 99., 0.
    P = np.array(list(permutations(range(4))))
    for beta, r, direction in product((64., 256., 4096., 65536.), (1, 3, 9), (-1., 1.)):
        a = 1./sqrt(beta)
        def rotor(i, j):
            t = a*sqrt(i*i+j*j)
            return np.array([np.cos(t), np.sin(t)*i*a/t, np.sin(t)*j*a/t, 0.])
        q = unit(rng.normal(size=(r, 4)))
        q0 = np.array([1., 0., 0., 0.])
        for _ in range(25):
            frames = []
            for v in (rotor(1, 0), rotor(1, direction), rotor(0, 1)):
                center = np.array([q0, v, -q0, np.array([0., 0., 0., 1.])])
                H = mul(q[None, :, :], center[:, None, :])
                frames.append(unit(H+.001*a*unit(rng.normal(size=H.shape))))
            for index, (u, v) in enumerate(zip(frames, frames[1:])):
                score = beta*(np.einsum("jed,ked->jk", u, v)-r)
                gap = beta*np.sum((u[0]-u[1])*(v[0]-v[1]))
                worst = max(worst, near(gap, score[0,0]+score[1,1]-score[0,1]-score[1,0],
                                        1.e-8))
                mingap = min(mingap, abs(gap)/r)
                assert .85*r < abs(gap) < 1.15*r
                assert (gap > 0) == (index == 0 or direction == 1.)
                best = P[np.argmax(score_perms(score, P))]
                assert np.array_equal(best, [0,1,2,3] if gap > 0 else [1,0,2,3])
                b, _, _ = scale(np.exp(score[:2, :2]))
                near(np.linalg.det(b), np.tanh(gap/4.), 1.e-9)
                assert abs(np.linalg.det(b)) <= 1.-np.exp(-abs(gap)/2.)+1.e-11
                n += 1
    # Deterministic radial quadrature checks the three-dimensional ball exponent.
    t = (np.arange(40000)+.5)*pi/40000
    w = 2*np.sin(t)**2/40000
    d = 1-np.cos(t)
    for b in (1., 4., 16., 256., 4096., 65536.):
        c = w @ np.exp(-b*d)
        assert .25 < c*(1+b)**1.5 < 2.
        mass = w[2*d <= 1/b].sum()
        assert .18 < mass*b**1.5 < .5
        for kappa in (0., .1, 1., b, 6*b):
            v = w*np.exp(-kappa*d)
            alpha = (v @ np.cos(t))/v.sum()
            assert (1-alpha)*(1+kappa) > .5
            for h in (-1., -.4, .1, .7, 1.):
                D = b*(1-alpha*h)
                assert 2*D >= b*(1-h)-1.e-10
                density = -kappa*(2*(1-h)+9/b)-log(v.sum())
                assert density >= 1.5*log(b)-80*(1+D)
                analytic += 1
    print("sign and two-row contractions", n, "smallest gap per link %.5f" % mingap,
          "density checks", analytic, "gap residual %.3g" % worst)


def bridges():
    # Exact path allocation with hidden intermediate slots and distinct endpoints.
    # The law on two labelled middle tables is a product of three permanents.
    checked = terms = variants = 0
    err = worst = 0.
    for N in (2, 3, 4):
        idx = np.arange(N)
        ps = np.array(list(permutations(idx)))
        signs = np.array([(-1)**sum(x[i] > x[j] for i, j in combinations(idx, 2)) for x in ps])
        mats = np.eye(N)[ps]
        q = 2 if N != 3 else 3
        for h in (1, 4, 9):
            A = np.array([[1+h*(i+2*j+1) % 7 for j in range(q)] for i in idx], float)
            B = np.array([[2+int(i == j)*h+(2*i+3*j) % 5 for j in range(q)] for i in range(q)], float)
            C = np.array([[2+(i*j+3*j+1) % 5+int(i == j)*h for j in idx] for i in range(q)], float)
            a = np.arange(q)+2.
            b = np.arange(q)[::-1]+3.
            K = (A*a) @ (B*b) @ C
            posterior_terms = perm_products(K, ps)
            Z = posterior_terms.sum()
            Pi = np.einsum('p,pij->ij', posterior_terms/Z, mats)
            seen = np.zeros_like(K)
            total = 0.
            records = []
            for values in product(range(q), repeat=2*N):
                x, y = np.array(values).reshape(2, N)
                prior = a[x].prod()*b[y].prod()
                E = [A[:, x], B[np.ix_(x, y)], C[y]]
                pm = [perm_products(e, ps) for e in E]
                weight = prior*np.prod([t.sum() for t in pm])
                max_wt = prior*np.prod([t.max() for t in pm])
                det_wt = prior*np.prod([abs(t @ signs) for t in pm])
                records.append((weight, max_wt, det_wt))
                T = np.eye(N)
                full = np.ones((len(ps),)*3)
                for s, t in enumerate(pm):
                    T = T @ np.einsum('p,pij->ij', t/t.sum(), mats)
                    full *= t.reshape(tuple(len(t) if p == s else 1 for p in range(3)))
                seen += weight*T
                total += weight
                err = max(err, near(full.sum()*prior/weight, 1.))
                assert det_wt <= weight and max_wt <= weight
                checked += 1
                terms += full.size
            err = max(err, near(total/(Z*factorial(N)**2), 1.), near(seen/total, Pi))
            data = np.array(records)/total
            for col in [1,2]:
                z = data[:, col].sum()
                if z == 0.:
                    # Absolute determinants may vanish for all tables on a finite alphabet.
                    continue
                tv = abs(data[:, 0]-data[:, col]/z).sum()/2
                assert tv <= 1-z + 1.e-12
                variants += 1
            # Independent reversal gives collision probability. Reusing the batch does not.
            posterior = posterior_terms/Z
            hit = np.mean(ps[:, None] == ps[None, :], axis=-1)
            err = max(err, near(posterior @ hit @ posterior, (Pi**2).sum()/N))
            worst = max(worst, abs((Pi**2).sum()/N-1.))
            U = np.ones((N,N))/N
            P = scale(K)[0]
            near(P @ U.T, U)
            near(scale(K*U)[0], P)
    print("intermediate tables", checked, "step permutation triples", terms, "positive replacements", variants,
          "max residual %.3g" % err, "largest same-batch bias %.6g" % worst)


def thinning():
    # Test the reverse search using the actual complement of every selected set.
    checked = reverse = masks = 0
    for n in range(2, 8):
        u = np.arange(n)
        allp = np.array(list(permutations(u)))
        m = len(allp)
        length = np.zeros((m,n), int)
        f = np.tile(u, (m,1))
        g = np.arange(m)[:, None]
        for s in range(1, n+1):
            f = allp[g, f]
            length[(f == u) & (length == 0)] = s
            assert np.array_equal(f == u, (length > 0) & (s % np.maximum(length,1) == 0))
        assert np.min(length) == 1
        assert np.all(np.bincount(length[:,0], minlength=n+1)[1:] == factorial(n-1))
        rev = np.argsort(allp, axis=1)
        for H in range(1, n+1):
            size = 1+(n-1)//(2*H)
            tot = np.zeros_like(length)
            right = np.zeros_like(length)
            for S in combinations(u, size):
                mask = np.zeros(n, bool)
                mask[list(S)] = True
                back = np.tile(u, (m, 1))
                known = ~mask[rev]
                for _ in range(n):
                    pred = rev[g, back]
                    back = np.where(known[g, back], pred, back)
                assert np.all(mask[rev[g, back[:, mask]]])
                hit = back == allp
                right[:, mask] += hit[:, mask]
                tot[:, mask] += 1
                masks += m
                reverse += size*m
            eligible = length <= H
            assert np.all(2*right[eligible] >= tot[eligible])
            checked += length.size
    print("cycle bounds", checked, "contraction subsets", masks, "reverse searches", reverse)


def batch_scores():
    # Every pair of posterior permutations and every observation for two-point laws.
    count = tests = 0
    err = 0.
    for n in (2, 3, 4):
        p = np.array(list(permutations(range(n))))
        rv = np.argsort(p, axis=1)
        index = np.arange(n)
        # T[r,s] is sigma_s^{-1} after sigma_r.
        T = rv[:, p].transpose(1,0,2)
        phi = np.broadcast_to(index, T.shape).copy()
        length = np.zeros_like(T)
        for s in range(1,n+1):
            phi = np.take_along_axis(T, phi, axis=2)
            length[(phi == index) & (length == 0)] = s
        for raw in (np.array([[19., 3.], [2., 5.]]), np.array([[4., 1.], [8., 7.]]),
                    np.array([[1., 51.], [44., 1.]])):
            a = raw/raw.sum()
            xlaw, ylaw = a.sum(1), a.sum(0)
            L = a / np.outer(xlaw, ylaw)
            cutoff = sorted(np.unique(L))
            mass = 0.
            low = np.zeros((len(cutoff),n))
            high = np.zeros(len(cutoff))
            for bits in product(range(2), repeat=2*n):
                x, y = np.array(bits).reshape(2,n)
                matrix = L[np.ix_(x,y)]
                likelihood = perm_products(matrix, p)
                obs = xlaw[x].prod()*ylaw[y].prod()*likelihood.sum()/factorial(n)
                mass += obs
                posterior = likelihood/likelihood.sum()
                joint = obs*np.outer(posterior, posterior)[:, :, None]/n
                score = matrix[index,p][:,None,:]
                for j, c in enumerate(cutoff):
                    high[j] += (joint*((score > c) & (length > 1))).sum()
                    for H in range(1,n+1):
                        low[j,H-1] += (joint*((score <= c) & (length <= H))).sum()
                        tests += length.size
                count += 1
            err = max(err, near(mass,1.))
            for j,c in enumerate(cutoff):
                assert high[j] <= (n-1)/c+1.e-11
                for H in range(1,n+1):
                    assert low[j,H-1] <= 8/log(5)*sqrt(2*H*c/n)+1.e-11
    print("binary observation tables",count,"paired permutation row cutoffs", tests,
          "max probability defect %.3g" % err)


def heat():
    rng = np.random.default_rng(195208)
    cases = permutations_checked = spectral = entropy = 0
    err = 0.
    for d in (4, 7, 10):
        for spread in (.15, .7, 1.3):
            G = rng.normal(size=(d,3))
            S = np.exp(-spread*((G[:, None]-G[None, :])**2).sum(axis=2))+.07*np.eye(d)+.001
            S /= np.linalg.eigvalsh(S)[-1]
            lam, ev = np.linalg.eigh(S)
            assert np.all(lam > 0.)
            for a, n in ((2,4),(2,8),(4,8)):
                T = np.linalg.matrix_power(S,n)
                c = np.sqrt(np.diag(np.linalg.matrix_power(S,a)))
                Z = c @ c
                h = np.linalg.matrix_power(S,n//2)/np.outer(c,c)
                z = T/np.outer(c,c)
                assert np.min(h)>0 and np.max(h) <= 1.+1.e-12
                err = max(err, near((h*c**2) @ h.T,z))
                D = np.sum(T*T)
                err = max(err, near(np.sum((T*T/D)/(z*z)), Z*Z/D))
                X = np.linalg.matrix_power(S,a//2)/c[:, None]
                V = np.linalg.matrix_power(S,n-a)
                err = max(err, near(X @ V @ X.T, z))
                for m in range(2, 8):
                    p = np.array(list(permutations(range(m))))
                    left, right = rng.integers(0,d,size=(2,m))
                    r = z[np.ix_(left, right)]
                    B, u, v = scale(r)
                    assert score_perms(B*r,p).max() < Z+1.e-9
                    permutations_checked += len(p)
                    diag = np.diag(r)
                    e = (B*np.log(m*B)).sum()/m
                    f = -(B*np.log(r)).sum()/m
                    err = max(err, near(e+f, log(m)+np.mean(np.log(u*v)),1.e-8))
                    assert e >= -1.e-10 and f >= -1.e-10
                    assert e+f <= log(Z)-2*np.mean(np.log(diag))+1.e-9
                    entropy += 1
                    P = np.eye(m)[p[np.argmax(score_perms(B,p))]]
                    U = scale(np.exp(rng.uniform(-1, 1,size=(m,m))))[0]
                    for W in (P, np.eye(m), U):
                        assert (B*W*r).sum() <= Z+1.e-9
                        for cutoff in (.01, .2, .6):
                            mask = W*(r>=cutoff)
                            cost = mask @ v
                            M = u @ cost
                            assert M <= Z/cutoff**2+1.e-9
                            G0 = B @ mask.T
                            small = cost>0
                            idx = np.where(small)[0]
                            if M>0.:
                                x = u[small]
                                y = cost[small]
                                X1 = np.sqrt(x*y)[:,None]*X[left[small]]
                                Y1 = np.sqrt(x*y)[:,None]*((mask[small]*v/y[:,None]) @ X[right])
                                C = X1 @ V @ Y1.T
                                s = np.sqrt(x/y)
                                err = max(err, near(C,G0[np.ix_(idx,idx)]*s/s[:,None],1.e-8))
                                assert (X1**2).sum() <= M+1.e-9
                                assert (Y1**2).sum() <= M+1.e-9
                                sv = np.linalg.svd(C, compute_uv=False)
                                lim = np.pad(M*(lam[::-1]**(n-a)),(0,m))
                                assert np.all(sv <= lim[:len(sv)]+1.e-9)
                            for q in (.2,.5,1.):
                                for power in (1, 2, 7):
                                    removed = np.trace(np.linalg.matrix_power(G0,power))
                                    all_terms = np.trace(np.linalg.matrix_power(B @ W.T,power))
                                    upper = M**q*np.sum(lam**(q*(n-a)))
                                    assert removed <= upper+1.e-9
                                    assert all_terms <= removed+power*cutoff**2*np.sum(W/r**2)+1.e-9
                                    spectral += 1
                        cases += 1
    print("thermal chains", cases, "weighted assignments", permutations_checked, "entropy budgets",
          entropy, "spectral truncations", spectral, "max residual %.3g" % err)


def tilted_heat():
    rng = np.random.default_rng(123654)
    comp = loops = ratio = 0
    err = 0.
    worst = 0.
    for d, r, beta in product((3, 6, 11), (1, 2, 4), (.3, 1., 7., 15.)):
        x = unit(rng.normal(size=(d, r, 4))).reshape(d,-1)
        v = rng.uniform(.25, 1., d)
        D = np.sum((x[:, None]-x[None, :])**2,axis=2)/2
        T = np.exp(-beta*D)*np.outer(v,v)
        T /= np.linalg.eigvalsh(T)[-1]
        S = np.linalg.matrix_power
        for _ in range(8):
            a = rng.normal(size=4*r)*sqrt(beta/r)
            y = rng.normal(size=4*r)
            phase = x @ a
            t = T*np.exp(phase[:, None]-phase[None, :])
            upper = exp((a @ a)/(2*beta))
            assert np.linalg.norm(t,2) <= upper+1.e-8
            z = x-y
            lhs = -beta*np.sum(z*z,axis=1)+z @ a
            rhs = -beta*np.sum((z-a/(2*beta))**2,axis=1)+(a@a)/(4*beta)
            err = max(err,near(lhs,rhs))
            comp += len(lhs)
            for n in (2,3,5,7):
                # Three disjoint intervals share one ordinary trace denominator.
                H = S(T,n)
                rest = S(T,3*n)
                weighted = H*np.exp(phase[:, None]-phase[None, :])
                assert np.trace(weighted @ S(T,5*n)) <= upper**n*np.trace(S(T,5*n))+1.e-9
                p = H*np.exp(a[0]*(x[:,0,None]-x[None,:,0]))
                q = H*np.exp(a[1]*(x[:,1,None]-x[None,:,1]))
                s = H*np.exp(a[2]*(x[:,2,None]-x[None,:,2]))
                assert np.trace(p @ q @ s @ rest) <= exp((a[:3]@a[:3])*n/(2*beta))*np.trace(rest)+1.e-9
                for tau in (.1, .5, .9):
                    tilted = H*np.exp((tau*beta/n)*D)
                    bound = np.trace(rest)*(1.-tau)**(-6*r)
                    value = np.trace(S(tilted,3) @ rest)
                    assert value <= bound+1.e-9
                    worst = max(worst,value/bound)
                    loops += 1
        for b in (.1, .5, 1., 2.):
            M = np.exp(-b*D+.3*rng.uniform(-1, 1,size=(d,d)))
            B = scale(M)[0]
            R = M/np.diag(M)[:, None]
            s = np.sum(1.-np.diag(B))
            for alpha in (.12, .5, .9, 1.):
                assert s <= exp(alpha)*np.sum((R**alpha)[~np.eye(d,dtype=bool)])+1.e-9
                ratio += 1
    print("Gaussian coordinate shifts",comp,"rectangle traces",loops,
          "fractional sorting inequalities",ratio,"largest trace ratio %.6g" % worst,
          "shift defect %.3g" % err)


def central_product():
    # SU(2) central convolution from the radial integral for its character multipliers.
    d = np.arange(1, 96)
    x = (np.arange(8192)+.5)*pi/8192
    w = 2*np.sin(x)**2/8192
    char = np.sin(d[:,None]*x)/np.sin(x)[None,:]
    y = np.linspace(.0001, pi-.0001, 256)
    chi_y = np.sin(d[:,None]*y)/np.sin(y)[None,:]
    n = 0
    worst = 0.
    for h in (1, 2, 3, 5, 8):
        for kappa in (.1, .7, 2., 5., 11., 18., 24.):
            k = kappa*np.linspace(.7,1.,h)
            masses = np.exp((np.cos(x)[:,None]-1.)*k)*w[:,None]
            masses /= masses.sum(0)
            c = char @ masses/d[:,None]
            s = c.prod(axis=1)
            density = (d*s) @ chi_y
            peak = (d*d) @ s
            lower = peak*np.exp(-sum(k)*(1.-np.cos(y/h)))
            assert np.all(density <= peak+2.e-9)
            assert np.min(density-lower) > -2.e-9
            worst = max(worst, max(0.,np.max(lower-density)))
            n += len(y)
    print("SU2 convolution/rotation bounds",n,"max absolute lower defect %.3g" % worst)


def controls():
    def theta(x):
        return 1.+2*sum(exp(-x*j*j) for j in range(1,2+int(12/sqrt(x))))
    e = 0.
    for t in (.01,.05,.1,1.,2.,10.,100.,500.):
        e = max(e,near(theta(t),sqrt(pi/t)*theta(pi*pi/t)))
    for k in (16, 64, 256, 4096):
        for L in (8, 32, 256, 4096):
            E = 2*k*asinh(sin(pi/(k*L)))
            assert E*L <= 2*pi+1.e-10
            near((1.-exp(-E*L))**-6, ((1.-exp(-E*L))**-2)**3)
            assert 4*sin(pi/k)**2*log(k)<2.
            assert 3*exp(-.5)*(1-exp(-.5))**2>0.
    assert 8*E < .013 and abs(E*L-2*pi)<1.e-9
    print("compact rotor error %.3g"%e, "Maxwell cube %.9g tube %.9g"%(E*L,8*E))


def cut_flow():
    # EXH48-51. Positive balanced tables with prescribed log multiplier
    # differences, repeated groups, gaps and a non-reversible cycle.
    tests = cuts = groups = 0
    defects = 0.
    for n in range(3, 17):
        for step, mult, shift in product((1, 2, 5), (1, 2, 3), (-.4, .25)):
            v = np.arange(n)//mult*step+shift
            delta = v[:, None]-v[None, :]
            F = np.exp(-abs(delta))/(3*n)
            F[np.arange(n), (np.arange(n)+1) % n] += exp(-step)/4
            F += np.diag(1-F.sum(1))
            z = F*np.exp(-delta)
            assert z.min() > 0. and z.max() <= 1.
            near(F.sum(0), 1.)
            near(F.sum(1), 1.)
            # h = I, g = z^T with counting measure.
            j = np.floor(v).astype(int)
            ticks = np.unique(j)
            R = np.array([(j == k).astype(float) for k in ticks])
            count = R.sum(1)
            R /= count[:, None]
            G = R @ z @ R.T
            gap = ticks[:, None]-ticks[None, :]
            H = G*np.exp(gap/2)
            assert np.all(np.diag(G) >= z.diagonal().min()**2/n-1.e-13)
            assert np.all(G <= n*np.exp(1.-gap)/np.outer(count,count)+1.e-13)
            defects = max(defects,near(np.linalg.det(H), np.linalg.det(G)))
            groups += len(ticks)
            for length in (2, 4, 7):
                omitted = {int(ticks[0])}
                total = 0.
                for s in range(int(ticks[0]), int(ticks[-1])+1):
                    mask = v <= s
                    out = F[np.ix_(mask, ~mask)].sum()
                    back = F[np.ix_(~mask, mask)].sum()
                    defects = max(defects, near(out, back))
                    if s not in omitted:
                        total += out
                    cuts += 1
                assert length*F[delta > length].sum()/2 <= total+1.e-12
                tests += 1
    print("multiplier groups",groups,"integer cuts",cuts,"flow bounds",tests,
          "max residual %.3g" % defects)


def main():
    if not __debug__:
        raise RuntimeError("Unoptimized Python with assertions is required.")
    p = ArgumentParser()
    p.add_argument("--lean", action="store_true")
    args = p.parse_args()
    folds()
    quaternion_convolution()
    contacts()
    bridges()
    thinning()
    batch_scores()
    heat()
    cut_flow()
    tilted_heat()
    central_product()
    controls()
    if args.lean:
        check_lean()


if __name__ == "__main__":
    main()

