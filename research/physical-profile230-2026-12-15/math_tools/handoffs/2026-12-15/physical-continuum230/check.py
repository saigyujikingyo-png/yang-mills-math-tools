"""EXC 230, offline finite tests. No lattice samples or extra source files."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import os
from pathlib import Path
import re
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(23020261227)
COUNTS = Counter()

def lean():
    stamp = "leanprover/lean4:v4.32.0"
    env = os.environ.copy()
    libraries = list(filter(None, env.get("LEAN_PATH", "").split(os.pathsep)))
    roots = [Path(env["VERIFIED_CORE"])] if env.get("VERIFIED_CORE") else []
    for base in (HERE, Path.cwd()):
        roots.extend(p / "VerifiedCore" for p in (base, *base.parents))
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == stamp:
            dirs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in dirs):
                libraries = [str(p) for p in dirs] + libraries
                break
    if not any((Path(p) / "Mathlib").is_dir() for p in libraries):
        raise RuntimeError("Set VERIFIED_CORE to the project with Mathlib built for Lean 4.32.0, or set LEAN_PATH.")
    env["LEAN_PATH"] = os.pathsep.join(libraries)
    code = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe|partial)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert len(names) == len(set(names)) > 0
    assert names == re.findall(r"^#print axioms Continuum230\.(\w+)$", code, re.M)
    run = subprocess.run(["elan", "run", stamp, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                         cwd=HERE, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    run.check_returncode()
    used = re.findall(r"'Continuum230\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    used += [(n, "") for n in re.findall(r"'Continuum230\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in used) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in used)
    print(stamp, "checked", len(names))


def equal(x, y, tol=5e-11):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def le(x, y, tol=3e-11):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol*(1+np.abs(y))), (x, y)


def cond(p):
    @lru_cache(None)
    def projected(indices):
        return p.sum(axis=tuple(i for i in range(p.ndim) if i not in indices), keepdims=True)

    def info(l, r, z):
        assert not (l & r or l & z or r & z)
        q = tuple(frozenset(x) for x in (l | r | z, z, l | z, r | z))
        a, b, c, d = (projected(x) for x in q)
        return np.log(a)+np.log(b)-np.log(c)-np.log(d)
    return info


def circle():
    # Six complete walls (observed bit + private bit) and a genuine return.
    n = 6
    space = np.indices((4,)*n)
    r = lambda i, j: {2*t for t in range(i, j+1)}
    x = lambda i, j: {2*t+1 for t in range(i, j+1)}
    seam = {10, 11}
    for _ in range(5):
        mat = RNG.integers(1, 9, (4, 4))
        mat = mat@mat.T
        mass = np.prod([mat[space[j], space[(j+1) % n]] for j in range(n)], axis=0, dtype=object)
        # A separate exact integer check of the finite transfer normalization.
        assert mass.sum() == np.trace(np.linalg.matrix_power(mat.astype(object), n))
        assert np.array_equal(mass, mass.transpose(5, 4, 3, 2, 1, 0))
        assert np.array_equal(mass, mass.transpose(1, 2, 3, 4, 5, 0))
        p = (mass.astype(float)/float(mass.sum())).reshape((2,)*(2*n))
        i = cond(p)
        scores = {}
        for s, a, b, t in product(range(5), repeat=4):
            if not s <= a < b <= t:
                continue
            l, m, h = r(s, a-1) | x(s, s), r(a, b), r(b+1, t) | x(t, t)
            g = i(l, h, m | seam)
            g0 = i(l, h, m)
            equal(g-g0, i(l, seam, m | h)-i(l, seam, m))
            L, R, X, Y = r(0, a-1), r(b+1, 4), x(0, s), x(t, 4)
            terms = [i(L, R, m | seam), i(X, R, m | L | seam),
                     i(L, Y, m | R | seam), i(X, Y, m | L | R | seam)]
            equal(np.broadcast_to(g, p.shape), np.broadcast_to(sum(terms), p.shape))
            for term in terms:
                le(0., (p*term).sum())
                equal((p*np.exp(-term)).sum(), 1.)
            scores[s, a, b, t] = g
            COUNTS["seam_and_sectors"] += 1
        for s, a, b, t in scores:
            if s < a and a+1 < b:
                equal(scores[s, a, b, t]+scores[s+1, a+1, b, t],
                      scores[s, a+1, b, t]+scores[s+1, a, b, t])
                COUNTS["rectangle"] += 1
        for a, b, c, d in product(range(5), repeat=4):
            if not a < b < c < d:
                continue
            left = [r(a, b-1), x(a, a), x(b, b)]
            right = [r(c+1, d), x(d, d), x(c, c)]
            prefix = r(b, c) | seam
            terms = []
            for j, l in enumerate(left):
                for k, h in enumerate(right):
                    z = prefix.union(*left[:j], *right[:k])
                    terms.append(i(l, h, z))
            defect = (scores[b, b, c, c]-scores[a, a, c, c]-
                      scores[b, b, d, d]+scores[a, a, d, d])
            equal(defect, sum(terms[::2])-terms[4])
            le(0., np.sum(p*defect))
            COUNTS["positive_mixed_differences"] += 1


def cuts():
    # Integer laws on seven columns. Check pointwise identities before taking logs.
    for _ in range(5):
        w = RNG.integers(1, 80, (2,)*7)
        def weight(row, pos):
            return int(w[tuple(row[j] if j in pos else slice(None) for j in range(7))].sum())
        for row in product(range(2), repeat=7):
            def q(l, r, z):
                return Fraction(weight(row, l|r|z)*weight(row, z),
                                weight(row, l|z)*weight(row, r|z))
            for j in range(1, 6):
                z = {6}
                h, t = {j-1}, {j}
                l, r = set(range(j-1)), set(range(j+1, 6))
                u = q(l|h, r|t, z)
                assert u == q(l, r|t, z)*q(h, r, z|l)*q(h, t, z|l|r)
                l0, r0 = (l|h)-{0}, (r|t)-{5}
                assert u == q(l0, r|t, z)*q({0}, r0, z|l0)*q({0}, {5}, z|l0|r0)
                COUNTS["exact_prefix_splits"] += 1


def psi(a, x):
    return -np.expm1(a*np.log(x)) + a*(x-1.)


def capped(a, x):
    c = a**(-1/(1-a))
    return np.where(x <= c, psi(a, x), psi(a, c) + a*(1-c**(a-1))*(x-c))


def coeff(a):
    return a**(-a/(1-a))/(1-a)


def tangent():
    for a in (.002, .01, .06, .2, .35, .5):
        c = a**(-1/(1-a))
        z = np.r_[np.exp(RNG.uniform(-15, 15, 1000)), c, 1.]
        p = RNG.uniform(0.01, 1, (len(z), 7))
        p /= p.sum(axis=1, keepdims=True)
        q = np.exp(RNG.uniform(-10, 10, p.shape))
        q /= q.sum(axis=1, keepdims=True)
        r = q/p
        y = z[:, None]*r
        le((1-c**(a-1))*psi(a, z), capped(a, z))
        le(capped(a, z), psi(a, z))
        slope = a*(1-np.minimum(z, c)**(a-1))
        cost = capped(a, y)-capped(a, z[:, None])-slope[:, None]*(y-z[:, None])
        le(cost, (c**a)*psi(a, r), 2.e-8)
        le(np.sum(p*capped(a, y), axis=1)-capped(a, z), c**a*np.sum(p*psi(a, r), axis=1),
           2.e-8)
        equal(coeff(a), c**a/(1-c**(a-1)))
        COUNTS["tangent_steps"] += len(z)


def score(a, s):
    t = np.abs(s)
    return -np.expm1(-a*t)*(-np.expm1(-(1-a)*t))/(1+np.exp(-t))


def two_roots(p, a):
    # p has shape (contexts, first endpoint, second endpoint), total mass one.
    context = p.sum(axis=(1, 2))
    condp = p / context[:, None, None]
    prod = condp.sum(axis=1, keepdims=True)*condp.sum(axis=2, keepdims=True)
    d = np.sum(p*psi(a, prod/condp))
    direct = condp[:, :, :, None, None]*condp[:, None, None, :, :]
    swapped = direct.swapaxes(2, 4)
    log_odds = np.log(direct)-np.log(swapped)
    w = score(a, log_odds)
    le(0., w)
    le(w, 1.)
    le(w, a*(1-a)*log_odds**2/2)
    dst = np.sum(context[:, None, None, None, None]*direct*w)
    equal(dst, np.sum(context[:, None, None, None, None]*direct*psi(a, swapped/direct)))
    le(d, dst)
    COUNTS["paired_cells"] += len(context)
    return d, dst


def two_chains():
    for _ in range(24):
        p = np.exp(RNG.uniform(-8, 8, (2, 2, 2, 2, 2, 2, 2)))
        p /= p.sum()
        info = cond(p)
        L, R, z = {1, 2, 3}, {4, 5, 6}, {0}
        j = info(L, R, z)
        for a in (.03, .1, .5):
            d = np.sum(p*psi(a, np.exp(-j)))
            for threshold in (.06, .8, 2.):
                le(p[j>=threshold].sum()*psi(a, np.exp(-threshold)), d)
            outer = inner = paid = 0.
            total = np.zeros_like(p)
            order_l, order_r = RNG.permutation(sorted(L)), RNG.permutation(sorted(R))
            for m, e in enumerate(order_l):
                z1 = z | set(order_l[:m])
                row = info({e}, R, z1)
                dp = np.sum(p*psi(a, np.exp(-row)))
                outer += dp
                di = 0.
                for n, f in enumerate(order_r):
                    z2 = z1 | set(order_r[:n])
                    t = info({e}, {f}, z2)
                    total += t
                    perm = sorted(z2)+[e, f]
                    residual = sorted(set(range(p.ndim))-set(perm))
                    local = p.transpose(perm+residual).reshape(2**len(z2), 2, 2, -1).sum(axis=-1)
                    pair, cost = two_roots(local, a)
                    equal(pair, np.sum(p*psi(a, np.exp(-t))))
                    di += pair
                    paid += cost
                le(dp, coeff(a)*di)
                inner += di
            equal(total, j)
            le(d, coeff(a)*outer)
            le(d, coeff(a)**2*inner)
            le(d, coeff(a)**2*paid)
            COUNTS["double_chain"] += 1


def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def geodesic(u, v, t):
    angle = np.arccos(np.clip(u@v, -1, 1))
    tangent = unit(v-(u@v)*u)
    c, s = np.cos(angle*t[:, None]), np.sin(angle*t[:, None])
    return angle, c*u+s*tangent, angle*(-s*u+c*tangent)


def staples():
    # Finite positive mixtures of pairs of six-staple fields.
    nodes, weights = np.polynomial.legendre.leggauss(40)
    t, w = (1+nodes)/2, weights/2
    for _ in range(64):
        beta = RNG.uniform(1., 5.)
        left, right = unit(RNG.normal(size=(2, 11, 6, 4))).sum(axis=2)
        x, y, u, v, a, b = unit(RNG.normal(size=(6, 4)))
        u, v = unit(u+1.8*x), unit(v+1.8*y)
        lam, U, dU = geodesic(x, u, t)
        mu, V, dV = geodesic(y, v, t)
        le(1-U@a, 5*(2-a@x-a@u))
        le(1-V@b, 5*(2-b@y-b@v))
        le(lam**2, np.pi**2*(2-a@x-a@u))
        le(mu**2, np.pi**2*(2-b@y-b@v))
        for ang in (lam, mu):
            r = 1-t[t<.5]
            le(1/8, r*(np.sin(r*ang)/np.sin(ang))**2)
        def logz(i, j):
            return np.logaddexp.reduce(beta*(left@i+right@j))
        diff = logz(x, y) + logz(u, v) - logz(x, v) - logz(u, y)
        q = np.exp(beta*((U@left.T)[:, None, :]+(V@right.T)[None, :, :]))
        q /= q.sum(axis=-1, keepdims=True)
        A = (dU@left.T)[:, None, :]
        B = (dV@right.T)[None, :, :]
        cov = np.sum(q*A*B, axis=-1)-(q*A).sum(axis=-1)*(q*B).sum(axis=-1)
        equal(diff, beta**2*w@cov@w, 5.e-9)
        le(diff**2, beta**4*w@(cov**2)@w, 1.e-8)
        COUNTS["mixed_derivative"] += 1
    assert Fraction(1, 200)+Fraction(199, 200)==1
    assert Fraction(28+70+70, 199)<1


def gaussian_windows():
    # The mean of the hidden variables is independent of all differences.
    # The last column is a separate noise for each recorded coordinate.
    for k in (8, 12, 16, 20, 24):
        eps = k**-3
        for a, b in ((1, k//2), (k//4, k//2), (k//4, 3*k//4), (1, k-1)):
            y = np.zeros((k+2, 2*k+3))
            y[0, 0] = y[-1, k] = 1.
            y[1:-1, :k+1] = np.diff(np.eye(k+1), axis=0)
            y[:, k+1:] = eps*np.eye(k+2)
            L = y[:a+1].sum(axis=0)
            M = y[a+1:b+1]
            R = y[-1]-y[b+1:-1].sum(axis=0)
            orth = np.linalg.qr(M.T)[0]
            right = R-(R@orth)@orth.T
            le(1/(b-a+1), right@right)
            orth2 = np.linalg.qr(np.vstack((L, M)).T)[0]
            err = R-(R@orth2)@orth2.T
            le(err@err, (k+2)*eps**2)
            res = R-L-M.sum(axis=0)
            equal(res@res, (k+2)*eps**2)
            COUNTS["gaussian_gap"] += 1


def windows():
    for k in (16, 32, 64, 128, 256, 512, 1024, 2048):
        theta = k**(-1/(2*k))
        T = np.array([[1+theta, 1-theta], [1-theta, 1+theta]])/2
        assert np.all(np.linalg.eigvalsh(T)>0) and T.min()>0
        equal(np.trace(np.linalg.matrix_power(T, 4*k)), 1+k**(-2))
        for m in (k//2, 3*k//4, k, 5*k//4, 3*k//2):
            raw = np.linalg.matrix_power(T, m)*np.linalg.matrix_power(T, 4*k-m)
            q = raw/raw.sum()
            r = (theta**m+theta**(4*k-m))/(1+theta**(4*k))
            equal(q, np.array([[1+r, 1-r], [1-r, 1+r]])/4)
            ell = np.log(4*q)
            mean = np.sum(q*ell)
            var = np.sum(q*(ell-mean)**2)
            equal(mean, ((1+r)*np.log1p(r)+(1-r)*np.log1p(-r))/2)
            equal(var, (1-r**2)*np.arctanh(r)**2)
            if k==2048:
                le(abs(mean/r**2-.5), .007)
                le(abs(var/r**2-1), .02)
            COUNTS["overlap_chain"] += 1
        # From far to near, conditioning on discarded coordinates and all
        # earlier retained ones is independent of each initial window width.
        for h in (1, k//8, k//4, k//2):
            outside = set(range(h+1, k+1))
            for e in range(1, h+1):
                assert outside | set(range(e+1, h+1)) == set(range(e+1, k+1))
                COUNTS["prefix_invariance"] += 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O.")
    circle()
    cuts()
    tangent()
    two_chains()
    staples()
    gaussian_windows()
    windows()
    print("seed", 23020261227)
    for k, n in sorted(COUNTS.items()):
        print(k, n)
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
