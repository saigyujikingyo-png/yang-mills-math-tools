"""DT220. Deterministic checks of the finite path, spectral, and Wilson calculations."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
from pathlib import Path
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
import math
import re
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2201226)
counts = Counter()


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((lib / "Mathlib").is_dir() for lib in libs)
    path = HERE / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(sorry|admit|unsafe|partial|axiom)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    prints = re.findall(r"^#print axioms (\w+)", src, re.M)
    assert names and len(set(names)) == len(names) and sorted(prints) == sorted(names)
    r = subprocess.run(["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(path)],
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(r.stdout, end="")
    r.check_returncode()
    results = re.findall(r"'Turn220\.(\w+)' depends on axioms: \[([^\]]+)\]", r.stdout)
    results.extend((s, "") for s in
                   re.findall(r"'Turn220\.(\w+)' does not depend on any axioms", r.stdout))
    assert sorted(s for s, _ in results) == sorted(names)
    for name, ax in results:
        assert not ax or set(ax.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, ax)
    print(version, len(results), "theorems checked")


def close(x, y, atol=4.e-9):
    if not np.allclose(x, y, rtol=atol, atol=atol):
        raise AssertionError((np.max(np.abs(np.asarray(x)-y)), atol))


def le(x, y, atol=4.e-9):
    if not np.all(np.asarray(x) <= np.asarray(y) + atol*(1+np.abs(y))):
        raise AssertionError((np.max(np.asarray(x)-y), atol))


def pos(*shape):
    return np.exp(RNG.uniform(-2., 2., size=shape))


def chain(mats):
    out = mats[0]
    for a in mats[1:]:
        out = out @ a
    return out


def largest(x):
    return np.linalg.svd(x, compute_uv=False)[0]


def spec(x):
    return np.linalg.svd(x, compute_uv=False)


def ks(x):
    return np.sum(x*x)


def psort(x):
    return np.linalg.eigvalsh(x)[::-1]


def arc_fold(plus, minus):
    """Both arrays start and end at the same walls. Distinct side data are allowed."""
    assert len(plus) == len(minus) >= 2
    return [np.einsum("ij,ik->ijk", plus[0], minus[0]).reshape(len(plus[0]), -1),
            *(np.kron(a, b) for a, b in zip(plus[1:-1], minus[1:-1])),
            np.einsum("ij,kj->ikj", plus[-1], minus[-1]).reshape(-1, plus[-1].shape[1])]


def law(kernels):
    left = [np.ones(len(kernels[0]))]
    right = [None]*len(kernels)+[np.ones(kernels[-1].shape[1])]
    for k in kernels:
        left.append(left[-1]@k)
    for j in reversed(range(len(kernels))):
        right[j] = kernels[j]@right[j+1]
    n = left[-1].sum()
    p = [x*y/n for x, y in zip(left, right)]
    t = [k*np.outer(left[i], right[i+1]) / (n*np.sqrt(np.outer(p[i], p[i+1])))
         for i, k in enumerate(kernels)]
    for i, a in enumerate(t):
        close(a@np.sqrt(p[i+1]), np.sqrt(p[i]))
        close(a.T@np.sqrt(p[i]), np.sqrt(p[i+1]))
    close(chain(t)*np.sqrt(np.outer(p[0], p[-1])), chain(kernels)/n)
    return p, t


def pair_returns(a, b, mu, p):
    return np.diag(np.linalg.matrix_power((a.T@a)@(b@b.T), p))/mu


def two_sides(left, mid, right, a, b, mask):
    """Euclidean coordinates. Exact two-sided Gibbs projection and its defect."""
    full = np.einsum("u,uv,vw,w->uvw", np.sqrt(left), a, b, np.sqrt(right))
    joint = full.transpose(1, 0, 2).reshape(len(mid), -1)
    close(joint.sum(axis=1), mid)
    norm = joint/np.sqrt(np.outer(mid, joint.sum(axis=0)))
    bath = norm@norm.T
    r, l = a.T@a, b@b.T
    mean = (r+l)/2
    one = np.eye(len(mid))
    y = np.linalg.inv(one+mean)
    h1 = (a/np.sqrt(left[:, None]))[:, None, :]
    h2 = (b.T/np.sqrt(right[:, None]))[None, :, :]
    h = (h1+h2).reshape(norm.shape[1], -1)*np.sqrt(joint.sum(axis=0)[:, None])
    rem = norm.T - h@y
    delta = (r-l)@y
    close(bath-2*mean@y, rem.T@rem + delta.T@delta/2)
    improved = np.linalg.solve(2*one-bath, bath)
    le(0., psort(improved-mean))
    le(0., psort(bath-improved))
    close(improved@np.sqrt(mid), np.sqrt(mid))
    if np.linalg.norm(r@l-l@r) > 1e-8:
        counts["noncommuting"] += 1
    x = (a*mask)@b
    roots = spec(x)
    gm = np.sqrt(np.outer(mask, mask))
    for op in (mean, improved, bath):
        s = psort(op*gm)
        le(roots, np.pad(s, (0, max(0, len(roots)-len(s))))[:len(roots)])
        counts["root_bounds"] += len(roots)
    for p in (1, 2, 3, 5, 8):
        d = pair_returns(a, b, mid, p)
        close(mid@d, (spec(a@b)**(2*p)).sum())
        close(d, np.diag(np.linalg.matrix_power(l@r, p))/mid)
        if p>=2:
            lr, U = np.linalg.eigh(r)
            ll, V = np.linalg.eigh(l)
            lr, ll = np.maximum(0., lr), np.maximum(0., ll)
            x, y = (U*lr**(p/2))@U.T, (V*ll**(p/2))@V.T
            cross = (lr**p)@((U.T@V)**2)@(ll**p)
            comm = ks(x@y-y@x)/2
            direct = np.trace(x@y@x@y)
            close(direct, cross-comm)
            close(cross, (ks(x@x)+ks(y@y)-ks(x@x-y@y))/2)
            ordered = (spec(a@b)**(2*p)).sum()
            le(ordered, direct)
            if p==2:
                close(ordered, direct)
            counts["direction_defects"] += 1
        e = (roots**(2*p)).sum()
        le(e, np.dot(mask**(2*p), mid*d))
        for op in (improved, bath):
            tr = np.trace(np.linalg.matrix_power(op*gm, 2*p))
            le(e, tr)
            le(tr, mask**(2*p) @ np.diag(np.linalg.matrix_power(op, 2*p)))
        counts["local_moments"] += 1
    counts["projection_defects"] += 1


def weighted(t, p, positions, lengths):
    """Positive integer lengths with reciprocal sum one."""
    assert sum(Fr(1, h) for h in lengths) == 1
    z = list(t)
    alt = list(t)
    for i, r in zip(positions, lengths):
        a, b = t[2*i:2*i+2]
        mid = p[2*i+1]
        d = pair_returns(a, b, mid, r)
        w = d**(-1/(2*r))
        z[2*i] = a*w
        le((spec((a*w)@b)**(2*r)).sum(), 1.)
        mean = (a.T@a+b@b.T)/2
        da = np.diag(np.linalg.matrix_power(mean, 2*r))/mid
        alt[2*i] = a*(da**(-1/(2*r)))
    base = np.outer(p[0], p[-1])
    ratio = chain(t)/np.sqrt(base)
    for partial in (chain(z), chain(alt)):
        le(ks(partial), 1.)
        le(np.sum(np.sqrt(ratio*base)*partial), 1.)
        counts["weighted_flows"] += 1


def flag(t, masks):
    """Distribution of the hit count, as operators. No step permutations."""
    coeff = [np.eye(t[0].shape[0])]
    for i, g in enumerate(masks):
        a, b = t[2*i:2*i+2]
        d, f = (a*g)@b, (a*(1-g))@b
        nxt = [np.zeros((len(t[0]), b.shape[1])) for _ in range(len(coeff)+1)]
        for j, x in enumerate(coeff):
            nxt[j] += x@f
            nxt[j+1] += x@d
        coeff = nxt
    close(sum(coeff), chain(t))
    return coeff


def hit_blocks(t, p, masks):
    """Substochastic hits, their genuine new marginals, and the kernels between hits."""
    m = len(masks)
    assert len(t) == 2*m
    P, D, F, roots, ends, tilde = [], [], [], [], [], []
    for i, g in enumerate(masks):
        a, b = t[2*i:2*i+2]
        P.append(a@b)
        d = (a*g)@b
        D.append(d)
        F.append((a*(1-g))@b)
        z, w = np.sqrt(p[2*i]), np.sqrt(p[2*i+2])
        u, v = np.sqrt((d@w)/z), np.sqrt((d.T@z)/w)
        roots.append(u)
        ends.append(v)
        if g.max() == 0.:
            tilde.append(d.copy())
        else:
            tilde.append(d/np.outer(u, v))
            close(largest(tilde[-1]), 1.)
            close((tilde[-1]@ (v*w)), u*z)
        close(d, tilde[-1]*np.outer(u, v))
    s = [[np.zeros((len(ends[i]), len(roots[j]))) for j in range(m)] for i in range(m)]
    for i in range(m):
        skip = np.eye(len(ends[i]))
        for j in range(i+1, m):
            s[i][j] = skip*np.outer(ends[i], roots[j])
            skip = skip@F[j]
    S = np.block(s)
    le(largest(S), 1.)
    u = np.concatenate([x*np.sqrt(p[2*i]) for i, x in enumerate(roots)])
    v = np.concatenate([x*np.sqrt(p[2*i+2]) for i, x in enumerate(ends)])
    le(S@u, v)
    le(S.T@v, u)
    counts["clock_contractions"] += 1
    return P, D, F, roots, ends, tilde, S


def PathTest(kernels, masks, powers):
    """Finite test for the ordered chain. Matrices use counting measure including weights.

    Returns the path-level return profiles, exact hit-count transforms, and all
    iterated bounds for the requested positive integer powers.
    """
    p, t = law(kernels)
    m = len(masks)
    P, D, F, roots, ends, tilde, S = hit_blocks(t, p, masks)
    coeff = flag(t, masks)
    moments = {q: np.mean([np.sum(spec(d)**(2*q)) for d in tilde])
               for q in powers}
    x = np.eye(len(p[0]))
    a = []
    for i in range(m):
        a.append(x*roots[i])
        x = x@P[i]
    x = np.eye(len(p[-1]))
    c = [None]*m
    for i in reversed(range(m)):
        c[i] = ends[i][:, None]*x
        x = P[i]@x
    shifts = np.cumsum([len(w) for w in ends])[:-1]
    T = chain(t)
    base = np.outer(p[0], p[-1])
    ratio = T/np.sqrt(base)
    score = [pair_returns(t[2*i], t[2*i+1], p[2*i+1], m) for i in range(m)]
    frames = []
    last = float("inf")
    for n in range(1, m+1):
        for i in range(m):
            check = (sum(flag(t[2*i+2:], masks[i+1:])[n-1:], np.zeros_like(c[i]))
                     if i+1<m else np.eye(len(p[-1]))*int(n == 1))
            close(c[i], ends[i][:, None]*check)
            le(largest(c[i]), 1.)
        d = [b@z for b, z in zip(tilde, c)]
        H = np.mean([ks(w) for w in d])
        w = sum(b@z for b, z in zip(a, d))/m
        expected = sum(max(j-n+1, 0)*u/m for j, u in enumerate(coeff))
        close(w, expected)
        le(ks(w), H)
        le(np.sum(np.sqrt(ratio*base)*w), math.sqrt(H))
        if n == 1:
            le(H, moments[1])
        else:
            for q in powers:
                le(H, moments[q]**(1/q)*last**(1-1/q))
                counts["clock_interpolations"] += 1
        for threshold in (-.2, .2, 1., 3.):
            event = ratio>=math.exp(threshold)
            le(np.sum(event*np.sqrt(base)*w), math.sqrt(H)*math.exp(-threshold/2))
            counts["flag_tail_bounds"] += 1
        c = np.split(S@np.concatenate(d), shifts, axis=0)
        le(np.mean([ks(w) for w in c]), H)
        frames.append((H, w))
        counts["clock_steps"] += 1
        last = H
    ky_fan_checks(F, roots, ends, tilde, coeff, frames)
    return score, moments, frames


def paths():
    """Cross-check conditioned, folded circular chains and genuinely distinct arms."""
    for z in range(104):
        m = 2+z % 7
        sizes = RNG.integers(2, 6, 2*m+1)
        first = [pos(u, v) for u, v in zip(sizes, sizes[1:])]
        kernels = first
        if z % 3 == 0:
            mid = [sizes[0], *RNG.integers(2, 4, 2*m-1), sizes[-1]]
            back = [pos(u, v) for u, v in zip(mid, mid[1:])]
            kernels = arc_fold(first, back)
            close(chain(kernels), chain(first)*chain(back))
            counts["folded_chains"] += 1
        p, t = law(kernels)
        masks = []
        for i in range(m):
            a, b = t[2*i:2*i+2]
            q = RNG.uniform(.05, 1., a.shape[1])
            if z % 2 == 0:
                q = (q > .4).astype(float)
            if (z+i) % 17 == 0:
                q *= 0.
            masks.append(q)
            two_sides(*p[2*i:2*i+3], a, b, RNG.uniform(.01, 1.7, len(q)))
        weighted(t, p, range(m), [m]*m)
        if m >= 3:
            weighted(t, p, [0, m-1, m//2], (2, 3, 6))
        score, moments, frames = PathTest(kernels, masks, (1, 2, 3, 5, 8, 16))
        assert len(score) == len(frames) == m and len(moments) == 6
        # Moving factors at a joint leaves the law and every forward operator alone.
        new = [r.copy() for r in kernels]
        for i in range(len(new)-1):
            x = pos(new[i].shape[1])**5
            new[i] *= x
            new[i+1] /= x[:, None]
        pp, tt = law(new)
        for x, y in zip(p+t, pp+tt):
            close(x, y)
        counts["ordered_chains"] += 1


def enumerate_binary():
    """All paths, including dependence of accepted positions on intermediate states."""
    for m, salt in product(range(1, 7), range(6)):
        kernels = [np.array([[3+i, 1+salt], [2+(i+salt)%7, 7+i%3]], dtype=float)
                   for i in range(2*m)]
        masks = [np.array([int((i+salt)%3 != 0), int((i+salt)%2 == 0)], dtype=float)
                 for i in range(m)]
        p, t = law(kernels)
        go = flag(t, masks)
        ret = [pair_returns(t[2*i], t[2*i+1], p[2*i+1], m) for i in range(m)]
        total = int(chain(kernels).sum())
        ratio = chain(t)/np.sqrt(np.outer(p[0], p[-1]))
        table = np.zeros((m+1, 2, 2), dtype=np.int64)
        test = 0.
        for x in product(range(2), repeat=2*m+1):
            weight = math.prod(int(u[i, j]) for i, j, u in zip(x, x[1:], kernels))
            hits = int(sum(g[j] for g, j in zip(masks, x[1::2])))
            table[hits, x[0], x[-1]] += weight
            d = math.prod(a[j] for a, j in zip(ret, x[1::2]))
            test += weight/total * math.sqrt(ratio[x[0], x[-1]]) * d**(-1/(2*m))
        assert int(table.sum()) == total
        close(table/total, np.asarray(go)*np.sqrt(np.outer(p[0], p[-1])))
        le(test, 1.)
        counts["enumerated_paths"] += 2**(2*m+1)
    # Failure of the uncorrected skip operator: every third block accepts.
    n = 16
    t = [np.array([[1.]]) for _ in range(2*n)]
    p = [np.ones(1) for _ in range(2*n+1)]
    masks = [np.array([float(i % 3 == 0)]) for i in range(n)]
    _, _, f, _, _, _, s = hit_blocks(t, p, masks)
    unweighted = np.zeros_like(s)
    for i in range(n):
        prob = 1.
        for j in range(i+1, n):
            unweighted[i, j] = prob
            prob *= f[j].item()
    assert largest(unweighted)>2.2
    close(largest(s), 1.)



def partial_sums(x, d):
    return np.cumsum(np.pad(x, (0, max(0, d-len(x))))[:d])


def ky_fan_checks(F, roots, ends, tilde, coeff, frames):
    """All Ky Fan orders and both single-power bounds. Also test the derivative
    independently, by integrating it on the exact singular-value intervals."""
    m = len(F)
    d = min(coeff[0].shape)
    decomp = [np.linalg.svd(w, full_matrices=False) for w in tilde]
    masks = [np.outer(x, y) for x, y in zip(roots, ends)]
    weight = [np.linalg.norm(x[:, None]*u, axis=0)*np.linalg.norm(v*y, axis=1)
              for (u, s, v), x, y in zip(decomp, roots, ends)]
    for r, (_, K) in enumerate(frames, 1):
        major = (m-r+1)/(m*r)
        right = [s**r for _, s, _ in decomp]
        le(partial_sums(spec(K), d), major*sum(partial_sums(w, d) for w in right))
        upper = sum(min(np.linalg.norm(x), x@a) for x, a in zip(right, weight))
        le(math.sqrt(ks(K)), major*upper)
        le(spec(K).sum(), major*sum(x@a for x, a in zip(right, weight)))
        counts["ky_fan_sums"] += d
        counts["weighted_spectra"] += 1
    if counts["integrated_chains"] >= 20:
        return
    grid = np.unique(np.clip(np.r_[0., 1., np.concatenate([s for _, s, _ in decomp])], 0., 1.))
    nodes, weights = np.polynomial.legendre.leggauss((m+1)//2)
    L = 2*m+3  # no alias of the polynomial or of the triangular filter
    z = np.exp(2j*math.pi*np.arange(L)/L)
    ns = np.arange(m+1)
    integrated = np.zeros((m, *coeff[0].shape))
    for a, b in zip(grid, grid[1:]):
        if b-a < 1.e-12:
            continue
        for node, beta in zip(nodes, weights):
            xi = (a+b+(b-a)*node)/2
            V = [((u*np.minimum(s/xi, 1.))@v)*w for (u, s, v), w in zip(decomp, masks)]
            dV = [((u*(s>xi))@v)*w for (u, s, v), w in zip(decomp, masks)]
            ranks = [np.count_nonzero(s>xi) for _, s, _ in decomp]
            bounds = sum(np.minimum(1+np.arange(d), j) for j in ranks)
            # Directions clipped but never permuted. Compute Theta at all unit roots.
            prefix = np.broadcast_to(np.eye(len(F[0])), (L, len(F[0]), len(F[0])))
            phi = np.zeros_like(prefix)
            zz = z[:, None, None]
            for f, t, dt in zip(F, V, dV):
                block = f+zz*t
                le(np.linalg.svd(block, compute_uv=False), 1.)
                phi = phi@block + prefix@(zz*dt)
                prefix = prefix@block
            le(np.cumsum(np.linalg.svd(phi, compute_uv=False), axis=1), bounds)
            H = np.fft.fft(phi, axis=0)/L
            close(H.imag, 0.)
            close(H[m+1:], 0.)
            for r in range(1, m+1):
                factor = (m-r+1)/m*xi**(r-1)
                # Actual derivative and independent Fejer / Poisson multipliers.
                mult = np.maximum(ns-r+1, 0)/m*xi**np.maximum(ns-1, 0)
                actual = np.tensordot(mult, H[:m+1].real, axes=1)
                fejer = abs(sum(z**i for i in range(m-r+1)))**2/(m-r+1)
                close(fejer.mean(), 1.)
                fft_mult = np.mean(fejer[:, None]*z[:, None]**(ns[None, :]-m), axis=0)
                close(mult, factor*fft_mult*xi**abs(ns-r))
                le(partial_sums(spec(actual), d), factor*bounds)
                integrated[r-1] += beta*(b-a)/2*actual
                counts["fejer_derivatives"] += 1
            counts["quadrature_nodes"] += 1
    close(integrated, np.array([w for _, w in frames]))
    counts["integrated_chains"] += 1


def sharp_cases():
    """Scalar Bernoulli masks, exact cancellation at r=m, and exact
    rational triangle counts for the filters independent of the spectral tests."""
    for m in range(1, 27):
        for r in range(1, m+1):
            h = m-r+1
            for n in range(m+1):
                val = sum(0 <= i+n-m < h for i in range(h))
                assert val == max(n-r+1, 0)
                for x in (Fr(1, 4), Fr(7, 9), Fr(1)):
                    assert (val*x**(r-1)*x**abs(n-r) ==
                            max(n-r+1, 0)*x**max(0, n-1))
                    counts["exact_filters"] += 1
    for d, m in product((1, 2, 8), (1, 2, 6)):
        t = np.eye(d)*.9 + .1*np.ones((d, d))/d
        for mask in (0., .25, 1.):
            data = [t for _ in range(2*m)]
            score, _, frames = PathTest(data, [mask*np.ones(d) for _ in range(m)], (1, 2, 7))
            assert len(score)==m
            if mask==1.:
                close(spec(frames[-1][1]), spec(t@t)**m/m)
                counts["ky_fan_equalities"] += d


def rare_spikes():
    # For n=2 actually construct the finite table. Then use its explicit
    # spectral formula in dimensions too large to realize as dense matrices.
    n = 2
    M = math.ceil(math.exp(n*n))
    mu = np.r_[1-1/n, np.full(M, 1/(n*M))]
    pi = np.sqrt(np.outer(mu, mu))
    t = (1-n**-4)*np.eye(len(mu)) + n**-4*pi
    close(pair_returns(t, t, mu, n), 1+(1-n**-4)**(4*n)*(1/mu-1))
    g = np.zeros_like(mu)
    g[0] = 1.
    q = (t*g)@t
    den = q@np.sqrt(mu)/np.sqrt(mu)
    close(spec(q/np.sqrt(np.outer(den, den))), np.r_[1., np.zeros(M)])
    for n in (2, 4, 8, 16, 32, 64, 128, 256):
        log_p = n*n+math.log(n)
        log_d = np.logaddexp(0., log_p+math.log1p(-math.exp(-log_p))+
                              4*n*math.log1p(-n**-4))
        le(n-1/n, log_d/n)
        hit = 1-(1-1/n)**n
        le(1-math.exp(-1), hit)
        le(hit, 1-math.exp(-1)+1/n)
        counts["rare_spikes"] += 1


def comparisons():
    """Same interval spectra, different diagonal return and masks. Misaligned blocks."""
    for n in (3, 5, 8, 12, 16):
        m = 4
        d = n*n
        p = np.ones(d)/d
        pi = np.ones((d, d))/d
        vals = []
        for u in (np.arange(d)//n, np.minimum(n-1, np.arange(d))):
            cut = (u[:, None] == u[None, :]).astype(float)
            proj = cut / cut.sum(axis=0)
            a = (1-1/n)**(1/(2*m))
            b = n**(-4/(2*m))
            t = (1-a)*pi+(a-b)*proj+b*np.eye(d)
            s = np.linalg.matrix_power(t, 2*m)
            v = pair_returns(t, t, p, m)
            close(v, np.diag(s@s)/p)
            vals.append((psort(s), v, float(np.sum(s[s*d>=n/2]))/d))
            # The large classes, or just the last class.
            mask = (u==n-1).astype(float)
            f = t@mask
            w = (t*mask)@t/np.sqrt(np.outer(f, f))
            r = (spec(w)**(2*m)).sum()
            h = mask.mean()
            lam = b**2/(a+(1-a)*h)
            close(spec(w), np.r_[1., np.full(int(mask.sum())-1, lam),
                                 np.zeros(len(mask)-int(mask.sum()))])
            le(r, 1.+n*n*(b*b/a)**(2*m))
            counts["localized_examples"] += 1
        close(vals[0][0], vals[1][0])
        assert vals[0][2] > .55 and vals[1][2] <= 1/n
        le(n/4, vals[0][1].min())
        le(vals[1][1][-1], 1+2/n)
        # Perpendicular surviving directions.
        u = np.arange(d)//n
        same = (u[:, None] == u[None, :])/n
        v = np.arange(d) % n
        other = (v[:, None] == v[None, :])/n
        a, b = [(1-1/d)*x+pi/d for x in (same, other)]
        close(a@b, pi)
        close(pair_returns(a, b, p, m), 1.)
        le(1.+(n-1)*(1-1/d)**(4*m), pair_returns(a, a, p, m))
        counts["misaligned_pairs"] += 1


def mass_trials():
    """Rational finite checks of normalized hits and inhomogeneous Schur contractions."""
    for i, a, h in product(range(1, 9), range(1, 18), range(1, 10)):
        p = Fr(a, 20)
        x = Fr((i*a+h) % 25, 25)
        y = Fr((i+3*h+a) % 23, 23)
        d = Fr(h, 10)
        w = p*x + (1-p)*y
        assert d*w**i <= d*(p*x**i + (1-p)*y**i)
        assert x**i >= 1+i*(x-1)
        v = (p*x+(1-p)*y)/2
        assert (x*y*p*(1-p)) <= v*v
        counts["fraction_checks"] += 1


def qmul(u, v):
    a, b = u[..., :1], v[..., :1]
    w, z = u[..., 1:], v[..., 1:]
    return np.concatenate((a*b-(w*z).sum(axis=-1, keepdims=True),
                           a*z+b*w+np.cross(w, z)), axis=-1)


def qinv(u):
    return u*np.array([1., -1., -1., -1.])


def quat(*shape):
    z = RNG.normal(size=(*shape, 4))
    return z/np.linalg.norm(z, axis=-1, keepdims=True)


def fields(s, on=True):
    n = 6*s
    x = np.arange(n)
    h = np.minimum(1., np.maximum(0., np.minimum(x-s, 5*s-x)/s))
    theta = math.pi/s*np.einsum('i,j,k->ijk', h, h, h)*float(on)
    links = np.zeros((n, n, n, 3, 4))
    links[..., 0] = 1.
    links[..., 2, 0] = np.cos(theta)
    links[..., 2, 1] = np.sin(theta)
    return links


def rectangles(s):
    out = []
    for i in range(2*s, 3*s):
        for j in range(s):
            lower = (i, j, 2*s+j)
            v = list(lower)
            path = []
            for axis, count, dirn in ((1, 2*s, 1), (2, s, 1), (1, 2*s, -1), (2, s, -1)):
                for _ in range(count):
                    if dirn==-1:
                        v[axis] -= 1
                    path.append((tuple(v)+(axis,), dirn))
                    if dirn==1:
                        v[axis] += 1
            assert tuple(v)==lower
            out.append(path)
    assert len({e for path in out for e, _ in path}) == 6*s**3
    return out


def words(links, paths):
    out = np.zeros((len(paths), 4))
    out[:, 0] = 1.
    for lift in zip(*paths):
        q = np.stack([links[k] if d > 0 else qinv(links[k]) for k, d in lift])
        out = qmul(out, q)
    return out


def magnetic(x):
    val = 0.
    for a in range(3):
        for b in range(a+1, 3):
            left = qmul(x[..., a, :], np.roll(x[..., b, :], -1, axis=a))
            right = qmul(x[..., b, :], np.roll(x[..., a, :], -1, axis=b))
            val += .5*ks(left-right)
    return val


def transform(x, g):
    return np.stack([qmul(qmul(g, x[..., i, :]), qinv(np.roll(g, -1, axis=i)))
                     for i in range(3)], axis=-2)


def wilson():
    for s in (1, 2, 3, 4):
        u, v = fields(s), fields(s, False)
        paths = rectangles(s)
        target = np.tile(np.array([1., 0., 0., 0.]), (s*s, 1))
        close(words(u, paths), -target)
        close(words(v, paths), target)
        le(magnetic(u), 216*math.pi**2/s)
        raw = magnetic(u)
        sides = (6*s,)*3
        for h in (1, 2, 3):
            first = transform(u, quat(*sides))
            last = transform(v, quat(*sides))
            close(magnetic(first), raw)
            close(words(first, paths), -target)
            close(words(last, paths), target)
            # Gauge-covariant costs on the strips joining opposite loop words.
            start = first
            diss = np.zeros(s*s)
            for ell in range(2*h):
                end = last if ell+1 == 2*h else quat(*sides, 3)
                normal = quat(*sides)
                shifted = transform(end, normal)
                close(words(shifted, paths)[:, 0], words(end, paths)[:, 0])
                e = .5*np.sum((start-shifted)**2, axis=-1)
                diss += np.array([sum(e[key] for key, _ in path) for path in paths])
                start = end
                counts["electric_faces"] += 6*s**3
            le(1./(6*s*h), diss)
            le(s/(6*h), diss.sum())
            counts["electric_strips"] += len(paths)
    for h in tuple(range(1, 81))+(10000,):
        s = 1024*h
        assert 216*(2*h-1)*10/s < s/(100*h)
        for b in (8, 16, 32, 64, 128, 256):
            # The binary ball bound via summing 3^(-j) over all words.
            size = sum(math.comb(b, j) for j in range(b//4+1))
            assert size**4 <= 3**b*Fr(4, 3)**(4*b) < Fr(2**4, 1)**b
            counts["code_constants"] += 1
    # Endpoint tilts approximating a code and arbitrary acceptance at the center.
    for n, g0, steps in product((4, 8, 16, 32), (.15, .36, .8), (1, 4, 16)):
        b = 1.e-6/n**2
        x = b*pos(n, n)
        np.fill_diagonal(x, 1.)
        alpha = pos(n)
        beta = pos(n)
        raw = x*np.outer(alpha, beta)
        q = raw*np.outer(1/alpha, 1/beta)
        mark = RNG.uniform(.02, 1., size=(n, n))
        di = RNG.uniform(0., 1., size=n)
        di[:(n+1)//2] = g0
        np.fill_diagonal(mark, di)
        hit = mark*q
        delta = hit.sum()/q.sum()
        v = hit/np.sqrt(np.outer(hit.sum(axis=1), hit.sum(axis=0)))
        keep = int(np.count_nonzero(di>=delta/2))
        le(n*delta/4, keep)
        le(keep*.99, np.sum(spec(v)**(2*steps)))
        counts["tilted_codes"] += 1


def canon(cov, left, right):
    a = np.linalg.cholesky(cov[np.ix_(left, left)])
    b = np.linalg.cholesky(cov[np.ix_(right, right)])
    r = np.linalg.solve(a, cov[np.ix_(left, right)])
    return spec(np.linalg.solve(b, r.T).T)


def maxwell():
    for k in (4, 5, 6, 7):
        n = 2*k
        nt = 4*k
        d = np.roll(np.eye(nt), -1, axis=0)-np.eye(nt)
        p = np.roll(np.eye(2*n), -1, axis=0)-np.eye(2*n)
        for mu in (0., .08, .39, 1., 2.):
            # D. A scalar mode on the temporal circle folded with its reverse.
            for j in range(0 if mu>0 else 1, 2*k):
                omega = mu**2+4*math.sin(math.pi*j/(4*k))**2
                theta = 2*math.asinh(math.sqrt(omega)/2)
                cov = np.linalg.inv(d.T@d+omega*np.eye(nt))
                for s in range(3, n-1, 2):
                    u, v = s-1, s+1
                    r = canon(cov, [u, nt-u], [v, nt-v])
                    direct = []
                    for fun in (math.cosh, math.sinh):
                        rr = fun(u*theta)*fun((n-v)*theta)/(fun(v*theta)*fun((n-u)*theta))
                        direct.append(math.sqrt(rr))
                    close(r, direct)
                    counts["maxwell_D"] += len(r)
            # W. Fold the actual periodic return together with a pinned arm.
            for pol in ("T", "C"):
                if pol=="C" and mu==0.:
                    continue
                ix = [np.arange(s*nt, (s+1)*nt) for s in range(2*n)]
                if pol=="T":
                    q = np.kron(p.T@p, np.eye(nt))+np.kron(np.eye(2*n), d.T@d+mu**2*np.eye(nt))
                    keep = np.ones(len(q), dtype=bool)
                    keep[np.arange(1, n)*nt] = False
                    cov = np.zeros_like(q)
                    cov[np.ix_(keep, keep)] = np.linalg.inv(q[np.ix_(keep, keep)])
                    for s in range(1, n):
                        ix[s] = ix[s][1:]
                else:
                    q = np.eye(nt*2*n)
                    for s in range(2*n):
                        e = d[:, 1:] if 1 <= s < n-1 else d
                        block = np.linalg.inv(mu**2*np.eye(nt)+e@e.T)
                        q += np.kron(np.outer(p[s], p[s]), block)
                    cov = np.linalg.inv(q)
                theta = []
                for j in range(int(pol=="T"), nt):
                    theta.append(2*math.asinh(math.sqrt(mu**2+4*math.sin(math.pi*j/(2*nt))**2)/2))
                for j in range(nt):
                    theta.append(2*math.asinh(math.sqrt(mu**2+4*math.sin(math.pi*j/nt)**2)/2))
                w = np.array(theta)
                for s in range(3, n-1, 2):
                    u, v = s-1, s+1
                    ell = min(u-1, n-v-1)
                    if not ell:
                        continue
                    r = canon(cov, np.r_[ix[u], ix[2*n-u]], np.r_[ix[v], ix[2*n-v]])
                    upper = 1/(np.cosh(2*w)+np.tanh(ell*w)*np.sinh(2*w))
                    # Dirichlet bound at either remote cut. The zero mode is read by continuity.
                    low = 1/(np.cosh(2*w)+np.divide(np.sinh(2*w), np.tanh(ell*w),
                                                    out=np.full_like(w, 2/ell), where=w>0))
                    le(np.sort(low)[::-1], r)
                    le(r, np.sort(upper)[::-1])
                    le(r.max(), 1-1.e-5/k)
                    counts["maxwell_W"] += len(r)
    # Continuum-frequency Riemann sums. The one set of oscillators is DG50.
    vals = []
    for h in (.25, .125, .0625, .03125):
        u = np.arange(1, math.ceil(5/h)+1)*h
        v = np.arange(0, math.ceil(10/h)+1)*(h/2)
        w = np.arange(0, math.ceil(40/h)+1)*(h/8)
        z = v[:, None]**2+w[None, :]**2
        mult = np.outer(np.where(v==0., 1., 2.), np.where(w==0., 1., 2.))
        positive = sum(np.sum(-np.log1p(-np.exp(-2*math.pi*np.sqrt(a*a+z)))*mult) for a in u)
        j0 = np.sum(-np.log1p(-np.exp(-2*math.pi*np.sqrt(z[z>0])))*mult[z>0])
        vals.append(h**3*(6*positive+3*j0))
        counts["Maxwell_terms"] += (len(u)+1)*len(v)*len(w)-1
    assert all(vals[j] > vals[j+1] for j in range(len(vals)-1))
    assert abs(vals[-1]-8*math.pi**2/15)<.1
    print("DG50 base, truncated frequencies", *[f"{v:.6f}" for v in vals])



def hetero_masks():
    """DT29b for unequal inverse times, multiple flags per site, and masks
    reading arbitrary whole three-layer states, including both ends."""
    for trial in range(60):
        m = 2+trial%8
        sizes = RNG.integers(2, 6, 2*m+1)
        p, t = law([pos(u, v) for u, v in zip(sizes, sizes[1:])])
        R = 60
        coeff = {0: np.eye(sizes[0])}
        budget = 0.
        tot = 0
        major, major2 = np.zeros(min(sizes[0], sizes[-1])), 0.
        z = np.exp(2j*math.pi*RNG.uniform())
        for i in range(m):
            a, b = t[2*i:2*i+2]
            tau = pos(3, a.shape[0], a.shape[1], b.shape[1])
            tau /= tau.sum(axis=0, keepdims=True)
            pieces = np.einsum('uv,vw,duvw->duw', a, b, tau)
            close(sum(pieces), a@b)
            powers = [0, 2+int(RNG.integers(0, 4)), 1+int(RNG.integers(0, 5))]
            blocks = [0, R//powers[1], R//powers[2]]
            tot += max(blocks)
            out = {}
            deform = pieces[0].astype(complex)
            for j, (w, steps) in enumerate(zip(pieces, blocks)):
                for n, x in coeff.items():
                    out[n+steps] = out.get(n+steps, 0.)+x@w
                if j==0:
                    continue
                u, v = np.sqrt(p[2*i]), np.sqrt(p[2*i+2])
                x, y = np.sqrt(w@v/u), np.sqrt(w.T@u/v)
                D = w/np.outer(x, y)
                left, s, right = np.linalg.svd(D, full_matrices=False)
                close(s[0], 1.)
                f = s**powers[j]
                c = np.linalg.norm(f)
                cp = f@(np.linalg.norm(left*x[:, None], axis=0)*np.linalg.norm(right*y, axis=1))
                budget += min(c, cp)*steps/R
                major += steps/R*partial_sums(f, len(major))
                major2 += steps/R*cp
                deform += z**steps*((left*np.exp(2j*math.pi*RNG.random(len(s))))@right)*np.outer(x, y)
                counts["variable_labels"] += 1
            le(largest(deform), 1.)
            coeff = out
        T = chain(t)
        close(sum(coeff.values()), T)
        K = sum(max(n/R-1., 0.)*x for n, x in coeff.items())
        le(partial_sums(spec(K), len(major)), max(tot/R-1., 0.)*major)
        le(math.sqrt(ks(K)), max(tot/R-1., 0.)*budget)
        le(spec(K).sum(), max(tot/R-1., 0.)*major2)
        le(np.sum(K*np.sqrt(np.sqrt(np.outer(p[0], p[-1]))*T)), math.sqrt(ks(K)))
        counts["variable_chains"] += 1


def true_return():
    """Exact enumeration of open reports and reweighting by the ordinary
    return. Recalculate both denominators at each report."""
    for d, k in product((2, 4, 7), (2, 3, 4, 5)):
        u = pos(d, d)
        S = u@u.T + np.eye(d)
        S /= largest(S)
        Sk = np.linalg.matrix_power(S, k)
        c = np.sqrt(np.diag(Sk))
        Sb = Sk@Sk
        Z = ks(Sb)
        z = Sb/np.outer(c, c)
        le(z, 1.)
        M = c@Sb@c
        Gamma = M/Z
        le(1., Gamma)
        le(Gamma, np.trace(Sk)/Z)
        weights = [RNG.uniform(.02,.98, size=(d, d)) for j in range(k)]
        totalQ = totalP = hs = raw = 0.
        for bits in product(range(2), repeat=k):
            kernels = []
            for bit, w in zip(bits, weights):
                kernels.extend([S*(w if bit else 1-w), S])
            kernels[0] *= c[:, None]
            kernels[-1] = kernels[-1]*c
            q = chain(kernels)
            Qf = q.sum()/M
            q /= q.sum()
            kappa = (q*z).sum()
            Pf = Gamma*Qf*kappa
            totalQ += Qf
            totalP += Pf
            joint = q*z/kappa
            ratio = joint/np.outer(joint.sum(axis=1), joint.sum(axis=0))
            p, t = law(kernels)
            base = np.sqrt(np.outer(p[0], p[-1]))
            close(chain(t)*base, q)
            masks = [RNG.uniform(0., 1., d) for i in range(k)]
            coeff = flag(t, masks)
            r = (k+1)//2
            K = sum(max(0, n-r+1)/k*entry for n, entry in enumerate(coeff))
            K23 = sum((max(0, n-r+1)/k)**(2/3)*entry for n, entry in enumerate(coeff))
            E = np.sum(ratio**(1/3)*K23*base*z/kappa)
            A = math.sqrt(ks(z*K))
            le(E, (A/kappa)**(2/3))
            le(A, math.sqrt(ks(K)))
            raw += Pf*E
            hs += Qf*A
            counts["open_reports"] += 1
        close(totalQ, 1.)
        close(totalP, 1.)
        le(raw, (Gamma*hs)**(2/3))
        counts["true_returns"] += 1
    for n in (4, 16, 64, 256, 1024):
        small = n**(-3/2)
        le(n*(4*n*n*small)**2/(4*n*n)+4*(1-n*small)**2, 8.)
        close(n*small*(1/small)**(1/3), 1.)
        counts["holder_equalities"] += 1


def sharp_proportions():
    for delta in (.3, .6, .9):
        old = 0.
        for e in (24, 36, 72, 144, 288, 576):
            n = 1 << e
            r = math.ceil(delta*n)
            h = math.floor(n*(delta-1/math.sqrt(math.log(n))))
            q = -math.log(n)/(2*r)
            rho = math.exp(h*q-(n-h)/n**3)
            le(n*math.log1p(math.exp(2*r*q)), 1.)
            assert n*rho*rho > old
            old = n*rho*rho
            # Stable even for correlations below the floating-point unit.
            mean = .5*math.log1p(-rho*rho)+rho*math.atanh(rho)
            var = (1-rho*rho)*math.atanh(rho)**2
            assert mean >= .499*rho*rho and var <= 2*rho*rho
            counts["sharp_proportions"] += 1



def finite_frequency_sums():
    """DT43 on actual grid frequencies at a central cut. Only a bounded
    frequency window is summed. Omit the return's untrapped zero pair."""
    rows = []
    for k, power in ((24, 6), (64, 8), (176, 11)):
        a = power/k
        # Each signed transverse axis is accounted for with its actual
        # multiplicity. The truncated nonzero ranges are far from Nyquist.
        lim = math.floor(3.5/a)
        v, w = np.arange(2*lim+1), np.arange(8*lim+1)
        mu2 = 4*np.sin(math.pi*v/(8*k))[:, None]**2+4*np.sin(math.pi*w/(32*k))**2
        mult = np.outer(np.where(v>0, 2., 1.), np.where(w>0, 2., 1.))
        ell = k-3  # s=k-1, s odd on all three grids
        sums = []
        for step in (1, 2):
            terms = []
            for j in range(step*lim+1):
                theta = 2*np.arcsinh(.5*np.sqrt(mu2+4*math.sin(math.pi*j/(4*k*step))**2))
                if j==0:
                    theta = theta.copy()
                    theta[0,0] = 1.
                c, s = np.cosh(2*theta), np.sinh(2*theta)
                t = np.tanh(ell*theta)
                row = []
                for den in (c+s/t, c+s*t):
                    vals = -np.log(-np.expm1(-2*power*np.log(den)))
                    if j==0:
                        vals[0,0] = 0.
                    row.append(6*a**3*np.sum(vals*mult))
                terms.append(row)
                counts["grid_frequencies"] += theta.size-int(j==0)
            terms = np.array(terms)
            sums.append((terms[0]/2+terms[1:].sum(axis=0), terms[0]+2*terms[1:].sum(axis=0)))
        D = 2*sums[0][0]
        W = sums[1][0]+sums[0][1]
        le(D[0], D[1])
        le(W[0], W[1])
        print(f"DT43 window k={k} p={power} D={D[0]:.6f}..{D[1]:.6f}"
              f" W={W[0]:.6f}..{W[1]:.6f}")
        rows.append(np.r_[D, W])
    target = np.array([16.,16.,32.,32.])*math.pi**2/15
    assert np.all(abs(rows[-1]/target-1)<.01)
    assert np.all(abs(rows[-1]-target)<abs(rows[0]-target))


def controls():
    for k in (64, 4096, 1 << 18):
        z = 2*k*math.asinh(math.sin(math.pi/k))
        le(2*math.pi-z, 22/k**2)
        le(2*k*math.asinh(math.sin(math.pi/k**2)), 2*math.pi/k)
        le(4*math.sin(math.pi/k)**2*math.log(k), 0.1)
        close(8*math.sin(math.pi/4)**2, 4.)
        counts["limit_controls"] += 4


if __name__ == "__main__":
    assert len(sys.argv)==1 or sys.argv[1:]==["--lean"]
    paths()
    enumerate_binary()
    sharp_cases()
    rare_spikes()
    comparisons()
    mass_trials()
    wilson()
    maxwell()
    finite_frequency_sums()
    controls()
    hetero_masks()
    true_return()
    sharp_proportions()
    for key, value in sorted(counts.items()):
        print(f"{key:28s} {value}")
    if "--lean" in sys.argv:
        lean()
