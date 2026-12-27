"""Offline audits for GRP. All examples are finite, with no production data."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from collections import Counter
import os
import re
import subprocess
import sys

import numpy as np


counts = Counter()
rng = np.random.default_rng(242017)
worst = [0.0, 0.0]


def same(x, y, msg="equality"):
    a = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
    worst[0] = max(worst[0], a)
    if not a < 5e-10:
        raise AssertionError((msg, a))


def upper(x, y, msg="upper"):
    a = float(np.max(np.asarray(x) - np.asarray(y)))
    worst[1] = max(worst[1], a)
    if not a < 5e-10:
        raise AssertionError((msg, a))


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.getenv("VERIFIED_CORE", here.parents[3] / "VerifiedCore"))
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib build cache required for --lean")
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    axioms = re.findall(r"'Grip242\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms += [(x, '') for x in re.findall(
        r"'Grip242\.(\w+)' does not depend on any axioms", proc.stdout)]
    expected = re.findall(r'^theorem (\w+)', path.read_text(), re.MULTILINE)
    assert len(expected) == 87
    assert sorted(x for x, _ in axioms) == sorted(expected)
    allowed = {'propext', 'Classical.choice', 'Quot.sound'}
    assert all(set(a.split(', ')) <= allowed for _, a in axioms if a)
    counts['lean'] = len(axioms)


def incidence():
    """Classify every four-dimensional plaquette, with the physical cuts."""
    for n, m, h, d, margin in product((5, 7), (8, 12, 16), (1, 2, 3), (1, 2, 3), (1, 2)):
        if margin + d >= m // 2:
            continue
        dim = (n, m, 3, 3)
        xl, xr = margin, margin + d
        # Regions along x are G, positive arm, H, reflected arm.
        def region(x):
            x %= m
            if x < xl or x >= m-xl:
                return 'G'
            if x < xr:
                return '+'
            if x < m-xr:
                return 'H'
            return '-'

        def plus(v, i):
            z = list(v)
            z[i] = (z[i]+1) % dim[i]
            return tuple(z)

        def label(v, i):
            t, x = v[:2]
            if (i == 0 and t >= h) or (i != 0 and t > h):
                return 'return'
            bottom = i != 0 and t in (0, h)
            wall = i != 1 and x in (xl, xr, m-xl, m-xr)
            if bottom:
                if wall or region(x) in ('+', '-'):
                    return 'F'
                return region(x)
            if wall:
                return 'X' if x in (xl, m-xl) else 'Y'
            return 'bulk' + region(x)

        for v in product(*(range(s) for s in dim)):
            t, x = v[:2]
            for i, j in combinations(range(4), 2):
                sides = {label(v, i), label(v, j), label(plus(v, j), i),
                         label(plus(v, i), j)}
                counts['plaquettes'] += 1
                if 'return' in sides:
                    assert sides <= {'return', 'F', 'G', 'H'}
                    continue
                # Interface-only faces qualify for either adjacent piece.
                pieces = [{'F', 'G', 'X', 'bulkG'}, {'F', 'H', 'Y', 'bulkH'},
                          {'F', 'X', 'Y', 'bulk+'}, {'F', 'X', 'Y', 'bulk-'}]
                assert any(sides <= s for s in pieces), (v, i, j, sides)
                if not sides.isdisjoint({'X', 'Y'}):
                    counts['touch_wall'] += 1
                if {'X', 'Y'} <= sides:
                    assert d == 1 and 1 in (i, j)
                    counts['both_walls'] += 1
                if i != 0 and t in (0, h):
                    assert sides <= {'F', 'G', 'H'}
        counts['geometries'] += 1


# Variables below use counting measures on a 6-site space circle.
# Each F-coordinate packages the two adjacent spins, in reflected order.
shape = (4, 4, 4, 4) + (2,) * 8
F, G, H, X, Y = (0, 1, 2, 3), (4, 5), (6, 7), (8, 9), (10, 11)
U = (0, 1, 4, 6)
V = (2, 3, 5, 7)
ROWS = (U, V)
D = ((0, 2, 8, 10), (1, 3, 9, 11))


def marg(p, a):
    return p.sum(axis=tuple(i for i in range(len(shape)) if i not in a),
                 keepdims=True)


def draw(a):
    return rng.normal(size=tuple(d if i in a else 1 for i, d in enumerate(shape)))


def log(x):
    return np.log(x, where=(x > 0), out=np.zeros_like(x, dtype=float))


def expect(p, score):
    return float((p * score).sum())


def kl(p, q):
    if np.any((p > 0) & (q <= 0)):
        raise AssertionError("missing support")
    return expect(p, log(p) - log(q))


def info(p, x, y, f=()):
    return log(marg(p, x+y+f)) + log(marg(p, f)) - log(marg(p, x+f)) - log(marg(p, y+f))


def mi(p, x, y, f=()):
    return expect(p, info(p, x, y, f))


def conditional(p, x, f):
    den = marg(p, f)
    return np.divide(marg(p, f+x), den,
                     out=np.zeros_like(marg(p, f+x)), where=den > 0)


def action(p, W):
    ref = W * np.sqrt(marg(p, U) * marg(p, V))
    upper(ref.sum(), 1)
    a = kl(p, ref)
    upper(0, a)
    return a


def matrix(w):
    return marg(w, U+V).squeeze().transpose(U+V).reshape(64, 64)


def spins(n):
    ix = np.arange(2**n)
    return 2*((ix[:, None] >> np.arange(n-1, -1, -1)) & 1) - 1


def energy(s):
    return (s * np.roll(s, 1, axis=-1)).sum(axis=-1)


def transfer(n, space, time):
    z = spins(n)
    u = energy(z)
    raw = np.exp(space*(u[:, None]+u[None, :])/2 + time*(z @ z.T))
    root = np.linalg.eigvalsh(raw)[-1]
    return raw/root, root


def unroll(index):
    # U or V in (F+,F-,G,H) array order to physical-site spin index.
    a, b, g, h = np.unravel_index(index, (4, 4, 2, 2))
    return g*32 + a*8 + h*4 + (b % 2)*2 + b//2


def ising(n, jx, jt):
    """Retain both real time arms. Independently build the x-gap majorant."""
    S, root = transfer(6, jx, jt)
    st = S @ S
    ret = np.linalg.matrix_power(S, n-2)
    whole = st @ ret
    K = np.trace(whole)
    f0, f1, f2, f3, g0, g1, h0, h1, xp, xm, yp, ym = np.ogrid[
        tuple(slice(0, d) for d in shape)]
    ia = g0*32+f0*8+h0*4+2*(f1 % 2)+f1//2
    ib = g1*32+f2*8+h1*4+2*(f3 % 2)+f3//2
    seq = spins(6)
    e = energy(seq)
    Xp, Xm, Yp, Ym = [2*z-1 for z in (xp, xm, yp, ym)]
    def ends(i):
        return seq[ia, i] + seq[ib, i]
    tau = Xp*ends(1) + Yp*ends(2) + Ym*ends(4) + Xm*ends(5)
    w = np.exp(jx*((e[ia]+e[ib])/2 + Xp*Yp + Xm*Ym) + jt*tau)/root**2
    w *= (2*np.cosh(jt*ends(0)+jx*(Xp+Xm)) *
          2*np.cosh(jt*ends(3)+jx*(Yp+Ym)))
    p = w * ret[ia, ib] / K
    same(marg(w, U+V), st[ia, ib], 'actual short integral')
    same(p.sum(), 1)
    same(marg(p, U), whole.diagonal()[ia]/K)
    same(marg(p, V), whole.diagonal()[ib]/K)
    perm = unroll(np.arange(64))
    same(matrix(w), st[np.ix_(perm, perm)])
    swap = (1, 0, 3, 2, 4, 5, 6, 7, 9, 8, 11, 10)
    same(p.transpose(swap), p)
    W, _ = transfer(n, jt, jx)
    s2 = W @ W
    z2 = np.trace(s2)
    z6 = np.trace(s2 @ s2 @ s2)
    J = z2**2/z6
    d = np.sqrt(s2.diagonal())
    q = d[:, None]*W*d[None, :]
    upper(q.sum(), z2)
    t = (spins(n)+1)//2
    iw = np.array([2*t[:, i, None] + t[None, :, i] for i in (0, 2)])
    idx = ((4*iw[0]+iw[1])*2+t[:, 1, None])*2+t[None, :, 1]
    single = np.bincount(idx.ravel(), q.ravel(), minlength=64)
    single /= single.sum()
    pp = marg(p, D[0]+D[1]).transpose(D[0]+D[1]+G+H).reshape(64, 64)
    upper(pp, J * np.outer(single, single))
    same(pp, pp.T)
    upper(0, np.linalg.eigvalsh(pp)[0])
    for _ in range(20):
        low = rng.random(64)
        upper((low @ pp.sum(axis=1))**2, low @ pp @ low)
        counts['mirrored_events'] += 1
    fh = log(st[ia, ib]) - (log(marg(p, U))+log(marg(p, V)))/2
    iuv = info(p, U, V)
    upper(expect(p, np.exp(iuv-fh)), np.trace(ret)/K)
    counts['circles'] += 1
    counts['retained_cells'] += int(p.size)
    return p, w, fh, J


def audit(p, w, fh, J):
    local = [info(p, (x,), (y,), (a, b)) for a, b, x, y in D]
    j = [info(p, (0, 1, a), (2, 3, b)) for a, b in (G, H)]
    ixy = info(p, X, Y, F)
    score = fh-j[0]-j[1]-ixy
    upper(expect(p, np.exp(score/4)), 1, "GRP12")
    upper(expect(p, np.exp((fh-j[0]-j[1]-sum(local)-np.log(J))/6)), 1)
    for trial in range(7):
        lf = .4*(draw(F+G+X) + draw(F+H+Y) + draw(F+X+Y))
        norm = np.linalg.svd(matrix(w*np.exp(lf)), compute_uv=False)[0]
        z = lf - np.log(norm)
        upper(expect(p, np.exp((score+z)/4)), 1)
        if trial == 0:
            q = p
        else:
            # Includes zero cells, correlated selection, and seeing both gaps.
            sel = rng.normal(size=shape)
            tilt = sel + .6*draw(G+H) + .2*draw(X+Y)
            q = p*np.exp(tilt)*(sel < 1.1-.45*trial)
            q /= q.sum()
        a = kl(q, p)
        R = marg(q, F+X+Y)*conditional(q, G, F+X)*conditional(q, H, F+Y)
        R1 = marg(q, F+G+H)*conditional(q, X, F+G)*conditional(q, Y, F+H)
        for part in (F+X+Y, F+G+X, F+H+Y):
            same(marg(q, part), marg(R, part))
        for part in (F+G+H, F+G+X, F+H+Y):
            same(marg(q, part), marg(R1, part))
        t = lambda v: sum(mi(v, (gi,), (hi,), (2*i, 2*i+1))
                          for i, (gi, hi) in enumerate(zip(G, H)))
        tq, tr = t(q), t(R)
        aq, ar = action(q, w), action(R, w)
        same(ar, action(R, w*np.exp(z))+expect(q, z), 'GRP11')
        d, d1 = kl(q, R), kl(q, R1)
        same(aq - ar, d-(tq-tr)/2, 'GRP7 cost')
        big = mi(q, G+X, H+Y, F)
        i = mi(q, X, Y, F)
        gh = mi(q, G, H, F)
        same(d, big-i)
        same(d1, big-gh)
        jf = mi(q, (0, 1), (2, 3))
        jg, jh = (mi(q, (0, 1, x), (2, 3, y)) for x, y in (G, H))
        uv = mi(q, U, V)
        same(gh, tq+uv-jg-jh+jf, 'GRP8')
        br = a - kl(marg(q, U+V), marg(p, U+V))
        dd = sum(kl(marg(q, row), marg(p, row)) for row in ROWS)/2
        upper(br+dd, a)
        same(uv-aq, expect(q, fh)-br-dd, 'GRP9')
        same(i, expect(q, fh)-jg-jh+jf-br-dd+(tq+tr)/2+d1+ar, 'GRP10')
        upper(expect(q, score+z), 4*a)
        both = mi(q, D[0], D[1])
        upper(both, a+np.log(J))
        ii = sum(mi(q, (x,), (y,), (c, e)) for c, e, x, y in D)
        fb = mi(q, D[0][:2], D[1][:2])
        lx = mi(q, D[0][:3], D[1][:3])
        ry = mi(q, (0, 2, 10), (1, 3, 11))
        same(i-ii, both+fb-lx-ry, 'GRP15')
        upper(expect(q, fh+z)-jg-jh-4*a-np.log(J), expect(q, sum(local)))
        upper(expect(q, fh+z)-jg-jh-2*a-np.log(J), ii)
        counts['screened_identities'] += 1
        counts['zero_selectors'] += int(np.any(q == 0))
        for d0 in D:
            pp, qq = [marg(b, d0).squeeze().reshape(16, 2, 2) for b in (p, q)]
            ratio = qq/pp
            mass = 1/ratio.max()
            joint_low = [log(b) + log(b.sum(axis=(1, 2), keepdims=True))
                         -log(b.sum(axis=1, keepdims=True))
                         -log(b.sum(axis=2, keepdims=True)) for b in (pp, qq)]
            delta = (log(ratio) + log(qq.sum(axis=(1, 2), keepdims=True) /
                                      pp.sum(axis=(1, 2), keepdims=True))
                     - log(qq.sum(axis=1, keepdims=True)/pp.sum(axis=1, keepdims=True))
                     - log(qq.sum(axis=2, keepdims=True)/pp.sum(axis=2, keepdims=True)))
            same((joint_low[1]-joint_low[0]-delta)*qq, 0)
            for cut in (-1., -.1, .05, .25, .6):
                for v in (.7, 1.4, 2.5):
                    upper(qq[joint_low[1] < cut + 2*np.log(mass) - 2*v].sum(),
                          pp[joint_low[0] < cut].sum()/mass + 2*np.exp(-v))
                    counts['screened_tails'] += 1
    for d0 in D:
        pp = marg(p, d0).squeeze().reshape(16, 2, 2)
        pf = pp.sum(axis=(1, 2))
        pair = pp[:, :, :, None, None] * pp[:, None, None, :, :] / pf[:, None, None, None, None]
        swapped = pair.transpose(0, 1, 4, 3, 2)
        cost = (log(pair)-log(swapped))/2
        same(expect(pair, np.exp(-2*cost)), 1)
        i = (log(pp)+log(pf)[:, None, None]-log(pp.sum(axis=1, keepdims=True))
             -log(pp.sum(axis=2, keepdims=True)))
        for v in (.2, 1., 3., 7.):
            for b in (-2., -.1, .05, .25, .5):
                upper(pair[cost < b-v].sum(), 2*pp[i < b].sum()+2*np.exp(-v))
                counts['cross_tails'] += 1
        for _ in range(8):
            cand = rng.random(pp.shape)**4
            cand /= cand.sum()
            norm = np.sqrt(cand.sum(axis=1, keepdims=True) * cand.sum(axis=2, keepdims=True))
            nuc = np.linalg.svd(cand/norm, compute_uv=False).sum(axis=1)
            mean = cand.sum(axis=(1, 2)) @ nuc
            for b in (-.1, .05, .25, .5, 1.):
                upper(np.minimum(pp, cand).sum(), pp[i < b].sum()+np.sqrt(mean/np.exp(b)))
                counts['nuclear'] += 1


def pressure_test():
    for n in (4, 5, 6, 7):
        for jx, jt in ((.1, .4), (.3, .3), (.65, .4), (.45, .86)):
            audit(*ising(n, jx, jt))


def incidence_counterexample():
    """Check the private-wall spectrum by direct sums and a separate Gram count."""
    for p in (2, 3, 5, 7):
        a, x, y = np.indices((p, p, p)).reshape(3, -1)
        n = len(a)
        for offset in range(p):
            c = p*((a[:, None]+a[None, :]+x[:, None]*x[None, :]
                    -y[:, None]*y[None, :]+offset) % p == 0).astype(np.int64)-1
            # Integer identity, including characteristic two.
            gram = ((x[:, None] == x[None, :]) & (y[:, None] == y[None, :])) * (
                p*(a[:, None] == a[None, :]).astype(np.int64) - 1)
            assert np.array_equal(c @ c.T, n*gram)
            assert not np.any(c.sum(axis=0)) and not np.any(c.sum(axis=1))
            counts["integer_gram_cells"] += n*n
            for h in (.125, .01, .0001):
                alpha = np.exp(-h/4)
                beta = np.exp(-h/2)
                delta = alpha**2*np.exp(h-4)
                K = 1+(p-1)*beta*delta
                z = 1-(1-beta)*(1-delta)/K
                A = alpha*np.eye(n)+(1-alpha)/n
                B = 1+beta*c
                same(A @ B @ A.T, 1+np.exp(-h)*c)
                true = B * (A @ (1+np.exp(h-4)*c) @ A.T)/K
                same(true, 1+z*c)
                same(true.mean(axis=0), 1)
                sv = np.linalg.svd(true/n, compute_uv=False)
                same(sv[0], 1)
                r = 1 + p*p*(p-1)
                same(sv[1:r], z/p)
                same(sv[r:], 0)
                for pieces in (1, 3, 9):
                    gamma = beta**(1/(2*pieces+1))
                    Z = gamma*np.eye(n)+(1-gamma)/n
                    around = np.linalg.matrix_power(Z, pieces)
                    same(around @ (1+gamma*c) @ around.T, B)
                    counts['internal_cuts'] += 2*pieces
                # GRP68 takes equality for W=Y, J=s, sending p² values.
                best_j = true.reshape(n, p, p*p).max(axis=1)
                success = best_j.sum()/(n*n)
                same(success, z+(1-z)/p)
                same((p*success-1)**2/(p-1), (sv[1:r]**2).sum())
                same((p*success-1)**2/(p-1), p*p*(p-1)*sv[1]**2)
                counts['sharp_message_spectra'] += 1
                counts['spectra'] += 1
        # The actual series and its quantified error for rational coefficients.
        for amp in (Q(1, 2), Q(13, 16), Q(127, 128), Q(1023, 1024)):
            for rho in (Q(1, 3), Q(2, 5), Q(9, 10)):
                q0 = amp**2
                q1 = amp**2*rho
                K = 1+(p-1)*q0*q1
                z = 1-(1-q0)*(1-q1)/K
                for v in (-1, p-1):
                    assert (1+q0*v)*(1+q1*v)/K == 1+z*v
                    if v > 0:
                        assert (1+z*v)/p == z+(1-z)/p
                    counts['rational_product'] += 1
                assert 0 < z/p < 1
    # Independent verification from full one-side time kernels.
    for p in (2, 3):
        a, x, u, b, y = np.indices((p,)*5).reshape(5, -1)
        d = len(a)
        label = (a+b+x*y+u) % p
        incidence = p*(label[:, None] == label[None, :]).astype(float)-1
        same(incidence @ incidence / d, incidence)
        for h in (.35, .0625, .001):
            short = 1 + np.exp(-h)*incidence
            long = 1 + np.exp(h-4)*incidence
            K = 1+(p-1)*np.exp(-4.)
            pair = short*long / K
            same(short @ long / d, 1+np.exp(-4.)*incidence)
            same(pair.mean(axis=1), 1)
            q = pair.reshape((p,)*10)
            for axis in (0, 2, 3, 5, 7, 8):
                same(q.mean(axis=axis), 1)
                counts['erased'] += 1
            for row in (short, pair):
                # Given both residual rows, delete g from one and k' from the other.
                cl = row.reshape(p*p, p**6, p*p).transpose(1, 0, 2)
                same(cl.mean(axis=1), 1)
                same(cl.mean(axis=2), 1)
                sv = np.linalg.svd(cl/(p*p), compute_uv=False)
                same(sv[:, 0], 1)
                upper(np.exp(-h), np.min(sv[:, p-1]))
                same(sv[:, p:], 0)
                counts['open_tables'] += len(cl)
            # Sum over all hidden fields at fixed bottom for P(l,r'|f).
            t, xx, yy = np.indices((p, p, p)).reshape(3, -1)
            alpha, beta = np.exp(-h/4), np.exp(-h/2)
            delta = alpha**2*np.exp(h-4)
            z = 1-(1-beta)*(1-delta)/K
            for v0, v1 in product(range(p), repeat=2):
                U0 = np.where(u == v0)[0]
                U1 = np.where(u == v1)[0]
                i0, i1 = np.meshgrid(U0, U1, indexing="ij")
                i0, i1 = i0.ravel(), i1.ravel()
                lidx = ((a[i0]-a[i1]) % p)*p*p + x[i0]*p + x[i1]
                ridx = ((b[i0]-b[i1]) % p)*p*p + y[i0]*p + y[i1]
                A = 1-alpha + alpha*(p**3)*(lidx[:, None] == np.arange(p**3))
                B = 1-alpha + alpha*(p**3)*(ridx[:, None] == np.arange(p**3))
                c = p*((t[:, None]+t[None, :]+xx[:, None]*xx[None, :]
                        -yy[:, None]*yy[None, :]+v0-v1) % p == 0).astype(float)-1
                real = (A.T @ (B*long[i0, i1, None]))*(1+beta*c)/(len(i0)*K)
                same(real, 1+z*c)
                counts['true_arm_rows'] += len(i0)


def exact_reflection():
    # Screen two mirror halves given an unseen boundary, all rational.
    for n in range(2, 8):
        for shift in range(23):
            weights = [Q(i+1, n*(n+1)//2) for i in range(n)]
            samples = [Q((i*17+shift*shift) % 37, 37) for i in range(n)]
            mean = sum(p*v for p, v in zip(weights, samples))
            second = sum(p*v*v for p, v in zip(weights, samples))
            residual = sum(p*(v-mean)**2 for p, v in zip(weights, samples))
            assert second - mean**2 == residual >= 0
            counts['rational_mirrors'] += 1



def triple_test():
    """Three arms, six distinct private walls and three two-row gaps."""
    from functools import lru_cache

    F3 = tuple(range(6))
    corners = [(i, i+3, 12+2*i, 13+2*i) for i in range(3)]
    gaps = [(6+i, 9+i) for i in range(3)]
    endpoints = [(13+2*((i-1)%3), 12+2*i) for i in range(3)]
    U3, V3 = (0, 1, 2, 6, 7, 8), (3, 4, 5, 9, 10, 11)
    rows = (U3, V3)
    dim = (2,)*18
    flat = lambda seq: sum(seq, ())
    combined = [x+y for x, y in zip(gaps, endpoints)]
    all_walls = flat(endpoints)
    all_gaps = flat(gaps)

    def gen(idx):
        return rng.normal(size=tuple(2 if i in idx else 1 for i in range(18)))

    def view(p, idx):
        return p.sum(axis=tuple(i for i in range(18) if i not in idx), keepdims=True)

    def project(p):
        return view(p, U3+V3).squeeze().transpose(U3+V3).reshape(64, 64)

    def charge(q, w):
        den = w*np.sqrt(view(q, U3)*view(q, V3))
        upper(den.sum(), 1)
        cost = kl(q, den)
        upper(0, cost)
        return cost

    def rhs(p, w, q):
        @lru_cache(None)
        def entropy(idx):
            a = view(q, idx)
            return -expect(a, log(a))

        def h(idx):
            return entropy(tuple(sorted(set(idx))))

        def tdc(blocks, f):
            total = h(f+flat(blocks))-h(f)
            tc = sum(h(f+b)-h(f) for b in blocks)-total
            dt = sum(h(f+flat(blocks[:j]+blocks[j+1:]))-h(f)
                     for j in range(3))-2*total
            upper(tc, 2*dt)
            upper(dt, 2*tc)
            return np.array([tc, dt])

        def binary(g, b, f=()):
            return h(f+g)+h(f+b)-h(f+g+b)-h(f)

        def fill(group, given):
            return view(q, given+group)/view(q, given)

        def row_cost(p0, cols, rest):
            return expect(p0, log(view(p0, cols+rest)))
        base = view(q, F3+all_walls)
        r0 = np.broadcast_to(base, dim).copy()
        for g, e in zip(gaps, endpoints):
            r0 *= fill(g, F3+e)
        C = charge(q, w)
        T, Dt = sum(tdc([(6+j+3*i,) for j in range(3)], tuple(range(3*i, 3*i+3)))
                    for i in range(2))
        upper(T, 2*Dt)
        tr, dr = tdc(gaps, F3)
        ta, da = tdc(combined, F3)
        te, de = tdc(endpoints, F3)
        sc = tdc(gaps, F3+all_walls)[0]
        same(ta-te, kl(q, r0))
        upper(ta-te, C+T/2)
        sub = 0.
        for j in range(3):
            g_rest = flat(gaps[:j]+gaps[j+1:])
            e_rest = flat(endpoints[:j]+endpoints[j+1:])
            rj = base*fill(gaps[j], F3+all_walls)*fill(g_rest, F3+e_rest)
            for g, e in zip(gaps, endpoints):
                for b in (r0, rj):
                    same(view(q, F3+g+e), view(b, F3+g+e))
            part = kl(q, rj)
            change = sum(row_cost(q, row, ())-row_cost(rj, row, ()) for row in rows)
            same(C-charge(rj, w), part-change/2)
            sub += part
            counts['localized_refills'] += 1
        same(da-de+sc, sub, "GRP38 dual")
        upper(sub, 3*C+(T+Dt)/2)
        upper(tr, ta)
        upper(dr, da)
        uv = binary(U3, V3)
        def J(js):
            return binary((0, 1, 2)+tuple(6+j for j in js),
                          (3, 4, 5)+tuple(9+j for j in js))
        jj = [J([j]) for j in range(3)]
        others = [J([i for i in range(3) if i != j]) for j in range(3)]
        bmax = max(others)
        same(tr, T+uv-sum(jj)+2*J([]))
        same(dr, Dt+2*uv-sum(others)+J([]))
        upper(uv+T/2-3*bmax-C, te)
        upper(2*uv+(Dt-T)/2-3*bmax-3*C, de)
        M = sum(binary((i,), (j,), (a, b)) for a, b, i, j in corners)
        wdep = tdc(corners, ())[0]
        upper(te, M+wdep)
        upper(de, M+2*wdep)
        upper(5*uv/3-3*bmax-7*C/3-5*wdep/3, M)
        score = sum(log(view(p, e))+log(view(p, e[:2]))-log(view(p, e[:3]))
                    -log(view(p, e[:2]+e[3:])) for e in corners)
        a = kl(q, p)
        upper(M-3*a, expect(q, score))
        # The true return and diagonal trace are supplied by the test below.
        counts['triple_identities'] += 1
        return C, wdep, bmax, a, expect(q, score)

    for _ in range(10):
        # Symmetry in the two rows and positive maps across the time cut.
        def symmetric(idx):
            u = gen(idx)
            return (u+u.transpose((3,4,5,0,1,2,9,10,11,6,7,8,12,13,14,15,16,17)))/2
        field = sum(symmetric(e) for e in corners)
        field = field+sum(symmetric(F3+g+e) for g, e in zip(gaps, endpoints))
        w = np.exp(field*.6)
        S = project(w)
        norm = np.linalg.svd(S, compute_uv=False)[0]
        w, S = w/norm, S/norm
        same(S, S.T)
        R = S @ S
        K = np.trace(R @ S)
        restored = R.reshape((2,)*12).transpose(np.argsort(U3+V3)).reshape((2,)*12+(1,)*6)
        p = w*restored/K
        same(p.sum(), 1)
        Z = np.trace(R)
        l = log(view(w, U3+V3))-(log(view(p, U3))+log(view(p, V3)))/2
        for scale in (0., .8):
            q = p*np.exp(scale*rng.normal(size=dim))
            q /= q.sum()
            C, wdep, bmax, a, I = rhs(p, w, q)
            upper(C, a+np.log(Z/K))
            upper(5*expect(q, l)/3-3*bmax-16*a/3-2*np.log(Z/K)/3-5*wdep/3, I)
            counts['triple_cells'] += q.size



def staggered_faces():
    """GRP57, using y,z translation only after tagging the edge directions."""
    for m, height, width, step in product((2, 4, 8), (1, 2, 4), (1, 3), (1, 2)):
        b = 4*m
        slot = width+step
        group = slot*b
        end_arc = group-step
        nx = m*group
        last = b*height
        def label(t, x, axis):
            e, off = divmod(x % nx, group)
            if axis != 0 and t % height == 0:
                if off < end_arc or (axis != 1 and off == end_arc):
                    return ('F',)
                return ('A', (e+1) % m)
            i = t//height
            left = slot*i
            if axis != 1 and off == left:
                return ('L', e, i)
            if axis != 1 and off == left+width:
                return ('R', e, i)
            if off < left:
                return ('A', e)
            if off < left+width:
                return ('K', e, i)
            return ('A', (e+1) % m)

        def domains(key):
            name, e = key[:2]
            if name == 'A':
                return {key}
            i = key[2]
            if name == 'K':
                return {key}
            if name == 'L':
                return {('A', e), ('K', e, i)}
            return {('A', (e+1) % m), ('K', e, i)}

        for i, j in combinations(range(4), 2):
            for t in range(last + (i != 0)):
                for x in range(nx):
                    keys = {label(t, x, i), label(t, x, j),
                            label(t+(i==0), x+(i==1), j),
                            label(t+(j==0), x+(j==1), i)}
                    keys.discard(('F',))
                    if keys:
                        assert set.intersection(*(domains(k) for k in keys)), (t, x, i, j, keys)
                    counts['staggered_orbits'] += 1
        counts['staggered_layouts'] += 1


def stationary_paths():
    """Direct path densities versus the product formula after a symmetric event."""
    for m, d in ((2, 3), (2, 4), (4, 2)):
        b = 4*m
        n = 192
        seq = np.indices((d,)*(b+1), dtype=np.int16).reshape(b+1, -1)
        lo, hi = seq[:-1], seq[1:]
        for trial in range(4):
            x = rng.random(d)+.2
            x /= np.linalg.norm(x)
            rate = .76 + .04*trial
            # S is a reversible symmetric contraction with strictly positive entries.
            S = rate*np.eye(d)+(1-rate)*np.outer(x, x)
            S4 = np.linalg.matrix_power(S, n)
            K = np.trace(S4)
            pi = S4.diagonal()/K
            Y = np.sqrt(np.outer(pi, pi))
            ret = np.linalg.matrix_power(S, n-1)
            retb = np.linalg.matrix_power(S, n-b)
            R = ret/(K*Y)
            Rb = retb/(K*Y)
            R0 = S4/(K*Y)
            diff = np.maximum(Rb.diagonal()-1, 0)
            upper(abs(R-R0), np.sqrt(np.outer(diff, diff)))
            upper(abs(Rb-R0), np.sqrt(np.outer(diff, diff)))
            upper(diff, .125)
            upper(2-2*R0, 1/(4*b*b))
            pair = S*ret/K
            event = rng.random((d, d))
            event = event+event.T > (.8 + .1*trial)
            np.fill_diagonal(event, True)
            if trial == 3:
                # Keep off-diagonal transitions in a separate small state set.
                event[:] = False
                event[0, 1] = event[1, 0] = True
                for j in range(2, d):
                    event[j, j] = True
            mass = pair[event].sum()
            g = pair*event/mass
            lam = g.sum(axis=1)
            same(lam, g.sum(axis=0))
            z = lam/pi
            tr = g/lam[:, None]
            real = S[lo, hi].prod(axis=0)*retb[seq[0], seq[-1]]/K
            chain = lam[seq[0]] * tr[lo, hi].prod(axis=0)
            same(real.sum(), 1)
            same(chain.sum(), 1)
            ok = chain > 0
            formula = (log(R[lo, hi]).sum(axis=0)-b*np.log(mass)
                       - log(Rb[seq[0], seq[-1]])-log(z[seq[1:-1]]).sum(axis=0))
            same(log(chain[ok])-log(real[ok]), formula[ok], 'GRP51')
            assert np.array_equal(ok, event[lo, hi].all(axis=0))
            upper(.75, Rb[seq[0], seq[-1]][ok])
            upper(R[lo, hi], 9/8)
            keep = (z[seq[1:-1]] >= 1/(100*b)).all(axis=0)
            upper(chain[~keep].sum(), .01)
            if d == 4:
                a = pi.reshape(2, 2)
                score = np.maximum(0, log(a)-log(a.sum(axis=0, keepdims=True))
                                   -log(a.sum(axis=1, keepdims=True))).ravel()
            else:
                score = np.exp(np.arange(d)**3)*rng.uniform(.1, 1., d)
            v = score[seq]
            nl = (v[1:b//2] >= v[0]).sum(axis=0)
            nr = (v[1+b//2:-1] >= v[-1]).sum(axis=0)
            good = (nl >= m//2) & (nr >= m//2)
            upper((2*m-1)/2, chain @ nl)
            upper(1/3, chain[nl >= m//2].sum())
            upper(chain[nl >= m//2].sum()**2, chain[good].sum())
            upper(1/9, chain[good].sum())
            upper(m/2*(v[0]+v[-1])[good], v[:, good].sum(axis=0))
            thinned = chain*keep*good
            upper(1/20, thinned.sum())
            if d == 4:
                q = thinned/thinned.sum()
                h = q.reshape((2, 2)*(b+1))
                ht = -expect(q, log(q))
                tc = -ht
                dt0, dt1 = 0., 0.
                total = 0.
                for j in range(b+1):
                    row = np.bincount(seq[j], q, minlength=d).reshape(2, 2)
                    xi, yi = row.sum(axis=0, keepdims=True), row.sum(axis=1, keepdims=True)
                    mirow = kl(row, xi*yi)
                    cap = (row.ravel()/pi).max()
                    upper(abs(mirow-row.ravel() @ score), 2*np.log(cap)+cap)
                    total += mirow
                    tc -= expect(row, log(row))
                    dt0 -= expect(xi, log(xi))
                    dt1 -= expect(yi, log(yi))
                a0 = h.sum(axis=tuple(range(0, 2*b+2, 2)))
                a1 = h.sum(axis=tuple(range(1, 2*b+2, 2)))
                H0, H1 = -expect(a0, log(a0)), -expect(a1, log(a1))
                same(H0+H1-ht, total+tc-(dt0-H0)-(dt1-H1), 'GRP60')
                same(log(real)-log(pi[seq]).sum(axis=0),
                     log(S[lo, hi]/Y[lo, hi]).sum(axis=0)+log(Rb[seq[0], seq[-1]]))
            counts['path_tables'] += 1
            counts['path_cells'] += len(chain)


def multilayer():
    """Separate entropy test of GRP58–62. Empty observation slots are constants."""
    for m, b, active in ((2, 2, 2), (2, 3, 1), (3, 2, 1), (4, 2, 1)):
        t = (b+1)*m
        n = t+2*m*active
        shape0 = (2,)*n
        rows = [tuple(range(m*i, m*(i+1))) for i in range(b+1)]
        gaps = [tuple(range(j, t, m)) for j in range(m)]
        arms = [tuple(range(t+2*j, t+2*j+2)) for j in range(m*active)]
        ends = [tuple(k for a in range(active) for k in (
            arms[m*a+(j-1)%m][1], arms[m*a+j][0])) for j in range(m)]
        nodes = [e+g for e, g in zip(ends, gaps)]
        join = lambda groups: sum(groups, ())
        def view(p, idx):
            return p.sum(axis=tuple(k for k in range(n) if k not in idx), keepdims=True)

        def rand(idx):
            return rng.normal(size=tuple(2 if k in idx else 1 for k in range(n)))

        def h(p, idx):
            x = view(p, idx)
            return -expect(x, log(x))

        def tc(p, groups):
            return sum(h(p, group) for group in groups) - h(p, join(groups))

        def dc(p, groups):
            return (sum(h(p, join(groups[:j]+groups[j+1:])) for j in range(len(groups)))
                    - (len(groups)-1)*h(p, join(groups)))

        def charge(w, p):
            q = w * np.sqrt(view(p, rows[0])*view(p, rows[-1]))
            upper(q.sum(), 1)
            r = kl(p, q)
            upper(0, r)
            return r

        for _ in range(2):
            w = np.exp(.5 * (sum(rand(c) for c in nodes) + sum(rand(c) for c in arms)))
            boundary = view(w, rows[0]+rows[-1]).reshape(2**m, 2**m)
            w /= np.linalg.svd(boundary, compute_uv=False)[0]
            p = w*np.exp(.65*rng.normal(size=shape0))
            p /= p.sum()
            C = charge(w, p)
            E = join(ends)
            T = [dc(p, [(k,) for k in row]) for row in rows]
            res = 0.
            cond = - (m-1)*h(p, E)-h(p, join(nodes))
            for j in range(m):
                restg = join(gaps[:j]+gaps[j+1:])
                reste = join(ends[:j]+ends[j+1:])
                cond += h(p, E+gaps[j])
                rj = view(p, E+gaps[j])*view(p, restg+reste)/view(p, reste)
                same(rj.sum(), 1)
                same(view(rj, E), view(p, E))
                a = kl(p, rj)
                d = 0.
                for i in (0, b):
                    d += h(rj, rows[i])-h(p, rows[i])
                same(a-d/2, C-charge(w, rj))
                upper(a, C+(T[0]+T[-1])/2)
                res += a
            de = dc(p, ends)
            da = dc(p, nodes)
            dg = dc(p, gaps)
            same(da-de+cond, res)
            upper(dg, da)
            upper(da-de, m*C+m*(T[0]+T[-1])/2)
            other = sum(tc(p, [r[:j]+r[j+1:] for r in rows]) for j in range(m))
            same(dg, sum(T)+(m-1)*tc(p, rows)-other)
            M = sum(tc(p, [(i,), (j,)]) for i, j in arms)
            upper(de, M+(m-1)*tc(p, arms))
            counts['multilayer_cells'] += p.size
            counts['multilayer_tables'] += 1



def one_sided():
    """GRP65–68. Nonuniform blocks refined by a uniform within-block coordinate."""
    from math import comb

    for d, a, n, m in ((5, 3, 3, 2), (7, 6, 2, 5), (12, 11, 3, 7),
                        (36, 34, 2, 68), (65, 64, 4, 80), (82, 77, 5, 96)):
        slots = n*m
        for t in range(3):
            weights = rng.random(a)+.3
            weights /= weights.sum()
            mat = np.exp((t+1)*rng.normal(size=(d, a)))
            if t == 2:
                mat[:a] += np.eye(a)*1000000
            mat /= mat.sum(axis=0)
            true = mat*weights
            left = true.sum(axis=1)
            iold = mat/left[:, None]
            full_sv = np.linalg.svd(true/np.sqrt(np.outer(left, weights)), compute_uv=False)
            norow = np.r_[0, weights.cumsum()]
            units = np.linspace(0, 1, slots+1)
            lengths = np.maximum(0., np.minimum(norow[1:, None], units[None, 1:]) -
                                 np.maximum(norow[:-1, None], units[None, :-1]))
            same(lengths.sum(axis=0), 1/slots)
            same(lengths.sum(axis=1), weights)
            mixed = (lengths > 1e-14).sum(axis=0) > 1
            upper(mixed.sum(), a-1)
            pair = mat @ lengths
            ratios = slots * pair/left[:, None]
            same(ratios.sum(axis=1), slots)
            same(ratios[:, ~mixed], iold[:, lengths[:, ~mixed].argmax(axis=0)])
            for bound in (1.5, 3., 10., 25., 50.):
                e0 = true[iold < bound].sum()
                score = ratios >= bound/np.e
                upper(pair[~score].sum(), e0+mixed.mean())
                hit = score.sum(axis=1)
                upper(hit, np.e*slots/bound)
                # Exact averaging over all row permutations via hypergeometric counts.
                chance = np.array([1 - comb(slots-int(k), n-1)/comb(slots-1, n-1)
                                   if k else 0 for k in hit])
                collision = (left*chance).sum()
                upper(collision, np.e*n/bound)
                upper(collision+pair[~score].sum(), e0+a/slots+np.e*n/bound)
                counts['uniform_refinements'] += 1
            for _ in range(4):
                order = rng.permutation(slots)
                p = pair[:, order].reshape(d, m, n)
                same(p.sum(axis=0), 1/slots)
                ma = p.sum(axis=2)
                ans = p.argmax(axis=2)
                good = m*p.max(axis=2).sum(axis=0)
                success = good.mean()
                conditional = p * np.sqrt(slots/ma[:, :, None])
                sv = np.linalg.svd(conditional.transpose(1, 0, 2), compute_uv=False)
                same(sv[:, 0], 1)
                upper(n-(sv**2).sum(axis=1), 2*n*(1-good))
                for gap in (.05, .2, .7):
                    bad = (sv**2 < 1-gap).sum(axis=1)
                    upper(gap*bad, 2*n*(1-good))
                # Center by W before applying T_f.
                projection = np.sqrt(slots/left[:, None, None]) * (p-ma[:, :, None]/n)
                guesses = (np.arange(n) == ans[:, :, None]).astype(float)-1/n
                guesses *= np.sqrt(left[:, None, None])
                same((projection*guesses).sum(), np.sqrt(slots)*(success-1/n))
                same((guesses**2).sum(), m*(1-1/n))
                mass = (projection**2).sum()
                upper((n*success-1)**2/(n-1), mass)
                upper(mass, (full_sv[1:1+m*(n-1)]**2).sum())
                upper(mass, m*(n-1)*full_sv[1]**2)
                counts['one_sided_tables'] += 1
                counts['one_sided_spectra'] += m


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    incidence()
    pressure_test()
    incidence_counterexample()
    exact_reflection()
    triple_test()
    stationary_paths()
    staggered_faces()
    multilayer()
    one_sided()
    if "--lean" in sys.argv:
        lean()
    print("GRP finite audits", dict(counts))
    print("max equality residual / positive bound violation", worst)
