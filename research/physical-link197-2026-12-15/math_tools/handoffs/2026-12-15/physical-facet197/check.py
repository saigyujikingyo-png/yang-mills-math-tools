#!/usr/bin/env python3
"""NFC finite checks. No production data, network, or Monte Carlo chain."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import asinh, factorial, comb, exp, log, pi, sin, sqrt, tanh
from pathlib import Path
import argparse
import os
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 3e-10


def close(x, y, tol=TOL):
    np.testing.assert_allclose(*np.broadcast_arrays(x, y), atol=tol, rtol=tol)


def norm(a):
    return float(np.linalg.norm(a))


def trunc(a, r):
    u, s, vt = np.linalg.svd(a, full_matrices=False)
    return (u[..., :r]*s[..., None, :r]) @ vt[..., :r, :], s


def high(p, l):
    """Last two axes are the two variables. All conditioning weights are retained."""
    mass = p.sum((-1, -2), keepdims=True)
    q = p.sum(-2, keepdims=True)*p.sum(-1, keepdims=True)/mass
    return p >= exp(l)*q


def post(p, inds):
    """A marginal in full broadcast shape."""
    return p.sum(tuple(k for k in range(p.ndim) if k not in inds), keepdims=True)


def info(p, x, y, c=()):
    return np.log(post(p, c+x+y)*post(p, c)/(post(p, c+x)*post(p, c+y)))


def spd(rng, n):
    b = rng.uniform(.03, 1., (n, n))
    w = b@b.T + np.diag(rng.uniform(.4, 18., n))
    return w/np.linalg.eigvalsh(w)[-1]


def projections():
    rng = np.random.default_rng(197001)
    tests = signed = negative = entropy = 0
    for n in range(2, 12):
        for _ in range(6):
            a = rng.lognormal(0., 1.5, (n, n+1, 3))
            a /= norm(a)
            p = (a*a).sum(2)
            # Leave the auxiliary label on the right. The projected rows can have signs.
            for r in (1, n//2 + 1, n):
                ap, s = trunc(a.reshape(n, -1), r)
                ap = ap.reshape(a.shape)
                e = float((s[r:]**2).sum())
                close(e, norm(a-ap)**2)
                q = (ap*ap).sum(2)
                negative += int((ap < -1e-13).any())
                assert np.linalg.matrix_rank(q, tol=2e-11) <= r*(r+1)//2
                assert (q.sum(0) <= p.sum(0)+TOL).all()
                q0 = q/q.sum()
                assert norm(p**.5-q0**.5)**2 <= 2*e+TOL
                assert abs(p-q0).sum() <= 2*sqrt(2*e)+TOL
                j = np.log(p/(p.sum(1, keepdims=True)*p.sum(0)))
                for l in (.2, .4, 1., 2., 4., 8.):
                    hit = high(p, l)
                    assert q[hit].sum() <= r*exp(-l)+TOL
                    assert p[hit].sum() <= (sqrt(e)+sqrt(r*exp(-l)))**2+TOL
                    assert (p*np.clip(j, 0., l)).sum() <= log(r)+5+e*l+TOL
                    entropy += 1
                    tests += 1
                f = ((rng.normal(size=(n, r))+1j*rng.normal(size=(n, r)))
                     @ rng.normal(size=(r, n+1)))/n**2
                for l in (.1, .3, 1., 2., 3., 10.):
                    h = high(p, l)
                    mass = abs(f)
                    frac = (mass*h).sum(1)/mass.sum(1)
                    assert (p.sum(1)*frac).sum() <= r*exp(-l)+TOL
                    assert np.minimum(p, mass)[h].sum() <= sqrt(r*exp(-l)*mass.sum())+TOL
                    assert p[h].sum() <= r*exp(-l)+abs(p-mass).sum()+TOL
                    signed += 1
    assert negative > 25
    print("Projection", tests, "rank/tails,", negative, "negative amplitudes,",
          entropy, "clipped means,", signed, "complex row tests")


def outer():
    rng = np.random.default_rng(197002)
    count = cuts = 0
    for n in (4, 5, 8, 11):
        for rep in range(9):
            w = spd(rng, n)
            long = np.linalg.matrix_power(w, 7)
            k = rng.uniform(.02, 2., n)
            label = (np.arange(n)[:, None]+np.arange(n)[None, :]+rep) % n
            z = np.trace(long@w)
            prior = np.bincount(label.ravel(), (long*w/z).ravel())
            a = z*prior*k
            B = long*k[label]
            close((B*B).sum(), np.dot(a, k)+(B*k[label]*(long-w)).sum())
            assert norm(B)**2 <= a@k+k.max()*norm(B)*norm(long-w)+TOL
            A = w@B@w
            assert norm(A) <= norm(B)+TOL
            short = w@w
            W = (A.T*short).sum()
            p = A.T*short/W
            rho = A.T/short
            tilt = 1/(1+W*rho)
            close((p/tilt).sum(), 1+norm(A)**2)
            for _ in range(4):
                h = rng.uniform(size=(n, n))
                assert W*(p*h).sum() <= norm(A)*sqrt((short**2*h).sum())+TOL
                assert (p*tilt*h).sum() <= (short**2*h).sum()/W**2+TOL
                cuts += 1
            count += 1
    print("Outer    ", count, "positive arc comparisons,", cuts, "wall tilts")


def double_arc():
    """Recompute joint laws before and after exposing both end slices."""
    rng = np.random.default_rng(197003)
    tests = signed = twocut = transpose_fail = 0
    for L, R in ((2, 2), (3, 2), (3, 3)):
        n = 2*L*R
        for b in (1, 2, 3):
            for _ in range(4):
                w = spd(rng, n)
                m = np.linalg.matrix_power(w, b)
                # The entire outer arc with public and private records, asymmetric on purpose.
                out = rng.lognormal(-2., 1., (n, n, 2, 3))
                A = out.sum((-1, -2))
                base = m[:, :, None, None, None]*m[:, None, :, None, None]*out
                W = base.sum()
                p = base/W
                close(W, (np.linalg.matrix_power(w, 2*b)*A).sum())
                close(1., p.sum())
                for split in ("remote", "pair"):
                    mat = m.reshape(2, L*R, n) if split == "remote" else (
                        m.reshape(2, L, R, n).transpose(0, 3, 1, 2))
                    for r in range(1, min(mat.shape[-2:])+1):
                        F, s = trunc(mat, r)
                        tau = float((s[..., r:]**2).sum())
                        f = F.reshape(n, n) if split == "remote" else (
                            F.transpose(0, 2, 3, 1).reshape(n, n))
                        e = abs(m-f)
                        close(norm(e)**2, tau)
                        sign = f[:, :, None, None, None]*f[:, None, :, None, None]*out/W
                        rho = abs(f)/m
                        chi = np.minimum(1., rho)
                        a = chi[:, :, None, None, None]
                        d = chi[:, None, :, None, None]
                        miss = (p*(2-a-d)).sum()
                        B = abs(sign).sum()
                        c1 = norm(A)*np.linalg.norm(m, 2)
                        c2 = np.linalg.norm(A, 2)
                        one, two = 2*c1*sqrt(tau)/W, c2*tau/W
                        assert miss <= one+TOL
                        assert B <= 1+one+two+TOL
                        assert abs(p-sign).sum() <= one+two+TOL
                        close((e[:, :, None]*e[:, None, :]*A).sum(), (e.T@e*A).sum())
                        transpose_fail += abs((e.T@m*A).sum()-(m.T@e*A).sum()) > 1e-10
                        if split == "remote":
                            # Rows H,J. Hidden end slices stay on the Y side until after the hit.
                            v = p.sum((1, 2)).reshape(2, L*R, 2, 3).transpose(0, 2, 1, 3)
                            q = sign.sum((1, 2)).reshape(2, L*R, 2, 3).transpose(0, 2, 1, 3)
                            assert (np.linalg.matrix_rank(q, tol=2e-12) <= r*(r+1)//2).all()
                            ordinary = np.linalg.svd(m, compute_uv=False)
                            assert tau <= (ordinary[r:]**2).sum()+TOL
                            signed += 1
                        else:
                            v = p.sum((3, 4)).reshape(2, L, R, n, n).transpose(0, 3, 4, 1, 2)
                            q = sign.sum((3, 4)).reshape(2, L, R, n, n).transpose(0, 3, 4, 1, 2)
                            assert (np.linalg.matrix_rank(q, tol=2e-12) <= r*r).all()
                            twocut += 1
                        for l in (.08, .25, .6, 1.25, 2., 3., 7.):
                            hv = high(v, l)
                            if split == "remote":
                                h = hv.transpose(0, 2, 1, 3).reshape(n, 1, 1, 2, 3)
                            else:
                                h = hv.transpose(0, 3, 4, 1, 2).reshape(n, n, n, 1, 1)
                            close(v[hv].sum(), (p*h).sum())
                            assert (p*a*d*h).sum() <= r*exp(-l/2)*sqrt(B)+TOL
                            assert v[hv].sum() <= one+r*exp(-l/2)*sqrt(1+one+two)+TOL
                            tests += 1
    assert transpose_fail > 10
    print("Two arcs ", signed, "remote,", twocut, "same-slice,", tests,
          "upper tails,", transpose_fail, "orientation checks")


def purifications():
    rng = np.random.default_rng(197004)
    list_tests = proj = packets = clipped = 0
    for k in (2, 3, 4, 6, 9):
        for _ in range(8):
            f = rng.lognormal(.1, 2., (3, 5, k))
            f /= np.sqrt((f*f).sum((0, 1)))
            f0 = f.reshape(-1, k)
            w = spd(rng, len(f0))
            fop = np.linalg.norm(f0, 2)
            prior = rng.uniform(.1, 1., k)
            prior /= prior.sum()
            W = 1/norm(prior)
            jy = rng.lognormal(.1, 1.7, (4, 7, k))
            jy /= jy.sum((0, 1))
            # Unnormalised H,J,G,Y,I amplitudes. All posterior denominators use H and J.
            amp = f[:, None, :, None, :]*(prior*jy[None, :, None, :, :])**.5
            p = (amp**2).sum(-1)
            joint = (amp**2).sum((2, 3))
            prob = joint.sum(-1)
            post_i = joint/prob[..., None]
            q = jy/jy.sum(1, keepdims=True)
            gram = (post_i[..., None]*post_i[..., None, :])**.5 * (
                q**.5).transpose(0, 2, 1).__matmul__(q**.5)[None, ...]
            evals = np.linalg.eigvalsh(gram)[..., ::-1]
            close(evals.sum(-1), 1.)
            z = np.log(p*prob[:, :, None, None]/
                       (p.sum(-1, keepdims=True)*p.sum(-2, keepdims=True)))
            entropy = (p*z).sum()
            U = f[:, None, :, :]*(prior*jy.sum(1))[None, :, None, :]**.5
            B = U.swapaxes(-2, -1)@U
            close(np.diagonal(B, axis1=-2, axis2=-1), joint)
            assert B.sum() <= fop*fop+TOL
            vals = np.linalg.eigvalsh(B)[..., ::-1]
            integral = 4.
            for r in range(1, k+1):
                delta = float((prob*evals[..., r:].sum(-1)).sum())
                integral += 4*delta/r
                assert delta <= np.sort(joint, axis=2)[..., :k-r].sum()+TOL
                u, _, _ = np.linalg.svd(amp.transpose(0, 1, 3, 2, 4).reshape(3, 4, 7, -1),
                                        full_matrices=False)
                # Project on Y, never on the hidden label.
                u = u[..., :r]
                P = u@u.swapaxes(-1, -2)
                ap = np.einsum("hjyz,hjgzi->hjgyi", P, amp, optimize=True)
                close(norm(amp-ap)**2, delta)
                assert (np.linalg.matrix_rank((ap**2).sum(-1), tol=1e-11)
                        <= r*(r+1)//2).all()
                for l in (.1, .5, 1., 2., 4., 8.):
                    assert p[z >= l].sum() <= (sqrt(max(0., delta))+sqrt(r*exp(-l)))**2+TOL
                    packets += 1
                dr = vals[..., r:].sum()
                for M in range(1, k+1):
                    miss = np.sort(joint, axis=2)[..., :k-M].sum()
                    assert vals[..., M:].sum() <= miss+TOL
                    assert miss <= dr+fop*sqrt(r/M)+TOL
                    list_tests += 1
                if r <= 5:
                    uf, sw, _ = np.linalg.svd(w.reshape(3, 5, -1), full_matrices=False)
                    Qh = uf[..., :r]@uf[..., :r].swapaxes(1, 2)
                    delta_f = f-Qh@f
                    eta = (delta_f**2*prior).sum()
                    tau = (sw[..., r:]**2).sum()
                    col = 2*norm(f0-w@f0)**2+2*tau*fop**2
                    assert norm(delta_f)**2 <= col+TOL and eta <= sqrt(col)/W+TOL
                    for l in (.5, 1., 2., 3., 5.):
                        assert p[z >= l].sum() <= (sqrt(eta)+sqrt(r*exp(-l)))**2+TOL
                        clipped += 1
                    proj += 1
            assert entropy <= integral+TOL
    print("Generator", proj, "thermal projections,", clipped, "tails,",
          list_tests, "lists,", packets, "posterior predictions")


def walls():
    """An exterior weight and a normalized bridge with exactly the indicated separator."""
    rng = np.random.default_rng(197005)
    rows = joints = upper = 0
    for rep in range(10):
        n = 8
        w = spd(rng, n)
        # The partial walls have one visible value and two missing bits on each layer.
        H = np.arange(n)//4
        k = rng.lognormal(0., 1.8, (2, 2, 3, 3))
        k /= k.sum(-1, keepdims=True)
        a = rng.lognormal(0., 1.6, (n, n, 3))
        a /= a.sum(-1, keepdims=True)
        av = a[..., None]*k[H[:, None], H[None, :]]
        v = av.sum(-2)
        O = rng.lognormal(-2., 1., (3, n, n))
        ext = np.einsum("ilr,lx,yr->ixy", O, w, w, optimize=True)
        A = ext.sum(0)
        W = (A*w).sum()
        # Axis order I,S1,T1,T2,S2,A,V before splitting.
        p = np.einsum("ilr,lx,xy,yr,xyav->ilxyrav", O, w, w, w, av, optimize=True)/W
        p = p.reshape(3, n, 2, 2, 2, 2, 2, 2, n, 3, 3)
        close(p.sum(), 1.)
        G1, G2, V, X = (3, 4), (6, 7), (10,), (9,)
        I, T1, T2, H0 = (0,), (2, 3, 4), (5, 6, 7), (2, 5)
        C = I+H0
        walls0 = T1+T2
        F0 = info(p, V, X, walls0)
        Z = info(p, V, X, C)
        S = info(p, V, G1+G2, C)
        close(Z, F0+S)
        check = info(p, G1, G2, C)-info(p, G1, G2, C+V)
        bf = np.sqrt(av)*w[:, :, None, None]
        close(norm(bf)**2, norm(w)**2)
        probes = [(F0, bf.reshape(-1, 3, 3))]
        for G, other, fixed, side in ((G1, T2, (2,), 1), (G2, T1, (5,), 8)):
            q0 = info(p, (G[0],), (G[1],), C+other)
            q1 = info(p, (G[0],), (G[1],), fixed+other+(side,))
            close(q1, info(p, (G[0],), (G[1],), I+fixed+other+(side,)))
            check = check+q0-info(p, (G[0],), (G[1],), C+other+V)
            for bit in G:
                c0 = tuple(j for j in walls0 if j != bit)
                jj = info(p, V, (bit,), c0)
                ji = info(p, V, (bit,), c0+I)
                close(jj-ji, info(p, V, I, c0))
                check = check+ji
                # Columns V. Reshape the actual wall tensor, one bit at a time.
                bs = (np.sqrt(v)*w[..., None]).reshape((2,)*6+(3,))
                bs = np.moveaxis(bs, bit-2, -2).reshape(-1, 2, 3)
                close(norm(bs)**2, norm(w)**2)
                probes.extend(((jj, bs), (ji, bs)))
                joints += 1
        close(check, S)
        for z, B in probes:
            for r in range(1, 4):
                _, vals = trunc(B, r)
                tail = (vals[..., r:]**2).sum()
                eta = norm(A)*sqrt(tail)/W
                for l in (.1, .45, .9, 1.2, 1.8, 3.):
                    mass = (p*(z >= l)).sum()
                    assert mass <= (sqrt(eta)+sqrt(r*exp(-l)))**2+TOL
                    upper += 1
        rows += p.size
    # A common copy makes synergy terms conditionally negligible despite a large sum.
    red = 0
    for q in (2, 3, 7, 13):
        noise = 1e-8
        u = noise/q+(1-noise)*np.eye(q)
        p = np.einsum("ix,iy,iz->xyz", u, u, u)/q
        total = (p*info(p, (0,), (1, 2))).sum()
        single = (p*info(p, (0,), (1,), (2,))).sum()
        same = (p*info(p, (1,), (2,))).sum()
        assert total > log(q)-1e-5 and same > log(q)-1e-5 and abs(single) < 1e-5
        red += 1
    print("Walls    ", rows, "sample points,", joints, "true denominators,",
          upper, "projected bounds,", red, "redundancy tests")


def moments():
    rng = np.random.default_rng(197006)
    traces = clips = sj = ky = 0
    for n in range(2, 13):
        for rep in range(6):
            a = rng.normal(size=(n+1, n))+1j*rng.normal(size=(n+1, n))
            a /= norm(a)
            d = a.conj().T@a
            s = np.linalg.svd(a, compute_uv=False)
            lam = s*s
            for p in range(1, n+1):
                loss = np.sum(lam*(1-lam)**p)
                alt = sum((-1)**k*comb(p, k)*np.trace(np.linalg.matrix_power(d, k+1))
                          for k in range(p+1))
                close(loss, alt)
                assert min(1., s[p:]@s[p:]) <= (1+1/p)**p*loss+TOL
                for j in range(n+1):
                    assert loss <= lam[j:].sum()+j/(p+1)+TOL
                traces += 1
                t = np.r_[0., lam, 1.]
                cap = np.minimum(t[:, None], lam).sum(1)-p*t
                dual = 1.-p*t-np.maximum(lam-t[:, None], 0.).sum(1)
                close(cap, dual)
                close(cap.max(), lam[p:].sum())
                ky += 1
                for j in range(p):
                    left = lam[p:].sum()
                    assert left <= s[j:].sum()**2/(4*(p-j))+TOL
                    for q in (.25, .5, 1., 1.25, 1.75):
                        assert left <= ((s[j:]**q).sum()**(2/q)
                                        *(p+1-j)**(1-2/q))+TOL
                        sj += 1
            if n < 5 and rep == 0:
                # The raw cyclic contraction, with no matrix powers in the sum.
                for q in (1, 2, 3):
                    c = 0j
                    for x in product(range(n+1), repeat=q):
                        for y in product(range(n), repeat=q):
                            t = 1.+0j
                            for j in range(q):
                                t *= a[x[j], y[j]].conjugate()*a[x[j], y[(j+1) % q]]
                            c += t
                    close(c, (lam**q).sum())
                    clips += 1
    vals = ((Q(1, 3),)*3, (Q(9, 10), Q(1, 10)))
    def clipped(spec, z):
        return sum(min(x, z) for x in spec)-2*z
    grid = [Q(0), *vals[0], *vals[1], Q(1)]
    true = sum(max(clipped(v, z) for z in grid) for v in vals)/2
    common = max(sum(clipped(v, z) for v in vals)/2 for z in grid)
    assert true == Q(1, 6) and common == Q(1, 20)
    print("Spectra  ", traces, "folded traces,", clips, "direct cycles,",
          sj, "Schatten tails,", ky, "thresholds; joint", common, "<", true)


def symmetric_group(size):
    el = list(permutations(range(size)))
    q = len(el)
    lookup = {p: i for i, p in enumerate(el)}
    mul = np.array([[lookup[tuple(p[j] for j in t)] for t in el] for p in el])
    inv = (mul == 0).argmax(axis=1)
    cls = mul[mul, inv[:, None]].min(axis=0)
    cen = (mul == mul.T).sum(1)
    assert (cen == q/(cls[:, None] == cls).sum(1)).all()
    assert (cls[inv] == cls).all()
    return q, mul, inv, cls, cen


def groups():
    row = cover = direct = kernel = 0
    for size in (2, 3, 4):
        q, mul, inv, cls, cen = symmetric_group(size)
        N = len(set(cls))
        assert cen.sum() == q*N
        v = np.arange(q)
        rel = mul[:, inv]
        cl = (cls[:, None] == cls)*cen[:, None]
        assert np.array_equal(cl@cl, q*cl)
        # Direct positive transfer on a two-edge slice from four uncontracted edges.
        den = 419
        if size <= 3:
            for b0, b1, c0, c1 in product(range(q), repeat=4):
                z = 0
                for x, y in product(range(q), repeat=2):
                    z += (1+(den-1)*q*int(mul[b0, y] == mul[x, c0]))*(
                        1+(den-1)*q*int(mul[b1, x] == mul[y, c1]))
                u = mul[b0, b1]
                w = mul[c0, c1]
                a = Q(den-1, den)**2
                assert Q(z, q*q*den**2) == 1-a+a*int(cl[u, w])
                direct += 1
        # A 2 by 2 arm with identity horizontal boundaries. Four interior edges.
        if size == 3:
            for x, y in product(range(q), repeat=2):
                z = 0
                for p, r, s, t in product(range(q), repeat=4):
                    # v_left=(x,1), v_right=(y,1); internal vertical pair p,r;
                    # internal horizontal pair s,t. Each equality is one plaquette.
                    ok = (p == mul[x, s], y == mul[p, t], mul[s, r] == 0, t == r)
                    z0 = 1
                    for b in ok:
                        z0 *= 1+(den-1)*q*int(b)
                    z += z0
                a = Q(den-1, den)**4
                assert Q(z, q**4*den**4) == 1-a+a*q*int(x == y)
                kernel += 1
        for n, M, arm in ((1, 5, 1), (2, 7, 2), (3, 9, 3)):
            alpha = Q(den-1, den)**(n*arm)
            beta = Q(den-1, den)**(2*n*(M-arm))
            assert alpha*beta >= Q(1, 2)
            # The full-wall projection is on the conjugacy classes, independent of H.
            heat = (1-float(alpha))+float(alpha)*cl
            assert np.linalg.matrix_rank(heat) == N
            for B, C in ((0, 0), (1, q-1), (q-1, 0), (q//2, 1)):
                perm = mul[mul[inv[B], v], C]
                correct = perm[:, None] == v[None, :]
                fac = 1-float(alpha)+q*float(alpha)*correct
                sv = np.linalg.svd(fac/q, compute_uv=False)
                close(sv, [1.]+[float(alpha)]*(q-1))
                assert np.linalg.matrix_rank(heat[perm]) == N
                assert np.linalg.matrix_rank(fac) == q
                # Sum the two terms of the second m_z separately. Integer arithmetic
                # inside the group, then rational arithmetic for the actual density.
                L = np.zeros_like(fac)
                for x, y in product(range(q), repeat=2):
                    c1 = rel[x, :, None]
                    c2 = rel[y, None, :]
                    matched = ((cls[c1] == cls[c2])*cen[c1])
                    ordinary = int(matched.sum())
                    sharp = int(matched[v, perm].sum())
                    if correct[x, y]:
                        assert sharp == q*N
                    val = 1-beta+beta*((1-alpha)*Q(ordinary, q*q)+alpha*Q(sharp, q))
                    f = 1-alpha+alpha*q*int(correct[x, y])
                    assert val/f >= Q(N, 2*q)
                    L[x, y] = float(val)
                    row += 1
                # A product envelope with nonconstant factors, lower bound NFC60.
                for t in (.2, 1., 3.):
                    u = t**(v/q)
                    right = (L/fac/u[:, None]).max(axis=0)
                    assert ((u[:, None]*right)*fac >= L-TOL).all()
                    mat = (u[:, None]*right)**.5*fac/q
                    s = np.linalg.svd(mat, compute_uv=False)
                    for r in range(1, q):
                        assert (s[r:]@s[r:]) >= N*(q-r)*float(alpha)**2/(2*q)-TOL
                        cover += 1
        # Flat conditional law. Fix B; sample a uniform conjugate C and a uniform
        # solution B v = v C. The marginal of v remains exactly uniform.
        for B in range(q):
            z = (mul[B, :, None] == mul)
            assert (z.sum(1) == 1).all()
            assert np.array_equal(z.sum(0), cl[B])
            close(log(cen[B])+log(q/cen[B]), log(q))
    print("Groups   ", direct, "uncontracted transfer entries,", kernel,
          "uncontracted arm entries,", row, "exact L/m checks,", cover, "envelopes")


def reports(labels):
    seen = set()
    for a in labels:
        if a in seen:
            return a
        seen.add(a)
    return labels[0]


def transfer_windows(N, counts):
    """SS15. Compare the full repeated-label sum with the one-change subevent."""
    order = 2*N
    swap = np.arange(order) ^ 1
    eye = np.eye(order)
    sigma, omega = exp(-1/N**3), exp(-2/sqrt(N))
    kt = lambda j: (1+(N-1)*sigma**j)*(1+omega**j)
    balanced = kt(1)/kt(2)
    cases = 0
    for windows in (4, 5):
        T = 8*windows
        ks = sigma**(1/T)
        p = (1-omega**(1/T))/2
        step = np.kron(ks*np.eye(N)+(1-ks)*np.array(counts)[None, :],
                       [[1-p, p], [p, 1-p]])
        close(step.sum(1), 1)
        for j in (1, 2, 3):
            close(np.trace(np.linalg.matrix_power(step, j*T)), kt(j))
        # Label of a pair of adjacent slices is fixed before the next bridge.
        event = np.zeros((order+1, order, order))
        for i in range(order):
            event[i, i, i] = step[i, i]
        event[-1] = step-event.sum(0)
        pair = event@step
        win = np.zeros_like(pair)
        for u in product(range(order+1), repeat=4):
            win[reports(u)] += pair[u[0]]@pair[u[1]]@pair[u[2]]@pair[u[3]]
        close(win.sum(0), np.linalg.matrix_power(step, 8))
        twisted = np.linalg.matrix_power(win.sum(0), windows)
        close(np.trace(twisted[:, swap]), (1+(N-1)*sigma)*(1-omega))
        mark = []
        for i in range(order):
            # A_0=i. At the first change all reports become gi in lifted order.
            a = sum(np.trace((np.linalg.matrix_power(win[i], j) @
                              np.linalg.matrix_power(win[swap[i]], windows-j))[:, swap])
                    for j in range(1, windows+1))
            mark.append(balanced*a)
        mark = np.asarray(mark)
        close(mark, mark[swap])
        main = balanced*sigma*T*p*(1-p)**(T-1)
        assert np.min(mark-main) >= -TOL
        assert np.sum(mark-main) <= 2*balanced*((1-sigma)+N*(T*p)**3/6)+TOL
        assert mark.sum() <= balanced*np.trace(twisted[:, swap])+TOL
        for flip in range(T):
            for i in (0, 1):
                words = [i ^ int(h > flip) for h in range(T)]
                letters = [words[h] if words[h] == words[h+1] else order
                           for h in range(0, T, 2)]
                seq = [reports(letters[j:j+4]) for j in range(0, len(letters), 4)]
                assert order not in seq
                assert sum(x != y for x, y in zip(seq, seq[1:]+[seq[0]^1])) == 1
                cases += 1
    return cases


def partitions(n, m):
    if not n:
        yield ()
        return
    for first in range(min(n, m), 0, -1):
        for tail in partitions(n-first, first):
            yield (first,)+tail


def irrep_sizes(n):
    """Build every column alternation in its tabloid basis; do not use a dimension table."""
    dims = []
    for shape in partitions(n, n):
        cells = [(i, j) for i, width in enumerate(shape) for j in range(width)]
        rows = [tuple(t for t, (i, j) in enumerate(cells) if i == u)
                for u in range(len(shape))]
        cols = [tuple(t for t, (i, j) in enumerate(cells) if j == u)
                for u in range(shape[0])]
        signed = []
        for act in product(*(permutations(c) for c in cols)):
            perm = list(range(n))
            inversions = 0
            for a, c in zip(act, cols):
                for v, w in zip(c, a):
                    perm[v] = w
                inversions += sum(a[i] > a[j] for i in range(len(a)) for j in range(i+1, len(a)))
            signed.append((perm, (-1)**inversions))
        tab, mat = {}, np.zeros((factorial(n), factorial(n)))
        for k, word in enumerate(permutations(range(n))):
            for perm, sign in signed:
                raw = tuple(tuple(sorted(word[perm[t]] for t in row)) for row in rows)
                row = tab.setdefault(raw, len(tab))
                mat[row, k] += sign
        d = np.linalg.matrix_rank(mat[:len(tab)])
        diag = [sum(i+j == k for i, j in cells) for k in range(n)]
        lower = 1
        for cnt in diag:
            lower *= factorial(cnt)
        assert d >= lower and lower*sum(v > 0 for v in diag)**n >= factorial(n)
        dims.append(d)
    assert sum(d*d for d in dims) == factorial(n)
    return dims


def center_product():
    cases = cuts = transfers = 0
    for n in (2, 3, 4):
        q, mul0, inv0, cls0, cen0 = symmetric_group(n)
        ix0 = np.unique(cls0)
        N = len(ix0)
        counts = np.array([1/cen0[i] for i in ix0])
        cases += transfer_windows(N, counts)
        dims = np.array(irrep_sizes(n)*2)
        assert len(dims) == 2*N
        order = 2*q
        v = np.arange(order)
        mul = 2*mul0[(v//2)[:, None], v//2]+((v[:, None]^v) & 1)
        inv = 2*inv0[v//2]+(v & 1)
        cls = 2*cls0[v//2]+(v & 1)
        cen = 2*cen0[v//2]
        ix = np.unique(cls)
        sigma, omega = exp(-1/N**3), exp(-2/sqrt(N))
        h = 1/8
        full = (1+(N-1)*sigma**(2*h))*(1+omega**(2*h))
        flat_cost = 4*N*(1-(sigma*omega)**(2*h))
        energy = np.zeros(3)
        diff = np.zeros(3)
        tops = np.zeros(order)
        rel = mul[:, inv]
        def arc(alpha, beta):
            return ((1-alpha+q*alpha*((v//2)[:, None] == v//2)) *
                    (1-beta+2*beta*((v[:, None]^v) % 2 == 0)))
        # Three equal horizontal arcs in one height-h strip.
        heat = np.array([arc(1, 1), arc(sigma**(h/3), omega**(h/3))])
        for B in ix:
            w = 1/cen[B]
            sc = np.where(cls0[(v//2)] == cls0[B//2], cen0[B//2], 0)
            parity = 2*((v^B) % 2 == 0)
            wall = np.array([sc*parity,
                             (1-sigma**h+sigma**h*sc)*(1-omega**h+omega**h*parity)])
            # Same-slice rank. After changing the second variable to its inverse.
            pin = wall[:, rel]/order
            close(norm(pin[0])**2, cen[B])
            sv = np.linalg.svd(pin[0], compute_uv=False)**2
            tops += w*np.cumsum(sv)
            energy[2] += w*norm(pin[1])**2
            diff[2] += w*np.abs(pin[1]**2-pin[0]**2).sum()
            # Single missing segment. V determines which conjugate on the other wall.
            match = mul[B, :, None] == mul
            ms = (mul[B, :, None]//2 == mul//2)
            mp = ((mul[B, :, None]^mul) % 2 == 0)
            joint = np.array([order*match,
                              (1-sigma**h+sigma**h*q*ms)*(1-omega**h+omega**h*2*mp)])
            close(joint.mean(1), wall)
            single = np.sqrt(wall[:, None, :]*joint)/order
            sv = np.linalg.svd(single[0], compute_uv=False)**2
            expected = order//int(cen[B])
            close(sv[:expected], cen[B]/expected)
            close(sv[expected:], 0)
            energy[1] += w*norm(single[1])**2
            diff[1] += w*np.abs(single[1]**2-single[0]**2).sum()
            # Given both complete walls. Test both endpoint columns and the middle.
            for C in ix:
                shift = mul[mul[inv[B], v], C]
                # Walking V -> A_R -> A_L -> V. The last arc carries B,C.
                end = heat[:, shift, :]
                m = heat[:, :, :, None]*heat[:, None, :, :]*end.transpose(0, 2, 1)[:, :, None, :]
                close(m.mean((2, 3)), joint[:, :, C])
                block = np.sqrt(wall[:, C, None, None, None]*m)/order**1.5
                weight = w/cen[C]
                energy[0] += weight*norm(block[1])**2
                diff[0] += weight*np.abs(block[1]**2-block[0]**2).sum()
                if B == C:
                    base = block[0].reshape(order, -1)
                    vals = np.linalg.eigvalsh(base@base.T)[::-1]
                    close(vals[:cen[B]], cen[B])
                    close(vals[cen[B]:], 0)
                else:
                    close(block[0], 0)
                transfers += 1
        close(energy, full)
        assert (diff <= flat_cost+TOL).all()
        for r in range(1, order+1):
            assert tops[r-1] <= np.minimum(1, r/dims**2).sum()+TOL
            cuts += 1
        close(tops[-1], 2*N)
    # Direct verification of the elementary count used in NFC69.
    for n in range(1, 30):
        b = int(n**.75)
        total = list(partitions(n, n))
        lost = sum(max(len(u), u[0]) > b for u in total)
        assert lost <= 2*n*sum(1 for _ in partitions(n-b, n))
    assert sum(d*d for d in irrep_sizes(5)) == 120
    print("Center   ", cases, "single changes,", transfers, "positive two-wall tables,",
          cuts, "class convolution bounds")


def matched_operators():
    """NFC73-75. Matrix conjugation in the class basis with normalized Haar weights."""
    checks = 0
    for n in (3, 4, 5):
        _, _, _, cls, cen = symmetric_group(n)
        reps = np.unique(cls)
        N = len(reps)
        s = 1/np.sqrt(cen[reps])
        m = 2*N-3
        u = np.arange(2*m)
        # a^i b^j where j=0,1
        mul = ((u//2)[:, None]+(1-2*(u % 2))[:, None]*(u//2)) % m
        mul = 2*mul+((u[:, None]^u) & 1)
        inv = (mul == 0).argmax(1)
        cl = mul[mul, inv[:, None]].min(axis=0)
        center = (mul == mul.T).sum(1)
        di = np.unique(cl)
        assert len(di) == N and (center == 2*m).sum() == 1 and (cl[inv] == cl).all()
        assert 4*m == 8*N-12
        t = 1/np.sqrt(center[di])
        close(s@s, 1)
        close(t@t, 1)
        d = s-t
        R = np.eye(N) if norm(d) < TOL else np.eye(N) - 2*np.outer(d, d)/(d@d)
        R = np.kron(R, np.eye(2))
        flip = np.eye(2*N)[np.arange(2*N)^1]
        close(R@R.T, np.eye(2*N))
        close(R@flip@R.T, flip)
        sigma, omega = exp(-1/N**3), exp(-2/sqrt(N))
        def ker(w, xi):
            return np.kron(sigma**xi*np.eye(N)+(1-sigma**xi)*np.outer(w, w),
                           omega**xi*np.eye(2)+(1-omega**xi)*np.ones((2, 2))/2)
        for x in (1/16, 1/12, 1/8, 1/3, 1/2, 1, 2, 3):
            close(R@ker(s, x)@R.T, ker(t, x))
            close(np.trace(ker(s, x)@flip), (1+(N-1)*sigma**x)*(1-omega**x))
            close(ker(t, x/2)@ker(t, x/2), ker(t, x))
            checks += 1
        # Every short-arm kernel of the second model factors through the column product.
        # Repeat coordinates of physical products, then apply positive nonconstant weights.
        order = 4*m
        v = np.arange(order)
        prod1 = ((v//2)[:, None] == v//2)
        prod2 = ((v[:, None]^v) & 1) == 0
        arm = ((1-sigma**.125+sigma**.125*prod1*2*m)*
               (1-omega**.125+omega**.125*prod2*2))
        idx = np.tile(v, 3)
        ys = np.linspace(.5, 2., 3*order)
        weighted = arm[idx[:, None], idx]*ys[:, None]*ys[::-1]
        assert np.linalg.matrix_rank(weighted) == order
    print("Matched  ", checks, "intertwined class heat operators and center twists")


def density_cap(p, budget):
    """NFC76-77. p is unnormalised B squared. Return a minimizing row and total cost."""
    assert budget >= 1
    q = np.zeros(p.shape[:-2]+(p.shape[-1],))
    cost = 0.
    for u in np.ndindex(p.shape[:-2]):
        z = p[u]
        row = z.sum(1)
        n = row.sum()
        if n == 0:
            q[u] = 1/len(q[u])
            continue
        cond = np.divide(z, row[:, None], out=np.zeros_like(z), where=(row > 0)[:, None])
        order = np.argsort(cond, axis=0)
        levels = np.take_along_axis(cond, order, axis=0)
        widths = np.diff(levels, axis=0, prepend=0.)
        probs = (row/n)[order]
        slope = np.cumsum(probs[::-1], axis=0)[::-1]
        # Select longest initial segments with largest marginal savings.
        # The dual can be checked separately on all breakpoints for small tables.
        by_gain = np.argsort(-slope.flatten())
        w = widths.flatten()[by_gain]
        take = np.minimum(w, np.maximum(0., budget-(np.cumsum(w)-w)))
        v = np.zeros_like(widths)
        v.flat[by_gain] = take
        a = v.sum(0)
        a += max(0., budget-a.sum())/len(a)
        q[u] = a/budget
        res = np.maximum(z-row[:, None]*a, 0.).sum()
        g = 0. if w.sum() <= budget else slope.flatten()[by_gain[np.searchsorted(np.cumsum(w), budget)]]
        dual = np.sum(widths*np.minimum(slope, g))-budget*g
        if z.size <= 25:
            assert dual+TOL >= max(np.sum(widths*np.minimum(slope, t))-budget*t for t in slope.flat)
        assert abs(res-n*dual) <= TOL*max(n, 1.)
        cost += res
    close(q.sum(-1), 1)
    return q, cost


def caps():
    rng = np.random.default_rng(197009)
    dual = projection = true_law = squared = 0
    for x, y in product((2, 3, 5, 6), (2, 3, 5)):
        for _ in range(3):
            p = rng.lognormal(-.4, 2., (3, x, y))
            p[rng.random(size=p.shape) < .3] = 0
            p /= p.sum()
            l = rng.uniform(0., .01, p.shape)
            for budget in (1., 1.13, 1.42, 2.7, 4.3):
                row, loss = density_cap(p, budget)
                _, new_cost = density_cap(.67*p+l, budget)
                assert new_cost <= .67*loss+l.sum()+TOL
                dual += 2*len(p)
                if y == 2:
                    # No grid approximation. In two columns all possible kinks are explicit.
                    for m, opt in zip(p, row):
                        w = m.sum(1, keepdims=True)
                        def f(c):
                            return np.maximum(m-budget*w*np.array([c, 1-c]), 0).sum()
                        kinks = [0, 1]+[a/(budget*(a+b)) for a, b in m if a+b > 0]
                        kinks += [1-b/(budget*(a+b)) for a, b in m if a+b > 0]
                        close(f(opt[0]), min(f(c) for c in kinks))
            for r in range(1, min(x, y)+1):
                _, s = trunc(p**.5, r)
                _, e = density_cap(p, 4*r)
                assert e <= 4*(s[..., r:]**2).sum()+TOL
                projection += 1
    for rep in range(8):
        n = 8
        m = spd(rng, n)
        M = m.T@m
        out = rng.lognormal(0., 2., (n, n, 2, 3))
        A = out.sum((-1, -2))
        W = (A*M).sum()
        two = m[:, :, None]*m[:, None, :]
        circle = two*M
        close(circle.sum(), norm(M)**2)
        p = (two[..., None, None]*out/W).reshape(2, 2, 2, n, n, 2, 3)
        close(p.sum(), 1)
        # F and S. A true bridge with two complete input walls.
        av = rng.lognormal(-.2, 2., (n, n, 3, 3))
        av /= av.sum((-1, -2), keepdims=True)
        probs = av*(M*A/W)[..., None, None]
        tables = av*(M*M)[..., None, None]
        ns = (2, 2, 2, n, 3)
        actual_s = probs.sum(-2).reshape(ns).swapaxes(2, 3)
        ordinary_s = tables.sum(-2).reshape(ns).swapaxes(2, 3)
        # P and D from the same half-step pair. D has hidden endpoint slices on the true law.
        pair = circle.reshape(2, 2, 2, n, n).transpose(0, 3, 4, 1, 2)
        actual_p = p.sum((-1, -2)).transpose(0, 3, 4, 1, 2)
        remote = circle.reshape(2, 4, n*n).transpose(0, 2, 1)
        actual_d = p.sum((3, 4)).reshape(2, 4, 2, 3).transpose(0, 2, 3, 1)
        for name, ordinary, actual in (("F", tables, probs), ("S", ordinary_s, actual_s),
                                       ("P", pair, actual_p), ("D", remote, actual_d)):
            close(ordinary.sum(), norm(M)**2)
            close(actual.sum(), 1.)
            for t in (0., .04, .12, .3, 1., 2.):
                budget = exp(t)
                q, loss = density_cap(ordinary, budget)
                target = q[..., None, None, :] if name == "D" else q[..., None, :]
                e = np.maximum(actual-budget*actual.sum(-1, keepdims=True)*target, 0.).sum()
                if name == "D":
                    # Reveal the two hidden slices first. Positive part is convex.
                    d = p.sum((-1, -2)).reshape(2, 4, n*n).transpose(0, 2, 1)
                    big = np.maximum(d-budget*d.sum(-1, keepdims=True)*q[:, None, :], 0.).sum()
                    assert e <= big+TOL
                assert e <= norm(A)*sqrt(loss)/W+TOL
                # NFC85. Collapse every private row before squaring in the complete ends.
                paid = np.maximum(ordinary-budget*ordinary.sum(-1, keepdims=True)*q[..., None, :], 0).sum(-1)
                if name == "F":
                    mass = paid.sum(-1)
                elif name == "S":
                    mass = paid.swapaxes(2, 3).reshape(n, n)
                elif name == "P":
                    mass = paid.sum((0, 3))
                else:
                    mass = paid.sum(0).reshape(n, n)
                close(mass.sum(), loss)
                f = mass/M**2
                assert np.min(f) >= -TOL and np.max(f) <= 1+TOL
                sq_cost = float(np.sum(mass*f))
                assert sq_cost <= loss+TOL
                assert e <= norm(A)*sqrt(sq_cost)/W+TOL
                if name == "F":
                    mult = f[..., None, None]
                elif name == "S":
                    mult = f.reshape(2, 2, 2, n).swapaxes(2, 3)[..., None]
                elif name == "P":
                    mult = f[None, :, :, None, None]
                else:
                    mult = f.reshape(1, -1, 1)
                _, tilted = density_cap(mult*ordinary, budget)
                assert 2*tilted-sq_cost <= sq_cost+TOL
                if name in ("F", "P"):
                    close(tilted, sq_cost)
                squared += 1
                hit = high(actual, 2*t+1)
                assert actual[hit].sum() <= exp(-t)+e/(1-exp(-1))+TOL
                true_law += 1
    # Class support. The optimal output is uniform in the two-gap comparison.
    for n in (2, 3, 4):
        q, mul, inv, cls, cen = symmetric_group(n)
        for B in np.unique(cls):
            same = cls[mul[:, inv]] == B
            law = same*cen[B]/q**2
            for budget in (1., 1.5, 3., 5., q):
                _, cost = density_cap(law, budget)
                close(cost, max(0., 1-budget/cen[B]))
    # NFC86. One shared output density, unequal weights give different optimizers.
    for ai in range(6, 10):
        a = ai/10
        b = 1-a
        f = np.array([b, a])
        law = np.diag([a, b])
        q, plain = density_cap(law, 1.)
        close(q, [1., 0.])
        close(plain, b)
        _, tilted = density_cap(f[:, None]*law, 1.)
        close(2*tilted-np.diag(law)@(f*f), a*b)
        for v in np.linspace(0., 1., 21):
            close(a*(1-v)**2+b*v*v, a*b+(v-a)**2)
    # NFC87. A common erasure and one dedicated private letter per row.
    for m, eta, budget in product((4, 8, 20, 48), (.1, .25, .5), (1., 1.3, 2., 3.)):
        p = np.column_stack([np.full(m, (1-eta)/m), eta*np.eye(m)/m])
        h = max(0., eta-(budget-1+eta)/m)
        _, loss = density_cap(p, budget)
        close(loss, h)
        q = np.r_[1-eta, np.full(m, (budget-1+eta)/m)]/budget
        rem = np.maximum(p-budget*q/m, 0.).sum(1)*m
        close(np.mean(rem**2), h*h)
        _, tilted = density_cap(h*p, budget)
        close(2*tilted-h*h, h*h)
        s = np.linalg.svd(np.sqrt(p), compute_uv=False)
        r = int(budget)
        close(s[r:]@s[r:], eta*(1-r/m))
    print("Squared  ", squared, "true outer comparisons and 52 exact form checks")
    print("Caps     ", dual, "thresholds,", projection, "projection bounds,", true_law,
          "true posterior comparisons")


def controls():
    vs = [1/tanh(j*pi/32) for j in (1, 3)]
    for c in (1, 3):
        assert (4*vs[0]*vs[1]/sum(vs)**2)**c < 1
    ratio = Q(1)*Q(1, 3)**3/Q(1, 2)**6
    assert ratio == Q(64, 27)
    assert 2-40*Q(1, 20) == 0
    for k in range(5, 16):
        n = 2**k
        same = 2*n*asinh(sin(pi/n))
        fixed = 2*n*asinh(sin(pi/(n*n)))
        assert abs(same-2*pi) < 22/n**2 and 0 < fixed <= 2*pi/n  # equality up to rounding
        assert 0 < 2*same < 32
        u = np.arange(n)
        den0 = 4*np.sin(pi*u/n)**2
        coeff = np.array([2., 1., 0., 1.])[u % 4]
        for nx in (n, n*n):
            d = 4*sin(pi/nx)**2
            prediction = (2/d)/(coeff/(d+den0)).sum()
            if nx == n:
                assert prediction <= 2/3+TOL
            else:
                assert 0 <= 1-prediction < 9/n**2
        assert 0 < tanh(1.)**min(200, n//4) < 1
        assert 4*sin(pi/n)**2 * log(n) < .2
    for u, v, p, q in product(range(1, 6), repeat=4):
        assert (p*u+q*v)*(p*u**3+q*v**3)-(p*u*u+q*v*v)**2 == p*q*u*v*(u-v)**2
    for t, v, w in product((0., 1., 2.), repeat=3):
        a, b = 2*exp(-v*t), 3*exp(-w*t)
        close((a+b)*(a*v*v+b*w*w)-(a*v+b*w)**2, (v-w)**2*a*b)
    print("Controls  U(1), Maxwell, conformal pairs, critical geometry and UV")


def manifest():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NFC(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 88))
    assert doc.count(r"\[") == doc.count(r"\]") == len(tags)
    assert doc.count(r"\(") == doc.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all(s.startswith(("../", "./")) and (HERE/s).is_file() for s in links)
    src = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names and names == re.findall(r"^#print axioms (\w+)", src, re.M)
    assert len(names) == len(set(names))
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque|sorryAx)\b", src)
    print("Manifest ", len(tags), "equations,", len(links), "links,", len(names), "Lean theorems")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    toolchain = (core/"lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    result = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                             "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
    result.check_returncode()
    dep = re.findall(r"'Facet197\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Facet197\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in dep) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in dep)
    assert "warning:" not in result.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = manifest()
    projections()
    outer()
    double_arc()
    purifications()
    walls()
    moments()
    groups()
    center_product()
    matched_operators()
    caps()
    controls()
    if args.lean:
        lean(names)
