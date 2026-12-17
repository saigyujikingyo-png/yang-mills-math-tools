"""Finite reproducibility checks for physical-stable172. No production fields."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from itertools import combinations, product
import os
from pathlib import Path
import re
import subprocess

for opt in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[opt] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217)


def entropy():
    def kl(q, p):
        i = q > 0
        assert np.all(p[i] > 0)
        return q[i] @ np.log(q[i] / p[i])

    for j in range(1, 97):
        p = RNG.uniform(0.1, 1.1, size=(5, 2))
        p[:, 1] = p[:, 0]  # a finite gauge orbit with two representatives
        p /= p.sum()
        active = np.repeat((np.arange(5) != (j % 5))[:, None], 2, axis=1)
        q = RNG.exponential(size=p.shape) * active
        q[:, 0] = 0
        q /= q.sum()
        assert q[:, 0].sum() == 0
        z = 0.1 + j / 17
        kernel = RNG.random((5, 7))
        kernel /= kernel.sum(axis=1, keepdims=True)
        target = q.sum(axis=1) @ kernel
        ref = (z * p * active).sum(axis=1) @ kernel
        majorant = ref * RNG.uniform(0.5, 1.3, size=7)
        assert np.log(z) - kl(q, p) <= -kl(target, ref) + 2e-14
        assert -kl(target, ref) <= np.log(2) - kl(target, majorant) + 2e-14
        # Binary restriction and product reference in NV14
        qa = RNG.uniform(size=(5, 2))
        qa /= qa.sum()
        keep = qa * active
        s = keep.sum()
        assert s * kl(keep / s, p) <= kl(qa, p) + np.log(2) + 2e-14
        assert sum(kl(qa.sum(axis=k), p.sum(axis=k)) for k in [0, 1]) <= kl(qa, p) + 2e-14
        f = RNG.normal(size=7)
        log_z = np.log(ref @ np.exp(f))
        assert target @ f <= kl(target, ref) + log_z + 2e-14
    # A repeat of one rare bit does not have the many-site tail.
    assert F(1, 17) > F(1, 17) ** 5
    print("NV9–16,23   96 finite KL tilts, zero representatives and mixed entropies")


def board():
    # Exact integers. T is positive and symmetric, inserted kernels need not commute.
    t = np.array([[2, 1, 1], [1, 4, 2], [1, 2, 3]], dtype=object)
    power = np.linalg.matrix_power
    count = 0
    for length in range(33, 118):
        for d in range(1, min(8, length // 16) + 1):
            k = 1 << ((length // (2*d)).bit_length() - 1)
            w = F(length, k) - d
            assert d <= w < 3*d and k % 4 == 0
            n = min(4, length // (4*d))
            gaps = [3*d] * n
            gaps[-1] += length - 4*d*n
            assert F(n, k) + sum((g-w)/length for g in gaps) == 1
            assert min(gaps) >= w
            z = int(np.trace(power(t, length)))
            a = np.eye(3, dtype=object)
            rhs = z ** (k-n)
            for g in gaps:
                band = np.minimum(RNG.integers(0, 6, size=(3, 3)).astype(object), power(t, d))
                a = a @ band @ power(t, g)
                rhs *= int(np.trace(power(band.T @ band, k//2) @ power(t, length-k*d)))
            assert int(np.trace(a))**k <= rhs
            for small in {1, d//2+1, d}:
                for offset in {0, d-small}:
                    s = [i*d+offset for i in range(0, k, 4)]
                    assert len(s)**4 * 4**4 == k**4
                    assert min(np.diff(s + [length+s[0]])) >= 4*small
            count += 1
    print(f"NV18,22     {count} exact cyclic trace tests, odd lengths and offset witnesses")


def geometry():
    count = 0
    for d in range(8, 93):
        for length in (8*d, 12*d-1, 37*d+3, 89*d-9):
            n = (4*length + d-1)//d
            centres = [i*length//n for i in range(n)]
            gaps = np.diff(centres+[length])
            assert min(gaps)*8 >= d and max(gaps) <= (d+3)//4
            assert max(gaps)+1 <= d//2
            assert (d+d)*8//d+1 <= 17
            for ell in (6*d-3, 6*d, 7*d+1):
                if length < ell:
                    continue
                h = (ell+d-1)//d
                work = [(i*h, (i+1)*h) for i in range((length//d)//h)]
                work[-1] = (work[-1][0], length//d)
                for left, right in work:
                    assert ell <= (right-left)*d <= 3*ell
                    used = range(left, right-1, 2)
                    assert len(used)*3 >= right-left and used[-1]+1 < right
            count += 1
    # Cut seams in an actual 4-torus. Interior plaquette counts by axis.
    for shape in [(8, 8, 8, 8), (7, 8, 9, 10)]:
        i = np.indices(shape).reshape(4, -1)
        labels = (i >= (np.array(shape)//2)[:, None]).T
        crosses = np.vstack([labels[:, j] != (np.roll(labels[:, j].reshape(shape), -1, axis=j)).ravel()
                             for j in range(4)])
        cuts = sum(int(np.count_nonzero(crosses[j] | crosses[k])) for j, k in combinations(range(4), 2))
        explicit = 6*np.prod(shape)-sum(np.prod([shape[a]-2 if a in axes else shape[a] for a in range(4)])
                                         for axes in combinations(range(4), 2))
        assert cuts == explicit and cuts <= 24*np.prod(shape)/min(shape)
    print(f"NV19,24,28  {count} closed grids and exact four-axis seam counts")


def powers():
    for v in [F(0), F(1, 100000)]:
        t0, u = F(6, 25)-10000*v, F(1, 2)-10000*v
        assert u-t0 == F(13, 50) and t0 > 50*v
        assert 42*v + 2*u <= 1 and 9*v <= (F(1, 2)-u)/2
        assert max(-4*u, -2, 2*u-3, 1000*v-2, 1000*v-1-2*u) <= -F(8, 5)
        assert 4*u-F(3, 2) > 38*v
        assert 42*v-F(1, 25) < 0 and 26*v+F(9, 25)-F(1, 2) < 0
        assert 1012*v+4*u-2 <= 0 and 1012*v+2*u-1 <= 0
        assert 6*(t0+3*v)+15*v <= F(36, 25)
    assert 2-F(10, 100000) == F(19999, 10000)
    assert 4*4*10000+1 == 160001
    assert F(4, 3)*(1+F(2, 16))+F(4, 8) == 2
    assert F(4, 3)*(1+F(1, 14))+F(4, 7) == 2
    assert F(3, 4)*(160001+8) <= 160001
    for a in [1, 2, 7, 17**4, 10**12]:
        ratio = 4*a*a
        r = 16*ratio**12+31
        d = r
        i = 0
        while True:
            assert (2*a)**(2*i)*d <= r
            if d < 8*ratio:
                break
            nxt = d//ratio
            assert 8 <= nxt and ratio*nxt <= d <= 2*ratio*nxt
            i, d = i+1, nxt
        assert 8 <= d < 8*ratio
    print("NV7–8,20–21,26–30,39,49   rational exponents and five recursion ratios")


def mul(a, b):
    x, v = a[..., :1], a[..., 1:]
    y, w = b[..., :1], b[..., 1:]
    return np.concatenate([x*y-(v*w).sum(-1, keepdims=True), x*w+y*v+np.cross(v, w)], axis=-1)


def conj(a):
    return a * np.array([1., -1., -1., -1.])


def unit(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def qexp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(r), np.sinc(r/np.pi)*v], axis=-1)


def qlog(q):
    r = np.linalg.norm(q[..., 1:], axis=-1, keepdims=True)
    return np.arctan2(r, q[..., :1])*q[..., 1:]/r


def gauge():
    shape = (8,)*4
    q = lambda *sh: unit(RNG.normal(size=sh+(4,)))
    x, y = q(2, 4, *shape)
    a, b = q(2, *shape)
    def action(u, g):
        return np.stack([mul(mul(g, u[j]), conj(np.roll(g, -1, axis=j))) for j in range(4)])
    def plaquettes(u):
        return np.stack([mul(mul(u[j], np.roll(u[k], -1, axis=j)),
                             conj(mul(u[k], np.roll(u[j], -1, axis=k))))[..., 0]
                         for j, k in combinations(range(4), 2)])
    xx, yy = action(x, a), action(y, b)
    err = abs(plaquettes(x)-plaquettes(xx)).max()
    assert err < 4e-15
    z = action(y, mul(conj(a), b))
    assert np.allclose(np.linalg.norm(x-z, axis=-1), np.linalg.norm(xx-yy, axis=-1), atol=3e-15, rtol=0)
    # Gaussian regression of Z_x-U Z_y on Z_x, fixed unit quaternion coefficients.
    chi = unit(RNG.normal(size=7))
    eta = unit(RNG.normal(size=7))
    eye = np.eye(4)
    def block(coeff, frames):
        return np.hstack([c * mul(conj(h), eye).T for c, h in zip(coeff, frames)])
    left = block(chi, q(7))
    diff = left - mul(q(), block(eta, q(7)).T).T
    A = diff @ left.T
    W0 = diff-A@left
    assert abs(W0 @ left.T).max() < 2e-15
    assert abs((diff*diff).sum()-(A*A).sum()-(W0*W0).sum()) < 8e-15
    print(f"NV4,25      noncommutative 8⁴ frame and regression, plaquette error {err:.3g}")


def incidence(n):
    sites = list(product(*(range(1, side) for side in n)))
    pos = {x: j for j, x in enumerate(sites)}
    edges = []
    for i in range(4):
        for x in product(*(range(0, side+1) for side in n)):
            if x[i] == n[i]:
                continue
            y = (*x[:i], x[i]+1, *x[i+1:])
            if x in pos or y in pos:
                edges.append((x, y))
    D = np.zeros((len(edges), len(sites)))
    for i, (x, y) in enumerate(edges):
        if x in pos:
            D[i, pos[x]] = -1
        if y in pos:
            D[i, pos[y]] = 1
    return D, np.array(sites)


def determinant():
    largest = np.zeros(5)
    for shape in [(2, 2, 2, 2), (2, 3, 4, 3), (3,)*4, (4,)*4]:
        D, x = incidence(shape)
        n = np.array(shape)
        lap = D.T@D
        lam = (4*np.sin(np.pi*x/(2*n))**2).sum(-1)
        basis = (np.sqrt(2/n)*np.sin(np.pi*x[:, None]*x[None, :]/n)).prod(-1)
        assert abs(lap@basis-basis*lam).max() < 1e-13
        grad = D@basis
        assert ((grad*grad) * min(shape)**4 / lam).max() < 16.01
        variance = np.sum((grad/lam)**2, axis=1)
        inv = np.linalg.inv(lap)
        residual = abs(variance - ((D@inv)**2).sum(axis=1)).max()
        # M need not be self-adjoint. Colour skewness kills the linear trace.
        eye = np.eye(3)
        D3 = np.kron(D, eye)
        root = np.kron((basis/np.sqrt(lam))@basis.T, eye)
        Z = RNG.normal(size=(len(D), 3))*0.006
        z = np.linalg.norm(Z, axis=1)
        K = np.cross(Z[:, None, :], eye).transpose(0, 2, 1)
        J = eye + ((1-z/np.tan(z))/z**2)[:, None, None]*(K@K)
        def assemble(m, d):
            return np.einsum("ijk,il->ijlk", m, d).reshape(3*len(D), -1)
        linear = -assemble(K, abs(D))
        B = -assemble(J, D)+linear
        M = -D3.T@B
        rel = root@M@root
        A = rel-np.eye(len(M))
        assert abs((root@D3.T@linear@root).trace()) < 1e-14
        sign, logdet = np.linalg.slogdet(rel)
        norm_sq = (Z*Z).sum()
        assert sign == 1 and abs(logdet) < norm_sq and (A*A).sum() < norm_sq
        f = RNG.normal(size=(len(x), 3))
        left, right = np.maximum(-D, 0)@f, np.maximum(D, 0)@f
        def transform(t):
            return qlog(mul(mul(qexp(t*left), qexp(Z)), qexp(-t*right)))
        h = 3e-6
        deriv = (transform(h)-transform(-h))/(2*h)
        err = abs(deriv.ravel()-B@f.ravel()).max()
        largest = np.maximum(largest, [residual, variance.max(), err, abs(logdet)/norm_sq,
                                      abs(A-A.T).max()])
    assert np.all(largest[:4] < [1e-13, 0.5, 1e-8, 1.0]) and largest[4] > 0
    print("NV43–46     variance error, max, dlog error, logdet/energy, asymmetry "
          + " ".join(f"{v:.3g}" for v in largest))


def auxiliary():
    for j in range(49):
        x = RNG.uniform(0, 1, size=48)
        x[:j] = 0
        # Smooth cutoffs at two ends, plus the empty and full support cases.
        positive = lambda y: np.exp(-1/np.maximum(y, 1e-100))
        a, b = positive(x), positive(1-x)
        keep = a/(a+b)
        s = keep.mean()
        u, v = positive(s-0.25), positive(0.5-s)
        phi = u/(u+v)
        weights = 1-phi+phi*keep/s if s > 0.25 else np.ones_like(keep)
        assert weights.min() >= 0 and weights.max() <= 4 and abs(weights.mean()-1) < 1e-14
        if s >= 0.5:
            assert all(weights[:j] == 0)
    signs = np.array(list(product([-1, 1], repeat=8)))
    linear = signs @ RNG.normal(size=(8, 50))
    psi = (np.max(abs(linear), axis=1) < 12)
    assert psi.mean() >= 0.5 and (psi/psi.mean()).max() <= 2
    q = RNG.normal(size=(100, 4, 3))
    r = np.linalg.qr(RNG.normal(size=(4, 4)))[0]@q
    assert np.allclose((r*r).sum((1, 2)), (q*q).sum((1, 2)))
    assert np.all(((r*r).sum(-1)**2).sum(-1) <= 4*((q*q).sum(-1)**2).sum(-1))
    for n in [2, 7, 109]:
        assert sum(F(1, 2**i) for i in range(n)) < 2
        assert sum(F(1) for i in range(n)) == n  # log divergence at fourth order
    assert 4-3 > 0 and 4-4 == 0 and 2-3 < 0
    assert 2-40*F(1, 20) == 0
    assert abs(2*(2-2*np.cos(np.pi/2))-4) < 1e-14
    print("NV34–40,47–52  shift, simultaneous signs, four blocks and endpoint failures")


def subdivision():
    # Four-dimensional grid choice reduces exactly to one-axis residues.
    def cuts(r, s, offset):
        x = [0, s+offset]
        while x[-1]+2*s <= r:
            x.append(x[-1]+s)
        x.append(r)
        return x

    count = 0
    for s in range(2, 21):
        for r in range(4*s, 10*s+2):
            hist = np.zeros(r+1, dtype=int)
            for o in range(s):
                points = cuts(r, s, o)
                length = np.diff(points)
                assert s <= min(length) and max(length) <= 2*s
                hist[points[1:-1]] += 1
                count += 1
            assert hist.max() <= 1
    # An inactive subtree is integrated as a full probability, also at a=0,1.
    def recurse(depth, seed):
        if depth == 0:
            return F(1)
        a = F(seed % 11, 10)
        return a+(1-a)*sum(F(i, 6)*recurse(depth-1, seed*7+i) for i in range(1, 4))
    assert all(recurse(5, k) == 1 for k in range(11))
    for h in [1, 2, 5, 8]:
        lam = 17
        b = 16*lam**(3**(h-1))
        radii = [b//lam**(3**j) for j in range(h)]+[1]
        for a, u in zip(radii, radii[1:]):
            assert a**12*b**4 <= b**12*u**4
    # Random-ray projection fixes the sphere even for large-amplitude extensions.
    a = 0.49*unit(RNG.normal(size=(1500, 4)))
    u = unit(RNG.normal(size=a.shape))
    v = RNG.random((len(u), 1))*unit(RNG.normal(size=a.shape))
    def ray(x):
        n = unit(x-a)
        dot = (a*n).sum(-1, keepdims=True)
        return a+n*(np.sqrt(1-(a*a).sum(-1, keepdims=True)+dot**2)-dot)
    assert abs(ray(u)-u).max() < 2e-15
    assert abs(np.linalg.norm(ray(v), axis=-1)-1).max() < 2e-15
    print(f"NV55–64     {count} offset grids, depth-five tree laws and critical ray projection")


def reverse_gibbs():
    # Q8 is a noncommutative finite subgroup. The cycle has one fixed old site,
    # one free site, one mixed site. Only edges incident to the free site swap.
    elements = np.vstack([np.eye(4), -np.eye(4)])
    matrix = mul(elements[:, None, :], elements[None, :, :]) @ elements.T
    table = matrix.argmax(-1)
    inverse = (conj(elements) @ elements.T).argmax(-1)
    assert np.any(table != table.T) and np.all(table[np.arange(8), inverse] == 0)
    edge_weight = np.exp(-(1+0.17*(2-2*elements[:, 0]))**2)
    def apply_frame(field, g):
        return table[table[g, field], inverse[np.roll(g, -1, axis=-2)]]
    # Normalizers for all possible one-copy fields, both new sites integrated.
    fields = np.array(list(product(range(8), repeat=3)), dtype=int)
    frames = np.array([[0, *k] for k in product(range(8), repeat=2)])
    vals = apply_frame(fields[:, None, :, None], frames[None, :, :, None])
    partition = edge_weight[vals[..., 0]].prod(-1).mean(axis=1).reshape(8, 8, 8)
    def density(field, g):
        vals = apply_frame(field, g)
        norms = partition[field[:, 0], field[:, 1], field[:, 2]]
        return (edge_weight[vals].prod(axis=1) / norms).prod(axis=1)
    frames = np.array(list(product(range(8), repeat=4))).reshape(-1, 2, 2)
    worst = 0.
    for trial in range(12):
        g = np.concatenate([np.broadcast_to(RNG.integers(8, size=(1, 2)), (len(frames), 1, 2)),
                            frames], axis=1)
        y = RNG.integers(8, size=(3, 2))
        def pullback(frame):
            temp = apply_frame(y, frame)
            temp[:, :2] = temp[:, :2, ::-1]
            return apply_frame(temp, inverse[frame])
        base = g.copy()
        base[:, 1] = RNG.integers(8, size=(1, 2))
        fixed = pullback(base)
        moved = g.copy()
        moved[:, 1] = table[table[g[:, 1, ::-1], inverse[base[:, 1, ::-1]]], base[:, 1]]
        actual = density(pullback(g), g)
        expected = density(fixed, moved)
        worst = max(worst, abs(actual-expected).max())
        # For each mixed value the free-site marginal agrees after summation.
        lhs = actual.reshape(64, 64).mean(axis=0)
        rhs = density(fixed, g).reshape(64, 64).mean(axis=0)
        assert abs(lhs-rhs).max() < 2e-13
    assert worst < 2e-12
    print(f"NV67–68     {12*len(frames)} Q8 inverse-input Gibbs checks, error {worst:.3g}")


def audit():
    tags = []
    for path in HERE.glob("*.md"):
        doc = path.read_text()
        tags.extend(map(int, re.findall(r"\\tag\{NV([0-9]+)\}", doc)))
        for link in re.findall(r"\]\(([^)]+)\)", doc):
            target = link.split("#")[0]
            assert (HERE/target).is_file(), (path.name, target)
    assert sorted(tags) == list(range(1, 72)), sorted(tags)
    assert not re.search(r"\b(axiom|sorry|admit)\b", (HERE/"Audit.lean").read_text())
    print("NV1–71      tags unique and all local links resolve")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib caches not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", "Audit.lean"], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0 finite algebra passed with warnings as errors")


def main():
    if not __debug__:
        raise RuntimeError("checks need Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for check in [entropy, board, geometry, powers, gauge, determinant, auxiliary,
                  subdivision, reverse_gibbs, audit]:
        check()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
