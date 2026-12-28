"""HLW finite checks, no field samples or writes. Optional local Lean pass."""
from fractions import Fraction
from itertools import product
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
        raise RuntimeError("cached Mathlib required with --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    records = re.findall(r"'HolWind245\.(\w+)' depends on axioms: \[([^\]]+)\]",
                         proc.stdout)
    records += [(x, "") for x in re.findall(
        r"'HolWind245\.(\w+)' does not depend on any axioms", proc.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert sorted(n for n, _ in records) == sorted(names) and len(names) == 27
    assert all(not used or set(used.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, used in records)
    print("Lean 4.32", len(records), "finite statements verified")


RNG = np.random.default_rng(245118)
TOL = 3e-10


def close(a, b):
    assert np.allclose(a, b, atol=TOL, rtol=TOL), (a, b)


def norm(p, axis=None):
    return p / p.sum(axis=axis, keepdims=True)


def fourier():
    # Chebyshev second-kind quadrature for S^3 angular Haar.
    th = np.arange(1, 501) * math.pi / 501
    c, s = np.cos(th), np.sin(th)
    nrep = 0
    for beta in (.25, .5, 1., 2., 5., 10., 20., 40.):
        q = (4*beta)/(1+4*beta)
        for b in (beta, 3*beta, 6*beta):
            w = norm(np.exp(b*(c-1))*s*s)
            mult = np.array([w@(np.sin(d*th)/(s*d)) for d in range(1, 25)])
            for d, z in enumerate(mult, 1):
                sharp = math.prod(12*beta/(12*beta+2*t+1) for t in range(1, d))
                assert -TOL <= z <= sharp+TOL <= q**(d-1)+2*TOL
                if 2 <= d < 24:
                    close(mult[d-2] - mult[d], 2*d*z/b)
                nrep += 1
            for n in (2, 6, 18):
                tail = np.arange(2, 25)**2 @ mult[1:]**n
                upper = (1+q**n)/(1-q**n)**3-1
                assert tail <= upper + TOL
    print("S^3", nrep, "multipliers and 72 truncated convolution sums")


# Index order x,t,y,z. Each entry is an initial vertex and an axis.
def move(v, a, steps, shape):
    w = list(v)
    w[a] += steps
    if a:
        w[a] %= shape[a]
    return tuple(w)


def marked(v, a, outward, pin, h):
    x, t, y, z = v
    if outward:
        return ((a != 1 and t in (0, h)) or
                (pin and a == 1 and y == z == 0))
    return pin and all(not v[j] for j in (1, 2, 3) if a != j)


def mesh_geometry():
    tests = raw = 0
    for B, r in ((24, 3), (40, 4)):
        # One interior node per interval per shifted mesh.  The first and
        # last nodes straddle the periodic seam on unpinned axes.
        shape = (3, 2*B+2, B+3, B+1)
        h = B+1
        for outward, pin in product((False, True), repeat=2):
            prior, fixed = set(), None
            vertices = set()
            for j in range(r):
                grid = [[0, 1, 2]]
                for a in (1, 2, 3):
                    ends = [0, h, shape[a]] if (a == 1 and outward) else [0, shape[a]]
                    marks = set(ends[:-1]) if pin or (outward and a == 1) else set()
                    for lo, hi in zip(ends, ends[1:]):
                        n = 4*(hi-lo)//B
                        for k in range(n):
                            p = lo + (hi-lo)*k//n
                            d = lo + (hi-lo)*(k+1)//n-p
                            marks.add(p + d//4 + j*d//(2*r))
                    grid.append(sorted(marks))
                edges, paid, points = set(), set(), set()
                for a in range(4):
                    lines = list(grid)
                    lines[a] = range(shape[a]-(a == 0))
                    for v in product(*lines):
                        if marked(v, a, outward, pin, h):
                            paid.add((v, a))
                        else:
                            edges.add((v, a))
                            points.update((v, move(v, a, 1, shape)))
                # F contains additional off-mesh raw edges. Only D is common
                # to every grid after deleting F.
                paid = {e for e in paid if not marked(*e, outward, False, h)}
                if fixed is not None:
                    assert paid == fixed
                fixed = paid
                assert not prior & edges
                if not pin:
                    assert not vertices & points
                prior |= edges
                vertices |= points
                raw += len(edges)
                tests += 1
    print("Geometry", tests, "ordered meshes,", raw, "unpaid raw-edge occurrences")


def rank2(rows):
    piv = {}
    for v in rows:
        while v:
            k = v.bit_length()
            if k not in piv:
                piv[k] = v
                break
            v ^= piv[k]
    return len(piv)


def cell(shape):
    verts = list(product(*(range(n) for n in shape)))
    edges = [(v, a) for v in verts for a in range(4)
             if a or v[0] < shape[0]-1]
    idx = {e: i for i, e in enumerate(edges)}
    faces = []
    for v, a in edges:
        for b in range(a+1, 4):
            va, vb = move(v, a, 1, shape), move(v, b, 1, shape)
            faces.append([idx[(v, a)], idx[(va, b)], idx[(vb, a)], idx[(v, b)]])
    return verts, edges, np.asarray(faces)


def center_rank():
    cases = 0
    for shape in ((2, 4, 3, 3), (3, 5, 4, 3), (3, 6, 3, 5)):
        verts, edges, faces = cell(shape)
        for outward, pin in product((False, True), repeat=2):
            fixed = {i for i, e in enumerate(edges) if marked(*e, outward, pin, 2)}
            inc = {v: 0 for v in verts}
            roots = set()
            for i, (v, a) in enumerate(edges):
                w = move(v, a, 1, shape)
                if i in fixed:
                    roots.update((v, w))
                else:
                    inc[v] ^= 1 << i
                    inc[w] ^= 1 << i
            curl = [sum(1 << int(i) for i in row if i not in fixed) for row in faces]
            grad = [u for v, u in inc.items() if v not in roots]
            assert all(not (f & h).bit_count() % 2 for f in curl for h in grad)
            d = len(edges)-len(fixed)-rank2(curl)-rank2(grad)
            assert d == (0 if pin else (2 if outward else 3))
            cases += 1
    print("GF(2)", cases, "relative ranks. Forward/return 2,3 and 0,0 after pinning")


def mul(x, y):
    x, y = np.broadcast_arrays(x, y)
    a, u = x[..., :1], x[..., 1:]
    b, v = y[..., :1], y[..., 1:]
    return np.concatenate((a*b-(u*v).sum(axis=-1, keepdims=True),
                           a*v+b*u+np.cross(u, v)), axis=-1)


def inv(x):
    return x*np.array([1, -1, -1, -1])


def unit(n):
    x = RNG.normal(size=(n, 4))
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def path_rotation():
    # The changes use the original suffix at every link. Both the product
    # and the effective curvature are tested for noncommuting quaternions.
    count = 0
    for n in (1, 2, 3, 7, 13, 29):
        for _ in range(5):
            v, fields = unit(n), unit(n)*6
            h = unit(1)[0, 1:]
            h /= np.linalg.norm(h)
            q = np.zeros((n+1, 4))
            q[n, 0] = 1.
            for a in reversed(range(n)):
                q[a] = mul(v[a], q[a+1])
            def turn(t):
                return np.r_[math.cos(t), math.sin(t)*h]
            for t in (-2*math.pi, -1.1, -.05, .02, 1.9, 2*math.pi):
                links = mul(mul(q[:-1], turn(t/n)), inv(q[1:]))
                val = q[-1]
                for u in links:
                    val = mul(val, u)
                close(val, mul(q[0], turn(t)))
                curvature = -np.sum(links*fields)/n**2
                assert curvature >= -6/n-TOL
                count += 1
    print("SU(2)", count, "curvature and holonomy checks under distributed rotations")


def short_words():
    shape = (3, 4, 3, 4)
    verts, edges, faces = cell(shape)
    a = np.array([verts.index(v) for v, _ in edges])
    b = np.array([verts.index(move(v, i, 1, shape)) for v, i in edges])
    # Three quadrants of yz at every vertex.
    idx = {e: i for i, e in enumerate(edges)}

    def loop(x, dy, dz):
        values = np.zeros((len(verts), 4))
        values[:, 0] = 1
        w = verts[:]
        for direction, sign in ((2, dy), (3, dz), (2, -dy), (3, -dz)):
            v = [move(t, direction, sign, shape) for t in w]
            q = x[[idx[(t, direction)] for t in (w if sign > 0 else v)]]
            values = mul(values, q if sign > 0 else inv(q))
            w = v
        return values

    def report(x):
        u, v, w, z = x[faces.T]
        plaquettes = mul(mul(u, v), inv(mul(z, w)))
        r = np.stack([loop(x, dy, dz) for dy, dz in ((1, 1), (1, -1), (-1, 1))], 1)
        assert np.min(np.abs(np.linalg.det(r[..., 1:]))) > 1e-12
        pair = mul(r[:, :, None], r[:, None, :])
        triple = mul(pair[:, 0, 1], r[:, 2])
        y = x[:, None, None]
        transport = mul(mul(r[a, :, None], y), mul(r[b, None], inv(y)))
        return np.concatenate([q[..., 0].ravel() for q in
                               (plaquettes, r, pair, triple, transport)])

    checks = 0
    for _ in range(5):
        x = unit(len(edges))
        g = unit(len(verts))
        gauged = mul(mul(g[a], x), inv(g[b]))
        ref = report(x)
        close(ref, report(gauged))
        for axis in (1, 2, 3):
            mask = np.array([i == axis and v[i] == shape[i]-1 for v, i in edges])
            y = x.copy()
            y[mask] *= -1
            close(ref, report(y))
            line = [(tuple(j if i == axis else 0 for i in range(4)), axis)
                    for j in range(shape[axis])]
            def trace(q):
                val = np.array([1., 0, 0, 0])
                for e in line:
                    val = mul(val, q[idx[e]])
                return val[0]
            assert abs(trace(x)) > 1e-9
            close(trace(x), -trace(y))
            checks += 1
    print("SU(2)", 5, "noncommuting gauge tables,", checks,
          "center changes invisible to", ref.size, "local half-traces each")


def marg(p, *idx):
    # Retain singleton axes for broadcasting.
    axes = tuple(j for j in range(p.ndim) if j not in idx)
    return p.sum(axis=axes, keepdims=True)


def info(p, a, b, cond=()):
    return np.log((marg(p, *a, *b, *cond)*marg(p, *cond)) /
                  (marg(p, *a, *cond)*marg(p, *b, *cond)))


def energy(t):
    return np.log1p(np.maximum(0, t))


def ratio_step(t):
    return np.where(t > 0, 1/(1+np.maximum(0, t)), 0)


def check_tables():
    # X-U-(A,B,V), arbitrary conditional overlap of A and B. The first two
    # rows of X stand for one mark. A and B can be partly dependent on U,V.
    gchecks = bands = spikes = masks = 0
    for _ in range(64):
        prior = norm(np.exp(RNG.normal(size=(3, 3))*2))
        bridge = np.exp(RNG.normal(size=(3, 4, 4, 3))*2)
        bridge /= bridge.sum(axis=(1, 2, 3), keepdims=True)
        p = norm(prior[:2, :, None, None, None]*bridge[None])
        X, U, A, B, V = [(i,) for i in range(5)]
        s, t = info(p, X, U), info(p, X, V)
        j = info(p, A, B)
        ra, rb = info(p, X, V, A), info(p, X, V, B)
        extra = (info(p, X, A, V)+info(p, X, B, V)+
                 info(p, X, U, A+B)+info(p, A, B, X))
        close(j, 2*t-s-ra-rb+extra)
        drev = energy(s)-energy(t)-ratio_step(t)*(1-np.exp(t-s))
        assert drev.min() > -TOL
        close((p*drev).sum(), (p*(energy(s)-energy(t))).sum())
        for ell in (.2, 1., 3.):
            delta = .25
            cap = math.log((1+(2-delta)*ell)/(1+ell))-1/(1+ell)
            bad = (t >= ell) & (s >= (2-delta)*t)
            assert np.all(np.where(bad, drev-cap, drev) >= -TOL)
            spikes += int(bad.sum())

        for axis, r in ((2, ra), (3, rb)):
            # Given one report, test the two cap swap and its expectation.
            b = marg(p, 1, axis, 4).squeeze()
            for y in range(b.shape[1]):
                q = norm(b[:, y, :])
                prod = np.outer(q.sum(1), q.sum(0))
                ll = np.log(q/prod)
                w = q[:, :, None, None]*q[None, None, :, :]
                v = w.transpose(0, 3, 2, 1)
                lr = np.log(w/v)
                close((w*lr).sum(), 2*((q-prod)*ll).sum())
                assert ((1+lr.max())*np.maximum(w-v, 0).sum()+TOL
                        >= 2*(q*ll).sum())
                masks += 1
            assert np.sum(p*r) <= np.sum(p*info(p, U, V, (axis,)))+TOL

        # Remove two binary labels.  The order of reveal matters.
        q = marg(p, 2, 3).reshape(2, 2, 2, 2)
        full = info(q, (0, 1), (2, 3))
        small = info(q, (0,), (2,))
        close(full-small, info(q, (1,), (2, 3), (0,))+info(q, (0,), (3,), (2,)))
        for v in (.2, .8, 1.5):
            assert (q*(full > small+2*math.log(2)+2*v)).sum() <= 2*math.exp(-v)+TOL

        # Pointwise KL decomposition for a fixed X and a weighted
        # two-projection test using a rigorous elementary norm upper bound.
        reduced = p.reshape(2, 3, 2, 2, 2, 2, 3).sum(axis=(3, 5))
        rem_ab = [info(reduced, X, a) for a in (A, B)]
        for a, paid in zip((A, B), rem_ab):
            expected_bits = (p*info(p, X, a)).sum()-(reduced*paid).sum()
            assert -TOL <= expected_bits <= math.log(2)+TOL
        q = marg(p, 2, 3).squeeze()
        rmax = np.max(q/np.outer(q.sum(1), q.sum(0)))
        for x in range(2):
            w = norm(p[x])
            w_ab = w.sum(axis=(0, 3))
            density = w_ab/q
            d = (w_ab*np.log(density)).sum()
            # Binary discrimination, X=x versus the unconditioned law.
            mixture = np.stack([w, p.sum(axis=0)])/2
            f = (density*np.log(density)-
                 (density+1)*np.log((density+1)/2))/2
            root_js = (mixture*info(mixture, X, A+B)).sum()
            close(root_js, (f*q).sum())
            iu = (mixture*info(mixture, X, U)).sum()
            iv = (mixture*info(mixture, X, V)).sum()
            assert root_js <= iu+TOL
            for a, loss in ((A, ra), (B, rb)):
                ja = (mixture*info(mixture, X, a)).sum()
                r = (mixture*info(mixture, X, V, a)).sum()
                assert r <= (w*loss[x]).sum()/2+TOL
                assert root_js-ja <= iu-iv+r+TOL
            u = (w*info(p, X, A)[x]).sum()
            v = (w*info(p, X, B)[x]).sum()
            ds, dt = (w*s[x]).sum(), (w*t[x]).sum()
            rr = max((w*ra[x]).sum(), (w*rb[x]).sum())
            assert dt <= min(u, v)+rr+TOL and max(u, v) <= d+TOL <= ds+2*TOL
            short = norm(reduced[x])
            u0, v0 = [(short*f[x]).sum() for f in rem_ab]
            assert u0 <= u+TOL and v0 <= v+TOL
            assert dt <= (u0+v0)/2+((u-u0)+(v-v0))/2+rr+TOL
            for axis, cost in ((1, u), (0, v)):
                proj = w_ab.sum(axis=axis, keepdims=True)/q.sum(axis=axis, keepdims=True)
                close((w_ab*np.log(density/proj)).sum(), d-cost)
            for exponent in (1., 1.2, 1.8, 2.):
                alpha = 1-exponent/2
                log_norm = (2/exponent-1)*math.log(rmax)
                assert u+v <= exponent*(d+log_norm)+TOL
                assert dt <= (1-alpha)*ds+alpha*math.log(rmax)+rr+TOL
                gchecks += 1
        bands += 1
    print("Scores", bands, "marked tables,", masks, "exchange laws,", gchecks,
          "entropy profiles, 256 JS bounds,", spikes, "test atoms above logarithmic drop thresholds")


def many_reports():
    tests = 0
    for n in range(2, 8):
        # The common input is coordinate 0, the full cut coordinate 1,
        # n individual binary reports then a final cut.
        Y = list(range(2, n+2))
        X, U, V = (0,), (1,), (n+2,)
        for _ in range(12):
            bridge = np.exp(1.2*RNG.normal(size=(3,)+(2,)*n+(3,)))
            bridge /= bridge.sum(axis=tuple(range(1, n+2)), keepdims=True)
            prior = norm(np.exp(RNG.normal(size=(3, 3))))
            p = prior.reshape((3, 3)+(1,)*(n+1))*bridge[None]
            def total(cond):
                return sum(info(p, (b,), Y[:i], cond) for i, b in enumerate(Y))
            j = total(())
            s = info(p, X, U)
            t = info(p, X, V)
            losses = [info(p, X, V, (a,)) for a in Y]
            extra = sum(info(p, X, (a,), V) for a in Y)
            close(j, n*t-s-sum(losses)+extra+info(p, X, U, Y)+total(X))
            for x in range(3):
                w = norm(p[x])
                ds, dt = (w*s[x]).sum(), (w*t[x]).sum()
                rem = max((w*r[x]).sum() for r in losses)
                dg = (w*info(p, X, Y)[x]).sum()
                dv = sum((w*info(p, X, (a,))[x]).sum() for a in Y)/n
                assert dt-rem <= dv+TOL and dv <= dg+TOL <= ds+2*TOL
                # p=1 version of the multilinear bound.
                assert n*dv <= dg+j.max()+TOL
                tests += 1
    print("Multilinear", tests, "fixed-input profiles, two through seven reports")


def layer_films():
    # Binary nearest-layer Gibbs control with a shared outside spin.
    # Conditionally on that spin the components between retained levels
    # factorize. The unconditional projection loss must be larger.
    L = 12
    x = np.array(list(product((-1., 1.), repeat=L+1)))
    u = x[:, :L]
    xp = np.roll(u, -1, axis=1)
    outside = x[:, -1]
    p = norm(np.exp((u*xp)@RNG.normal(size=L)*.3+
                    outside*(u@RNG.normal(size=L))*.3))
    g = np.exp(xp@RNG.normal(size=L)*.25)
    g /= p@g

    def encode(cols):
        return ((x[:, cols] > 0) @ (1 << np.arange(len(cols)))).astype(int)

    def projection(cols):
        key = encode(cols)
        m, mg = np.bincount(key, p), np.bincount(key, p*g)
        return mg@np.log(mg/m)

    d = p@(g*np.log(g))
    tests = 0
    for q in (2, 3, 4, 6):
        for r in range(q):
            kept = list(range(r, L, q))
            conditioned = kept+[L]
            blocks = [[(i+j) % L for j in range(1, q)] for i in kept]
            cost = d-projection(conditioned)
            assert -TOL <= cost <= d-projection(kept)+TOL
            root = encode(conditioned)
            ref = np.bincount(root, p)[root]
            prior, previous = ref.copy(), projection(conditioned)
            chain = 0.
            read = conditioned[:]
            for block in blocks:
                key = encode(conditioned+block)
                prior *= np.bincount(key, p)[key]/ref
                read += block
                nxt = projection(read)
                assert nxt >= previous-TOL
                chain += nxt-previous
                previous = nxt
            close(chain, cost)
            close(np.log(prior/p), 0)
            tests += 1
    print("Films", tests, "conditional factorizations and entropy chains")


def exact():
    total = 0
    for d0 in range(3, 21):
        for num in product(range(3), repeat=5):
            v, rsum, prod = Fraction(d0), Fraction(0), Fraction(1)
            short, fee, fixed = v, Fraction(0), Fraction(3, 5)
            for j, n in enumerate(num):
                rate, rem = Fraction(n, 4), Fraction(j, 1000)
                prod *= 1-rate
                rsum += rem
                v = v*(1-rate)+rem
                if rate:
                    short = short*(1-rate)+fixed+rem
                    fee = fee*(1-rate)+fixed
            assert short <= d0*prod + fee + rsum and fee <= 4*fixed
            assert v <= d0*prod + rsum
            total += 1
    # A uniformly margined table with a vanishing diagonal spike. Its
    # information mean diverges but typical information tends to zero.
    for m in range(2, 25):
        k = 2**(m*m)
        p = Fraction(1, m)+Fraction(m-1, m*k)
        lo, hi = math.log(1-1/m), math.log(p*k)
        mi = float(p)*hi+float(1-p)*lo
        assert mi >= m*math.log(2)-2 and p < Fraction(2, m)
    print("Exact", total, "perturbed product bounds and 23 rare-diagonal controls")


if __name__ == "__main__":
    fourier()
    mesh_geometry()
    center_rank()
    short_words()
    check_tables()
    many_reports()
    path_rotation()
    layer_films()
    exact()
    if "--lean" in sys.argv:
        lean()
