#!/usr/bin/env python3
"""NPU finite, algebraic and quadrature checks. No external data or field sampling."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import asinh, comb, exp, factorial, log, pi, prod, sin, sqrt, tanh
from pathlib import Path
import argparse
import os
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
TOL = 3e-10


def close(a, b, tol=TOL):
    np.testing.assert_allclose(*np.broadcast_arrays(a, b), atol=tol, rtol=tol)


def prob(a, axis=None):
    return a/a.sum(axis=axis, keepdims=True)


def marg(a, inds):
    return a.sum(axis=tuple(i for i in range(a.ndim) if i not in inds), keepdims=True)


def info(p, x, y, c=()):
    return np.log(marg(p, c+x+y)*marg(p, c)/(marg(p, c+x)*marg(p, c+y)))


def manifest():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NPU(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 120))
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
    dep = re.findall(r"'Pulse198\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Pulse198\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in dep) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in dep)
    assert "warning:" not in result.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")


def upstream():
    """NPU4–9. Finite C,H,V,B,G and a general exterior, including nonproduct B."""
    rng = np.random.default_rng(198001)
    cross = wall = bayes = jensen = 0
    for x in product(range(3), repeat=4):
        for y in product(range(3), repeat=4):
            w = (1, 2, 5, 9)
            a = sum(t for t, b, c in zip(w, x, y) if b < c)
            b = sum(w[i]*w[j] for i in range(4) for j in range(4) if x[i] < y[j])
            assert a*a <= 2*b
            cross += 1
    for n in (3, 5, 9):
        for _ in range(12):
            d = rng.random((n, n))
            t = d@d.T + np.diag(rng.uniform(.2, 2., n))
            t /= np.linalg.eigvalsh(t)[-1]
            u = np.linalg.matrix_power(t, 7)
            labels = rng.integers(0, n, size=(n, n))
            k = rng.uniform(.02, 1., n)[labels]
            base = u*k
            err = np.linalg.norm(u-t)
            close(np.sum(base**2), np.sum(t*u*k*k)+np.sum(base*k*(u-t)))
            assert np.sum(base**2) <= np.sum(t*u*k*k)+np.linalg.norm(base)*k.max()*err+TOL
            # Two short arcs around the inner bridge connect the original long arc.
            short = prob(t, axis=None)
            ext = t@base@t
            W = np.sum(short*ext)
            nu = short**2
            rho = ext/(W*short)
            close(np.sum(rho**2*nu), np.sum(ext**2)/W**2)
            close(np.sum(rho*nu), 1.)
            for _ in range(3):
                h = rng.random(short.shape)
                assert np.sum(rho*nu*h)*W <= np.linalg.norm(ext)*sqrt(np.sum(nu*h*h))+TOL
                wall += 1
    bits = np.array(list(product((0, 1), repeat=4)))
    for _ in range(35):
        # C=3,H=2,V=2,B and G are four-bit words. H is drawn conditionally on C.
        base = prob(rng.lognormal(0, 2., (3, 1, 2, 16, 1)))
        h = prob(rng.random((3, 2, 1, 1, 1)), 1)
        k = prob(rng.lognormal(0, 1.3, (4, 3, 2, 2)), -1)
        q = prob(rng.lognormal(0, 1.7, (4, 3, 2, 2)), -1)
        full = np.ones((3, 16, 16))
        report = np.ones((3, 2, 16))
        for j in range(4):
            full *= k[j][:, bits[:, j, None], bits[None, :, j]]
            report *= q[j][:, :, bits[:, j]]
        full = full[:, None, None, :, :]
        report = report[:, :, None, None, :]
        p = base*h*full
        close(p.sum(), 1.)
        close(marg(p, (0, 1, 2, 4))/marg(p, (0, 1, 4)),
              marg(p, (0, 2, 4))/marg(p, (0, 4)))
        p0 = marg(p, (0, 1, 4))/marg(p, (0, 1))
        p1 = marg(p, (0, 1, 2, 4))/marg(p, (0, 1, 2))
        p2 = p/marg(p, (0, 1, 2, 3))
        close(p2, full)
        close(np.log(full/report),
              info(p, (2,), (4,), (0, 1))+np.log(p0/report)+np.log(p2/p1))
        close((p*report/p0).sum(), 1.)
        close((p*p1/p2).sum(), 1.)
        bayes += p.size
        weights = prob(rng.random((7, 3)))
        low = rng.random((7, 3))
        # Enumerate the event in the product experiment before averaging the latent.
        rows = np.where(bits[None, None, :, :] != 0,
                        low[:, :, None, None], 1-low[:, :, None, None]).prod(axis=3)
        close((weights*rows[:, :, -1]).sum(), (weights*low**4).sum())
        assert (weights*low).sum()**4 < (weights*low**4).sum()
        jensen += 1
    print("NPU4–9   ", cross, "crossings,", wall, "wall bounds,", bayes, "Bayes cells,", jensen, "fourths")


def geometry():
    """NPU7,10,18,60–63. Enumerate t,x,y,z plaquettes, keeping corner links."""
    faces = mixed = cuts = split_mixed = 0
    for v, width in ((4, 4), (4, 8), (4, 12), (8, 8)):
        half = 5*v
        end = half+width
        periods = (None, None, 3, 3)

        def shift(pt, direction):
            t = list(pt)
            t[direction] += 1
            if periods[direction]:
                t[direction] %= periods[direction]
            return tuple(t)

        def extent(pt):
            return max(abs(pt[0]), abs(pt[1])-half)

        def classify(a, b):
            radius = max(extent(a), extent(b))
            if a[0] == b[0] == 0:
                if min(abs(a[1]), abs(b[1])) <= half:
                    return "G"
                if min(abs(a[1]), abs(b[1])) < end and radius <= width:
                    return "R"
            if extent(a) == extent(b) == width:
                return "B"
            if radius <= width:
                return "I"
            return "O"

        local = [0, 0, 0]
        support = [set(), set()]
        for pt in product(range(-width-1, width+1), range(-end-1, end+1), range(3), range(3)):
            for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                pti, ptj = shift(pt, i), shift(pt, j)
                pts = [pt, pti, shift(pti, j), ptj]
                edges = list(zip(pts, pts[1:]+pts[:1]))
                kind = [classify(*e) for e in edges]
                count = kind.count("R")
                faces += 1
                assert not ("O" in kind and any(s in kind for s in ("G", "R", "I")))
                has_mixed = 0 < count < 4
                if has_mixed:
                    assert sum((a == "R") != (b == "R") for a, b in
                               zip(kind, kind[1:]+kind[:1])) == 2
                    assert "O" not in kind
                    d0 = min(abs(p[1]) for p in pts)-half
                    if d0 <= width/2:
                        assert max(extent(p) for p in pts) <= width/2+1
                    else:
                        assert min(abs(p[1]) for p in pts)-half >= width/2-1
                    local[0] += 1
                    mixed += 1
                if count == 4:
                    continue
                if not (min(extent(p) for p in pts) <= 3*width//4
                        and max(extent(p) for p in pts) > width//4):
                    continue
                crossed = 0
                for c, radius in enumerate((width//4, 3*width//4)):
                    levels = [max(extent(a), extent(b)) <= radius for a, b in edges]
                    live = [ii for ii, k in enumerate(kind) if k != "R"]
                    if not (any(levels[ii] for ii in live) and not all(levels[ii] for ii in live)):
                        continue
                    crossed += 1
                    assert sum(levels) == 1
                    inside = levels.index(True)
                    assert inside in live
                    if has_mixed:
                        assert (i, j) == (0, 1) and count == 1
                        assert (inside-kind.index("R")) % 4 in (1, 3)
                        split_mixed += 1
                    local[c+1] += 1
                    for ii in live:
                        support[c].update(edges[ii])
                    cuts += 1
                assert crossed <= 1
        assert min(local) > 0
        # L-infinity radii alone already certify a separation of width/2 minus one link.
        assert min(map(extent, support[1]))-max(map(extent, support[0])) >= width//2-1
        assert not support[0] & support[1]
    print("Geometry ", faces, "plaquettes,", mixed, "residual crossings,", cuts,
          "shell crossings including", split_mixed, "source terms")


def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def conj(x):
    return x*np.array((1., -1., -1., -1.))


def mul(x, y):
    top = x[..., 0]*y[..., 0]-(x[..., 1:]*y[..., 1:]).sum(axis=-1)
    bottom = x[..., :1]*y[..., 1:]+y[..., :1]*x[..., 1:]+np.cross(x[..., 1:], y[..., 1:])
    return np.concatenate((top[..., None], bottom), axis=-1)


def dot(a, b):
    return (a*b).sum(axis=-1)


def gaussians():
    """NPU10–18, 61. All logarithmic Gaussian identities checked at honest quaternions."""
    rng = np.random.default_rng(198002)
    N = 1024
    w = unit(rng.normal(size=(N, 4, 4)))
    gauges = unit(rng.normal(size=w.shape))
    rotated = mul(mul(gauges, w), conj(np.roll(gauges, -1, axis=1)))

    def path(a):
        ret = a[:, 0]
        for i in range(1, a.shape[1]):
            ret = mul(ret, a[:, i])
        return ret

    close(path(rotated)[:, 0], path(w)[:, 0])
    assert np.linalg.norm(mul(w[:, 0], w[:, 1])-mul(w[:, 1], w[:, 0])) > 1
    tests = 0
    for j in (1, 2, 3):
        u, v = path(w[:, :j]), conj(path(w[:, j:]))
        close(dot(u, v), path(w)[:, 0])
        for beta, s in ((.4, .02), (1., 1.), (3., .18), (20., .5)):
            n = rng.normal(size=u.shape)
            z = u+s*v+sqrt(s/beta)*n
            cost = beta*(1-dot(u, v))
            close(cost, beta*dot(u-v, u-v)/2)
            lhs = beta*dot(u, v)-beta*dot(z-u-s*v, z-u-s*v)/(2*s)
            rhs = -beta*(dot(z, z)+1+s*s)/(2*s)+beta*dot(z, u)/s+beta*dot(z, v)
            close(lhs, rhs)
            ref = z-(1+s)*u
            close(beta/(2*s)*dot(ref, ref)-dot(n, n)/2,
                  s*cost+sqrt(beta*s)*dot(v-u, n))
            zr = mul(mul(gauges[:, 0], z), conj(gauges[:, j]))
            close(dot(zr, path(rotated[:, :j])), dot(z, u))
            close(dot(zr, conj(path(rotated[:, j:]))), dot(z, v))
            # Put z back as the missing quaternion path and cut a different link.
            if j == 1:
                row = w.copy()
                row[:, 0] = unit(z)
                inside = row[:, -1]
                other = conj(path(row[:, :-1]))
                a = beta*np.linalg.norm(z, axis=1)
                close(a*dot(inside, other), beta*dot(z, v))
                l = rng.normal(size=z.shape)
                r = np.sqrt(a)[:, None]
                ls = l-r*(inside+other)
                close(a*dot(inside, other)-dot(ls, ls)/2,
                      -dot(l, l)/2-a+np.sqrt(a)*(dot(l, inside)+dot(l, other)))
            if s < 1.:
                extra = sqrt(beta*(1-s))*v+rng.normal(size=v.shape)
                znew = z+sqrt((1-s)/beta)*extra
                close(beta*dot(znew, v), beta*dot(z, v)+sqrt(beta*(1-s))*dot(v, extra))
            tests += N
    for u in (6, 12, 24):
        n, reps = u*u, 6*u
        for beta in (2., 6., 36.):
            a = sqrt(1-1/beta)
            for r, g in product((-1, 1), repeat=2):
                sig = np.array([a, 0., r/sqrt(beta), 0.])
                tau = np.array([a, g/sqrt(beta), 0., 0.])
                close(beta*(1-dot(sig, tau)), 1.)
                close((sig[1]+tau[1])*sqrt(beta), g)
            assert n*exp(-reps/2) < exp(-u)
    print("NPU10–25 ", tests, "quaternion identities, gauge rotations and pin/refinement costs")



def posterior_gates():
    """NPU12,15,61–65 on exact latent sign sums, evaluated at real channel values."""
    rng = np.random.default_rng(198003)
    sig = np.asarray(list(product((-1., 1.), repeat=2)))[:, None, None, None, :]
    post_count = chain_count = 0
    for _ in range(120):
        beta = rng.uniform(.4, 3.)
        s = rng.uniform(.08, .75)
        sigma = np.array([s, s])
        # D'=(G,B,V), with V hidden. R has two interacting signs.
        a = rng.uniform(.2, 2., (4, 1, 1, 1))
        b = rng.uniform(.2, 2., (1, 3, 4, 5))
        tau = np.empty((1, 3, 4, 5, 2))
        tau[..., 0] = rng.choice([-1., 1.], size=(1, 3, 1, 5))
        tau[..., 1] = rng.choice([-1., 1.], size=(1, 1, 4, 5))
        raw = prob(a*b*np.exp(beta*dot(sig, tau)))
        z = rng.normal(size=2)

        def given(zz, power):
            noise = np.exp(-(beta*(zz-sig-power*tau)**2/(2*power)).sum(axis=-1))
            post = prob(raw*noise)
            # Directly remove R, retaining only the sources on D'.
            ref = prob(b*np.exp(beta*dot(zz, tau)))
            close(marg(post, (1, 2, 3)), ref)
            close(post, ref*marg(post, (0,)))
            return post

        p = given(z, sigma)
        log_gain = np.log(p/raw)
        def inc(c):
            return np.log(marg(p, c)/marg(raw, c))

        l = info(raw, (1,), (2,), (0,))-info(p, (1,), (2,))
        r = inc((0, 1))-inc((0,))-inc((0, 1, 2))+inc((0, 2))
        close(l, r)
        close(log_gain, inc((0, 1, 2, 3)))
        before = p
        dif = np.zeros((1, 3, 4, 1))
        for j in range(2):
            val = rng.normal()
            f = sqrt(beta*(1-s))*tau[..., j]
            joint = before*np.exp(-.5*(val-f)**2)
            after = prob(joint)
            z[j] += sqrt((1-s)/beta)*val
            sigma[j] = 1.
            new = given(z, sigma)
            close(marg(new, (1, 2, 3)), marg(after, (1, 2, 3)))
            # The latent R posterior itself need not agree.
            def change(c):
                return np.log(marg(joint, c)/marg(before, c))
            witness = 2-j
            public = 1+j
            loss = change((witness,))-change(())
            refund = change((1, 2))-change((public,))
            dif += loss-refund
            close(info(before, (1,), (2,))-info(new, (1,), (2,)), loss-refund)
            before = new
            post_count += p.size
        close(info(p, (1,), (2,))-info(before, (1,), (2,)), dif)

        # Finite G-X-Y-B with an extra wall W hidden beyond Y.
        d0 = rng.lognormal(size=(3, 4, 1, 1, 1))
        d1 = rng.lognormal(size=(1, 4, 3, 1, 1))
        d2 = rng.lognormal(size=(1, 1, 3, 2, 4))
        for weight in (np.ones(4), rng.lognormal(size=4)):
            p5 = prob(d0*d1*d2*weight)
            base = (d0*d1).sum(axis=0, keepdims=True)
            close(marg(p5, (1, 2, 4))/marg(p5, (2, 4)), prob(base, 1))
            close(info(p5, (1,), (2,))-info(p5, (0,), (3,)),
                  info(p5, (1,), (2,), (0,))+info(p5, (0,), (2,), (3,)))
            chain_count += p5.size
    print("NPU15,62 ", post_count, "Gaussian posterior cells,", chain_count, "two-cut cells")


def spectral():
    """NPU26–36,39–41. Retain one and the same reweighted ordinary wall measure."""
    rng = np.random.default_rng(198004)
    count = norms = trimmed = 0
    for rep in range(60):
        W0, nz, ny, nx = 8, 3, 9, 12
        nu = rng.lognormal(1., .9, W0)
        rho = rng.lognormal(0., 2., W0)
        rho /= rho@nu
        W = 1./sqrt(nu@(rho*rho))
        M = W**2/4
        f = np.minimum(1., 2*M*rho)
        assert f@nu >= M-TOL
        f *= M/(f@nu)
        close(f@nu, M)
        assert (f/M <= 2*rho+TOL).all() and f.max() <= 1.+TOL
        assert (f@nu)**2 <= (nu@f**2)*nu.sum()+TOL
        zyw = prob(rng.lognormal(0., 1., (W0, nz, ny)), (1, 2))
        omega = np.einsum("w,wzy->zy", f*nu, zyw)
        omega0 = np.einsum("w,wzy->zy", nu, zyw)
        k = prob(rng.lognormal(0., 2., (nz, ny, nx)), axis=2)
        if rep % 2:
            k = .15*k+.85*np.eye(ny, nx)[None, :, :]
        n = omega.sum(axis=1)
        A = (omega[:, :, None]*k)**.5
        B = (omega0[:, :, None]*k)**.5
        p0 = (A**2).sum(axis=1)/n[:, None]
        close(n.sum(), M)
        close(p0.sum(axis=1), 1.)
        close(A, (omega/omega0)[:, :, None]**.5*B)
        close((A*A).sum(), M)
        raw = np.linalg.svd(B, compute_uv=False)**2
        s = np.linalg.svd(A, compute_uv=False)**2
        assert (s <= raw+TOL).all()
        for b in (1., 2., 3., 7., 15., 25., 55.):
            good = k >= b*p0[:, None, :]
            T = A*good
            cost = 1.-np.sum(T*T)/M
            assert ((omega[:, :, None]*good).sum(axis=1) <= n[:, None]/b+TOL).all()
            op = np.linalg.svd(T, compute_uv=False)[:, 0]**2
            assert (op <= n/b+TOL).all()
            for r in (1, 2, 4, 8):
                lhs = s[:, :r].sum()/M
                assert lhs <= (sqrt(max(cost, 0.))+sqrt(r/b))**2+TOL
                assert raw[:, r:].sum()+TOL >= M*(1.-lhs)
                # NPU39 for the maximizing row-dependent projection.
                _, _, vt = np.linalg.svd(A, full_matrices=False)
                top = np.einsum("zyx,zrx->zyr", np.sqrt(k), vt[:, :r, :])
                h = np.einsum("wzy,zy->w", zyw, (top**2).sum(axis=2))
                close(h@(nu*f)/M, lhs)
                norms += 1
            for report in (p0, prob(rng.random((nz, nx)), 1)):
                for budget in (1., sqrt(b), b):
                    cap = budget*omega[:, :, None]*report[:, None, :]
                    row = np.minimum(A*A, cap).sum(axis=(1, 2))
                    common = (T*np.sqrt(cap)).sum(axis=(1, 2))
                    assert (row <= n-(T*T).sum(axis=(1, 2))+common+TOL).all()
                    assert (common <= sqrt(budget/b)*n+TOL).all()
                    overlap = np.minimum(k, budget*report[:, None, :]).sum(axis=2)
                    hw = np.einsum("wzy,zy->w", zyw, overlap)
                    close(row.sum(), f@(nu*hw))
                    assert row.sum()/M <= cost+sqrt(budget/b)+TOL
                    if report is p0 and b == budget:
                        assert cost <= row.sum()/M+TOL
                    count += 1
        # A signed perturbation of the ordinary outer amplitude, with the bridge held fixed.
        outer = nu**.5
        diff = rng.normal(0., .02, W0)
        rep_amp = rng.choice((-1., 1.), W0)*(outer+diff)
        err = np.linalg.norm(abs(rep_amp)-outer)
        assert f@abs(rep_amp**2-nu) <= 2*sqrt(M)*err+err**2+TOL
        trimmed += 1
    print("Spectral ", count, "overlaps,", norms, "heads,", trimmed, "wall perturbations")


def linear_intersections(lines, lo, hi):
    ans = {lo, hi}
    for (a, b), (c, d) in product(lines, repeat=2):
        if a != c:
            t = (d-b)/(a-c)
            if lo <= t <= hi:
                ans.add(t)
    return ans


def trimmed_game():
    """NPU37. Exact two-wall minimax with noninteger fractional budgets."""
    pairs = 0
    for k in range(1, 16):
        mass = [Q(1+k % 5), Q(2+k % 4)]
        rows = [Q(1+(7*k+3*j) % 16, 17) for j in range(4)]
        inputs = [[Q(1+(k+2*w+3*j) % 5) for j in range(4)] for w in range(2)]
        inputs = [[a/sum(law) for a in law] for law in inputs]
        for M in (Q(1, 3), (mass[0]+mass[1])*Q(3, 5), sum(mass)-Q(1, 4)):
            lo, hi = max(0, M-mass[1]), min(mass[0], M)
            for b in (Q(1), Q(6, 5), Q(5, 3), Q(9, 4)):
                def payoff(w, q):
                    return sum(a*(min(p, b*q)+min(1-p, b*(1-q)))
                               for a, p in zip(inputs[w], rows))

                # The maximizing output can be chosen at a piecewise-linear break.
                knots = sorted({Q(0), Q(1), *(p/b for p in rows), *(1-(1-p)/b for p in rows)})
                bank = [(payoff(0, q)-payoff(1, q), M*payoff(1, q)) for q in knots]
                primal = min(max(a*t+d for a, d in bank) for t in linear_intersections(bank, lo, hi))
                dual = Q(0)
                for l, r in zip(knots, knots[1:]):
                    # On an interval, bottom selection is the minimum of two lines.
                    lines = []
                    for t in (lo, hi):
                        yy = [t*payoff(0, q)+(M-t)*payoff(1, q) for q in (l, r)]
                        slope = (yy[1]-yy[0])/(r-l)
                        lines.append((slope, yy[0]-slope*l))
                    for q in linear_intersections(lines, l, r):
                        h = (payoff(0, q), payoff(1, q))
                        bottom = min(a*q+c for a, c in lines)
                        clipped = max(M*s-sum(u*max(s-v, 0) for u, v in zip(mass, h)) for s in h)
                        assert bottom == clipped
                        dual = max(dual, clipped)
                assert primal == dual
                pairs += 1
    print("NPU37    ", pairs, "exact minimax and fractional quantile games")


def hard_threshold():
    """NPU38. Build the output by filling marginal levels and compare to the dual."""
    rng = np.random.default_rng(198005)
    count = 0
    for n in (2, 3, 5, 9):
        for _ in range(20):
            k = prob(rng.integers(1, 6, size=(n, n+1)).astype(float), 1)
            w = prob(rng.integers(1, 5, size=n).astype(float))
            blocks = []
            for x in range(k.shape[1]):
                last = 0.
                for a in sorted(set(k[:, x])):
                    blocks.append((w[k[:, x] >= a].sum(), a-last, x))
                    last = a
            close(sum(s*l for s, l, _ in blocks), 1.)
            for b in (1., 1.1, 1.3, 1.5, 2., 3., 7.):
                remain = b
                q = np.zeros(k.shape[1])
                for _, length, x in sorted(blocks, reverse=True):
                    t = min(remain, length)
                    remain -= t
                    q[x] += t
                q[0] += remain
                close(q.sum(), b)
                val = np.sum(w[:, None]*np.minimum(k, q))
                dual = min(b*u+sum(max(0., s-u)*l for s, l, _ in blocks)
                           for u in [0., 1., *(s for s, _, _ in blocks)])
                close(val, dual)
                count += 1
    print("NPU38    ", count, "input-weighted cap thresholds")



def strict_heads():
    """NPU42–43. Explicit incidence matrices, no random graph asymptotics."""
    count = 0
    for n in (3, 7, 15):
        for eta in (.1, .25, .7):
            k = np.column_stack((np.full(n, 1-eta), eta*np.eye(n)))
            for b in (1., 1.2, 2., 3.):
                out = np.array([1-eta]+[(b-1+eta)/n]*n)
                val = np.minimum(k, out).sum()/n
                close(val, 1-max(0., eta-(b-1+eta)/n))
                grid = np.linspace(0., b, 500)
                assert np.max(np.minimum(1-eta, grid)+np.minimum(eta, (b-grid)/n)) <= val+TOL
                count += 1
    designs = 0
    for p, d in ((2, 2), (2, 4), (2, 6), (3, 2), (3, 3), (3, 4), (5, 2), (5, 3), (7, 2)):
        words = np.array(list(product(range(p), repeat=d)), dtype=int)
        normals = [w for w in words if any(w) and next(j for j in w if j) == 1]
        values = (np.array(normals)@words.T) % p
        mat = np.vstack([values == b for b in range(p)])
        n = p**d
        assert mat.shape == (p*(n-1)//(p-1), n)
        close(mat.sum(axis=1), n/p)
        for e in (0., 1./p**2):
            rows = ((1-e)*p*mat+e)/n
            close(rows.mean(axis=0), 1./n)
            close(np.minimum(rows, p/n).sum(axis=1), 1.)
            a = np.sqrt(rows/len(rows))
            top = ((sqrt(p*(1-e)+e)+(p-1)*sqrt(e))/p)**2
            close(np.linalg.eigvalsh(a.T@a), np.array([(1-top)/(n-1)]*(n-1)+[top]))
            designs += 1
    print("NPU42–43 ", count, "erasure checks,", designs, "affine incidence spectra")


def renyi_rows():
    """NPU44–47,65. Exact finite sums at both sides of exponent one."""
    rng = np.random.default_rng(198006)
    count = 0
    for _ in range(35):
        p = prob(rng.lognormal(0., 1.2, 23))
        reps = prob(rng.lognormal(0., 1.7, (6, 23)), 1)
        q = reps.mean(axis=0)
        assert np.all(np.log(p/reps) >= np.log(p/q)-log(len(reps))-TOL)
        for a in (.55, .85, .98, 1.05, 1.25):
            moment = (p**a*reps**(1-a)).sum(axis=1)
            d = np.log(moment)/(a-1)
            assert min(d) > -TOL
            for level in (.2, 1., 2., 4.):
                z = np.log(p/reps)
                if a < 1:
                    bad = (p*(z < level)).sum(axis=1)
                    joint = p[(z < level).any(axis=0)].sum()
                    assert (moment <= exp(-(1-a)*level)+joint**a+TOL).all()
                    assert (bad <= np.exp((1-a)*(level-d))+TOL).all()
                else:
                    hit = (p*(z > level)).sum(axis=1)
                    assert (hit <= np.exp((a-1)*(d-level))+TOL).all()
                count += len(reps)
    print("Rényi    ", count, "row bounds and moment tests")


def response():
    """NPU48–54,64. Gaussian quadrature over the auxiliary time, x and outer path."""
    rng = np.random.default_rng(198007)
    gh, wh = np.polynomial.hermite.hermgauss(56)
    gh *= sqrt(2.)
    wh /= sqrt(pi)
    tt, wt = np.polynomial.legendre.leggauss(18)
    tt = (tt+1)/2
    wt /= 2
    ss = tt[:, None, None]
    xx = np.sqrt(ss)*gh[None, :, None]
    count = stages = 0
    err = cross_err = 0.
    for _ in range(24):
        # Distinct hidden states may emit identical output means.
        f = rng.uniform(-.83, .83, 7)
        f[1] = f[0]
        h = rng.uniform(-1., 1., (len(f), 2))
        prior = prob(rng.random(len(f))+.05)
        y, ref = rng.uniform(-.85, .85, (2, 2))
        raw = np.exp(xx*f-ss*f*f/2)*prior
        base = np.exp(gh[:, None]*f-f*f/2)
        mix, row, score, response_end = [], [], [], []
        for arg in (y, ref):
            a = prob(prior*np.exp(h@arg))
            mix.append(a)
            row.append(base@a)
            t = np.exp(xx*f-ss*f*f/2)*a
            response_end.append(t.sum(axis=-1))
            score.append((prob(t, -1)*f).sum(axis=-1))
            close(wh@row[-1], 1.)
        shift = h@(y-ref)
        path_response = []
        for u in tt:
            post = prob(raw*np.exp(h@ref+u*shift), -1)
            cov = ((f*shift*post).sum(axis=-1)
                   -(f*post).sum(axis=-1)*(shift*post).sum(axis=-1))
            path_response.append(cov)
        integrated = np.einsum("u,ust->st", wt, path_response)
        by_cauchy = np.einsum("u,ust->st", wt, np.square(path_response))
        close(integrated, score[0]-score[1], 5e-11)
        cross_err = max(cross_err, abs(integrated-score[0]+score[1]).max())
        assert (integrated**2 <= by_cauchy+TOL).all()
        for a in (.55, .87, .97, 1.08, 1.24):
            direct = log(wh@(row[0]**a*row[1]**(1-a)))/(a-1)
            zeta = prob(wh*response_end[0]**a*response_end[1]**(1-a), 1)
            via_int = a/2*wt@(zeta*(score[0]-score[1])**2).sum(axis=1)
            upper = a/2*wt@(zeta*by_cauchy).sum(axis=1)
            close(direct, via_int, 2e-8)
            err = max(err, abs(direct-via_int))
            assert direct <= upper+2e-8
            # Independent and monotone couplings test both signs of the exponential.
            ix = f.argsort()
            fi = f[ix]
            u, v = [m[ix] for m in mix]
            uend, vend = np.cumsum(u), np.cumsum(v)
            nested = np.maximum(0., np.minimum(uend[:, None], vend)
                                -np.maximum((uend-u)[:, None], vend-v))
            dist = (fi[:, None]-fi)**2
            for joint in (np.outer(u, v), nested):
                close(joint.sum(axis=1), u)
                close(joint.sum(axis=0), v)
                bound = log(np.sum(joint*np.exp(a*(a-1)*dist/2)))/(a-1)
                assert direct <= bound+2e-8
                if a < 1:
                    assert bound <= a/2*np.sum(joint*dist)+TOL
                stages += 1
            count += 1
    print("NPU49–54 ", count, "triple quadratures,", stages, "couplings, max errors",
          f"{err:.3g}", f"{cross_err:.3g}")


def group_table(kind):
    if kind == "S3":
        elts = list(permutations(range(3)))

        def law(x, y):
            return tuple(x[y[j]] for j in range(3))
    elif kind == "D4":
        elts = list(product(range(4), range(2)))

        def law(x, y):
            return ((x[0]+(-1)**x[1]*y[0]) % 4, (x[1]+y[1]) % 2)
    else:
        elts = [0, 1]

        def law(x, y):
            return x ^ y
    tab = [[elts.index(law(x, y)) for y in elts] for x in elts]
    inv = [t.index(0) for t in tab]
    return tab, inv


def group_disk():
    """NPU67–68. Exact disk integrals by enumerating interior vertical links."""
    half_cells = tests = boundary = 0
    for kind in ("C2", "S3", "D4"):
        table, inv = group_table(kind)
        q = len(table)
        group = range(q)
        triples = list(product(group, repeat=3))
        if kind != "C2":
            assert any(table[a][b] != table[b][a] for a, b in product(group, repeat=2))

        def mult(*a):
            x = 0
            for y in a:
                x = table[x][y]
            return x

        for num, den in ((2, 3), (5, 7), (10, 11)):
            r = Q(num, den)**3
            w = [den-num+q*num]+[den-num]*(q-1)
            for key in range(8):
                disk = []
                for side in range(2):
                    # Each vertical edge is oriented outwards from the middle line.
                    u = triples[(key*7+side*13+3) % len(triples)]
                    a, b = (key+side) % q, (2*key+3*side+1) % q
                    target = mult(a, *u, inv[b])
                    half = {}
                    # Integrate the three plaquette weights without convolution formulas.
                    factors = [[[[w[mult(t, y, inv[u[k]], inv[x])] for y in group]
                                 for x in group] for t in group] for k in range(3)]
                    for m in triples:
                        total = sum(factors[0][m[0]][a][i]*factors[1][m[1]][i][j]
                                    *factors[2][m[2]][j][b] for i, j in product(group, repeat=2))
                        got = Q(total, q*q*den**3)
                        expected = 1-r+q*r*int(mult(*m) == target)
                        assert got == expected
                        half[m] = got
                        half_cells += 1
                    disk.append((target, half))
                top, down = disk
                allg = [Q(0)]*q
                allr = []
                for left, right in product(group, repeat=2):
                    wants = [mult(inv[left], t, inv[right]) for t in (top[0], down[0])]
                    values = [top[1][left, g, right]*down[1][left, g, right] for g in group]
                    norm = sum(values)/q
                    assert norm == 1-r*r+q*r*r*int(wants[0] == wants[1])
                    for g in group:
                        actual = values[g]/norm
                        target = prod(1-r+q*r*int(g == a) for a in wants)/norm
                        assert actual == target and 0 < actual <= q
                        if g == wants[0] == wants[1]:
                            assert actual >= q*r*r
                        allg[g] += actual
                        tests += 1
                    allr.append(norm)
                # Delete R, then separately leave just one residual link free.
                assert all(a == q*q for a in allg)
                assert len(set(allr)) == 1
                for g, left in product(group, repeat=2):
                    vals = [top[1][left, g, j]*down[1][left, g, j] for j in group]
                    assert sum(vals) == q*allr[0]
                boundary += 1
    print("Disks    ", half_cells, "half integrals,", tests, "conditional rows,", boundary, "boundary pairs")


def finite_heat():
    """NPU69–71. Physical class channels and positive flip paths."""
    rng = np.random.default_rng(198008)
    # Enumerate conjugacy classes for manageable symmetric groups.
    count = flips = 0
    for d in range(3, 8):
        classes = {}
        for word in permutations(range(d)):
            seen, sizes = set(), []
            for i in range(d):
                if i in seen:
                    continue
                a = 0
                while i not in seen:
                    seen.add(i)
                    a += 1
                    i = word[i]
                sizes.append(a)
            key = tuple(sorted(sizes))
            classes[key] = classes.get(key, 0)+1
        n = len(classes)
        rot = 2*n-3
        q = np.array(list(classes.values()), dtype=float)/factorial(d)
        qp = np.array([1]+[2]*((rot-1)//2)+[rot], dtype=float)/(2*rot)
        assert 4*rot == 8*n-12
        close(q.sum(), 1.)
        close(qp.sum(), 1.)
        # In the counting orthonormal frames the vacuum columns are sqrt(q).
        x, y = np.sqrt(q), np.sqrt(qp)
        v = x-y
        u = np.eye(n)-2*np.outer(v, v)/(v@v) if v@v > TOL else np.eye(n)
        close(u@x, y)
        close(u.T@u, np.eye(n))
        s, omega = exp(-1/n**3), exp(-2/sqrt(n))
        c = np.array([[0., 1.], [1., 0.]])
        for share in (1/8, 1/4, 1/2, 1., 2., 3.):
            kernels = []
            swap = (np.eye(2)+c)/2+omega**share*(np.eye(2)-c)/2
            for base in (x, y):
                p = np.outer(base, base)
                k = np.kron(p+s**share*(np.eye(n)-p), swap)
                kernels.append(k)
                close(np.trace(k), (1+(n-1)*s**share)*(1+omega**share))
                close(np.trace(k@np.kron(np.eye(n), c)), (1+(n-1)*s**share)*(1-omega**share))
                assert np.linalg.eigvalsh(k)[0] > 0
            uu = np.kron(u, np.eye(2))
            close(uu@kernels[0]@uu.T, kernels[1])
            count += 1
        for T in (4, 8, 12):
            p = (1-omega**(1/T))/2
            weights = np.zeros(T+1)
            for seq in product((0, 1), repeat=T):
                k = sum(seq)
                weights[k] += p**k*(1-p)**(T-k)
                flips += 1
            close(weights[1], T*p*(1-p)**(T-1))
            close(weights[1::2].sum(), (1-omega)/2)
            assert weights[3::2].sum() <= comb(T, 3)*p**3+TOL
        # The formulas above do not depend on the raw state-space dimension.
        for _ in range(2):
            z = rng.normal(size=n)
            close(np.linalg.norm(u@z), np.linalg.norm(z))
    print("Heat     ", count, "intertwiners,", flips, "binary paths")


def controls():
    for c in (1, 3):
        a, b = [1/tanh(j*pi/32) for j in (1, 3)]
        assert (4*a*b/(a+b)**2)**c < 1.
    close(1./3**3/(1./2**3)**2, 64/27)
    assert 4*pi < 32
    close(2-40/20, 0.)
    for n in (32, 64, 128, 256, 512):
        assert 4*sin(pi/n)**2 < 1/log(n)
        assert 0 < tanh(1.)**min(n, 140) < 1.
        for nx in (n, n*n):
            energy = 2*n*asinh(sin(pi/nx))
            if nx == n:
                assert abs(energy-2*pi) < 24/n**2
            else:
                assert 0 < energy < 2*pi/n
            # NC42. The zero mode carries weight two, the other modes have period four.
            terms = [(2, 1, 0, 1)[k % 4]/(sin(pi/nx)**2+sin(pi*k/n)**2) for k in range(n)]
            ratio = terms[0]/sum(terms)
            if nx == n:
                assert ratio <= 2./3+TOL
            else:
                assert 0 <= 1-ratio < 9/n**2
    for p, q, a, b in product(range(1, 5), repeat=4):
        assert (p*a+q*b)*(p*a**3+q*b**3)-(p*a*a+q*b*b)**2 == p*q*a*b*(a-b)**2
    for t, v, w in product((0., .5, 1.5), repeat=3):
        a, b = 2*exp(-v*t), 3*exp(-w*t)
        close((a+b)*(a*v*v+b*w*w)-(a*v+b*w)**2, a*b*(v-w)**2)
    print("Controls  U(1), Maxwell limits, conformal pairs, critical geometry and UV")


def double_response():
    """NPU72–90. Two independent Gaussian channels, also with an unknown compact drive."""
    rng = np.random.default_rng(198009)
    gx, gw = np.polynomial.hermite.hermgauss(44)
    gx *= sqrt(2.)
    gw /= sqrt(pi)
    ts, tw = np.polynomial.legendre.leggauss(13)
    ts = (ts+1)/2
    tw /= 2
    err = ce = dual_err = 0.
    totals = compact = 0

    def powers(f, s, x):
        return np.exp(np.sqrt(s)*x*f-s*f*f/2)

    def channel(f, j, w, alt):
        # At the two endpoints use the joint density relative to product normals.
        u = powers(f, 1., gx[:, None])
        v = powers(j, 1., gx[:, None])
        joint = (u*w)@v.T
        marginal = np.outer(u@w, v@w)
        close(gw@joint@gw, 1.)
        exact = gw@(joint*np.log(joint/marginal))@gw
        if alt:
            s, t = 2*ts-ts**2, ts**2
            ws, wt = tw*(2-2*ts), tw*2*ts
        else:
            s, t = ts, ts
            ws, wt = tw, tw
        # Integrate both heat coordinates and both posterior readouts independently.
        c1, c2 = np.outer(ws, gw).ravel(), np.outer(wt, gw).ravel()
        u = powers(f, s[:, None, None], gx[None, :, None]).reshape(-1, len(f))
        v = powers(j, t[:, None, None], gx[None, :, None]).reshape(-1, len(j))
        h = (u*w)@v.T
        a = (u*(w*f))@v.T
        b = (u*(w*j))@v.T
        ab = (u*(w*f*j))@v.T
        cov = (ab-a*b/h)/h
        cost = .5*c1@(h*cov**2)@c2
        close(cost, exact, 1e-8)
        return exact, abs(cost-exact)

    for rep in range(10):
        f = rng.uniform(-.8, .8, 6)
        outer = rng.uniform(.24, .55)
        h = outer*np.array([1., 1., -1., 1., -1., -1.])
        d = np.array([-outer, outer])
        base = prob(rng.uniform(.1, 2., len(f)))
        prior = prob(rng.uniform(.2, 1., len(d)))
        cond = prob(base*np.exp(np.outer(d, h)), 1)
        obs = powers(f, 1., gx[:, None])
        k = cond@obs.T
        V = np.zeros(2)
        for i in range(2):
            loc, de = channel(f, h, cond[i], rep % 2)
            shifted, de2 = channel(f, h+d[i], cond[i], 1-rep % 2)
            close(loc, shifted, 1e-8)
            V[i] = loc
            err = max(err, de, de2)
            compact += 1
            # Conditioning on y drops d exactly due to the constant |H|^2.
            for y in (-1.8, -.4, .1, .75, 1.3):
                given = prob(cond[i]*np.exp(-.5*(y-h-d[i])**2))
                direct = prob(base*np.exp(y*h))
                close(given, direct)
        weights = (prior[:, None]*cond).ravel()
        full, de = channel(np.tile(f, 2), (h+d[:, None]).ravel(), weights, rep % 2)
        err = max(err, de)
        # Information of the exposed outer drive and the internal Gaussian response.
        div = (k*np.log(k/(prior@k)))@gw
        split = prior@(V+div)
        close(full, split, 1e-8)
        ce = max(ce, abs(full-split))

        def divergence(t):
            bar = (1-t)*k[0]+t*k[1]
            return V+(k*np.log(k/bar))@gw

        # For a two-point compact drive the sign of the directional derivative is explicit.
        lo, hi = 0., 1.
        for _ in range(64):
            mid = (lo+hi)/2
            val = divergence(mid)
            if val[1] > val[0]:
                lo = mid
            else:
                hi = mid
        optimum = (lo+hi)/2
        costs = divergence(optimum)
        achieved = np.array([1-optimum, optimum])@costs
        close(achieved, costs.max(), 1e-8)
        dual_err = max(dual_err, abs(achieved-costs.max()))
        for p in np.linspace(0., 1., 33):
            pay = divergence(p)
            assert np.array([1-p, p])@pay <= achieved+TOL
            assert pay.max() >= achieved-TOL
        totals += 1
    print("NPU76–90 ", totals, "joint and", compact, "compact-drive checks, max errors",
          f"{err:.3g}", f"{ce:.3g}", f"{dual_err:.3g}")


def plaque_energy(u, i, j, periodic):
    """Unit-quaternion face gap, open or periodic axes as specified."""
    a = u[..., i, :]
    b = u[..., j, :]
    diff = mul(a, np.roll(b, -1, axis=i))-mul(b, np.roll(a, -1, axis=j))
    cost = dot(diff, diff)
    for r in (i, j):
        if not periodic[r]:
            cut = [slice(None)]*3
            cut[r] = -1
            cost[tuple(cut)] = 0.
    return cost


def local_frame(u):
    """NPU94. Lowest xy-layer, then the y- and z-trees of the open box."""
    nx, ny, nz = u.shape[:3]
    oc = (False,)*3
    xy, xz, yz = [plaque_energy(u, i, j, oc) for i, j in ((0, 1), (0, 2), (1, 2))]
    z0 = xy.sum(axis=(0, 1)).argmin()
    assert nz*xy[:, :, z0].sum() <= xy.sum()+TOL
    g = np.zeros(u.shape[:3]+(4,))
    g[0, 0, z0, 0] = 1.
    for i in range(nx-1):
        g[i+1, 0, z0] = mul(g[i, 0, z0], u[i, 0, z0, 0])
    for j in range(ny-1):
        g[:, j+1, z0] = mul(g[:, j, z0], u[:, j, z0, 1])
    for k in range(z0, nz-1):
        g[:, :, k+1] = mul(g[:, :, k], u[:, :, k, 2])
    for k in range(z0, 0, -1):
        g[:, :, k-1] = mul(g[:, :, k], conj(u[:, :, k-1, 2]))
    close(dot(g, g), 1.)
    costs = []
    for axis in range(3):
        diff = mul(g, u[..., axis, :])-np.roll(g, -1, axis=axis)
        cut = [slice(None)]*3
        cut[axis] = slice(None, -1)
        diff = diff[tuple(cut)]
        costs.append((diff**2).sum())
    close(costs[2], 0.)
    assert costs[0] <= 2*nz**2*xz.sum()+2*ny**2*xy.sum()+TOL
    assert costs[1] <= nz**2*yz.sum()+TOL
    assert xy.sum()+xz.sum()+yz.sum() <= 16*sum(costs)+TOL
    return g


def gauge_patches():
    """Patch estimates in three dimensions, including the two wrapped tangential axes."""
    rng = np.random.default_rng(198010)
    boxes = edges = 0
    for k in (2, 3):
        n = 5*k
        periodic = (False, True, True)
        for mode in (0, 1, 2):
            u = rng.standard_normal((n, n, n, 3, 4))
            if mode == 1:
                u[..., 0] += 9.
            u = unit(u)
            if mode == 2:
                # Pure gauges make the tree estimate exact even at large individual rotations.
                h = unit(rng.standard_normal((n, n, n, 4)))
                for direction in range(3):
                    u[..., direction, :] = mul(conj(h), np.roll(h, -1, axis=direction))
            E = sum(plaque_energy(u, i, j, periodic).sum() for i, j in ((0, 1), (0, 2), (1, 2)))
            ans = np.zeros((n, n, n, 4))
            local_sum = np.zeros((n, n, n, 3))
            used = np.zeros((n, n, n), dtype=int)
            hat_sum = np.zeros((n, n, n))
            for core in product(range(0, n, k), repeat=3):
                indices, weights = [], []
                for i, lo in enumerate(core):
                    arr = np.arange(lo-k, lo+2*k)
                    if i == 0:
                        arr = arr[(arr >= 0) & (arr < n)]
                    weights.append(np.maximum(0., 1-np.maximum(0, np.maximum(lo-arr, arr-(lo+k-1)))/k))
                    indices.append(arr % n)
                idx = np.ix_(*indices)
                loc = u[idx]
                g = local_frame(loc)
                q = unit(rng.normal(size=4))
                hats = np.minimum(np.minimum(weights[0][:, None, None],
                                             weights[1][None, :, None]), weights[2][None, None, :])
                ans[idx] += mul(q, g)*hats[..., None]
                used[idx] += hats > 0.
                hat_sum[idx] += hats
                for direction in range(3):
                    diff = mul(g, loc[..., direction, :])-np.roll(g, -1, axis=direction)
                    cut = [slice(None)]*3
                    cut[direction] = -1
                    diff[tuple(cut)] = 0.
                    local_sum[..., direction][idx] += dot(diff, diff)
                boxes += 1
            assert min(hat_sum.flat) >= 1.-TOL and max(used.flat) <= 27
            assert np.min(dot(ans, ans)) > 1.e-15
            frame = unit(ans)
            global_cost = 0.
            for i in range(3):
                link = u[..., i, :]
                raw = mul(ans, link)-np.roll(ans, -1, axis=i)
                rot = mul(frame, link)-np.roll(frame, -1, axis=i)
                idx = (slice(None, -1),) if i == 0 else (slice(None),)
                close(dot(frame, frame), 1.)
                assert (dot(rot, rot)[idx]*dot(ans, ans)[idx] <= 4*dot(raw, raw)[idx]+TOL).all()
                count = used+np.roll(used, -1, axis=i)
                bd = 2*count*(local_sum[..., i]+count/k**2)
                assert (dot(raw, raw)[idx] <= bd[idx]+TOL).all()
                edges += dot(rot, rot)[idx].size
                global_cost += dot(rot, rot)[idx].sum()
            assert E <= 16*global_cost+TOL
            if mode == 2:
                close(local_sum.sum(), 0.)
    # Inverse moments integrate the exact S^3 angular law.
    z, w = np.polynomial.legendre.leggauss(128)
    angle = pi*(z+1)/2
    for a in (0., .3, .5, .9, 1., 1.1, 1.5, 2., 5.):
        val = w@(np.sin(angle)**2/(1+a*a-2*a*np.cos(angle)))
        close(val, 1./max(1., a*a), 2e-9)
        assert val <= 4
    # NPU97–101. Exercise the cutoff and the relative scale of both source estimates.
    for b in (2., 4., 10., 100., 1.e3, 1.e8):
        k = max(2, int(np.ceil(b**.25)))
        assert k**(-2)+k*k/b <= 5/sqrt(b)+TOL
        for d in (1., 3., sqrt(b), b, b*b):
            val = 1.+log(d)+d*b**(-17/32)*log(2+b)**2
            cap = val/b
            assert d*(exp(-b*cap)+(b**(-49/32)*log(2+b)**2)/cap) <= 1+exp(-1)+TOL
    print("NPU91–102", boxes, "open-box trees,", edges, "glued edges and S3 inverse moments")



def gauge_box_energy():
    """NPU103–107. Domination need not be entrywise. No Wilson-law resampling."""
    rng = np.random.default_rng(198011)
    cnt = 0
    for k in range(2, 7):
        b = float(k*k)
        grid = np.array(list(product(range(k), repeat=3)))
        dist2 = ((grid[:, None, :]-grid[None, :, :])**2).sum(axis=2)
        a = 1./(b*(1.+dist2))
        row = a.sum(axis=1).max()
        assert row <= 30*k/b
        lam, ev = np.linalg.eigh(a)
        assert lam.min() >= 0 and lam.max() <= row+TOL
        root = (ev*np.sqrt(lam))@ev.T
        for scale in (0., .2, .7, 1.):
            q, _ = np.linalg.qr(rng.normal(size=(k**3, k**3)))
            factor = root@q
            K = (factor*rng.uniform(scale, 1., size=k**3))@factor.T
            assert np.linalg.eigvalsh(a-K).min() >= -TOL
            vals = np.linalg.eigvalsh(K)
            assert vals.min() >= -TOL and vals.max() <= row+TOL
            assert vals.sum() <= k**3/b+TOL
            c0 = 1./120.
            alpha = 2*c0*b/k
            assert alpha*vals.max() <= .5
            log_g = -.5*np.log1p(-alpha*vals).sum()
            sign, logdet = np.linalg.slogdet(np.eye(k**3)-alpha*K)
            assert sign == 1
            close(log_g, -.5*logdet)
            assert 0. <= log_g <= 2*c0*k*k+TOL
            cnt += 1
    # K <= A, even though an off-diagonal entry of K is larger than A's.
    a = np.eye(2)
    K = np.ones((2, 2))*.5
    assert np.linalg.eigvalsh(a-K).min() >= 0 and K[0, 1] > a[0, 1]
    # MGF over potentially dependent boxes is bounded by the average box MGF.
    data = rng.standard_normal((100, 6))
    data[:, 2] = data[:, 0]
    data[:, 3] += data[:, 1]
    t = .2*(data**2)
    assert (np.exp(t.mean(axis=1)) <= np.exp(t).mean(axis=1)+TOL).all()
    for b in (4., 10., 100., 1.e3, 1.e6, 1.e15):
        k = int(np.ceil(sqrt(b)))
        assert k*k*b**(-3) <= 4*b**(-2)+TOL
        for d in (1., 3., sqrt(b), b**.9, b, b*b):
            x = 100*(1.+d*log(2+b)**2/b)
            assert d*(exp(-b*x)+log(2+b)**2/(b*x)) <= 1/32
    print("NPU103–107", cnt, "ordered covariance tests and local Gaussian determinants")



def decode_choices():
    """NPU108–116. Exhaustive small codes and both branches of the loss split."""
    rng = np.random.default_rng(198012)
    nbooks = 0
    for _ in range(20):
        r = prob(rng.gamma(.2, 1, size=(4, 6)), axis=1)
        w = prob(rng.gamma(2., 1, size=4))
        q = w@r
        for threshold in (1., 2., 5., 12.):
            eligible = (r >= threshold*q)
            bad = (w[:, None]*r*(~eligible)).sum()
            for restrict in (False, True):
                ww = w.copy()
                if restrict:
                    ww[w.argmin()] = 0.
                mass = ww.sum()
                assert mass >= .75-TOL
                ww /= mass
                # Average all 4-message draws. Repeated rows do not get unique regions.
                sel = np.array(list(product(range(4), repeat=4)))
                use = eligible[sel]
                wins = use & (use.sum(axis=1) == 1)[:, None, :]
                errors = 1.-(r[sel]*wins).sum(axis=-1)
                weights = ww[sel].prod(axis=1)
                close(weights.sum(), 1.)
                ave = weights@errors.mean(axis=1)
                assert ave <= (bad+3/threshold)/mass+TOL
                chosen = errors[errors.mean(axis=1).argmin()]
                assert np.sort(chosen)[1] <= 2*ave+TOL
                nbooks += len(sel)
    # Overlap split in the true drive model. h(d,y) p(y,x) is Markov d--y--x.
    selected = cases = 0
    for n in (12, 20, 40):
        for t in (.001, .03, .25, .75, .995):
            h = (1.-t)*np.eye(n)+t/n
            k = .999*np.eye(n)+.001/n
            tau = np.full(n, 1./n)
            p = h@k
            q = tau@p
            ell = 1.2*log(n)
            bad = k < np.exp(.75*ell)*q
            b = (h[:, :, None]*k[None, :, :]*bad[None, :, :]).sum(axis=(1, 2))
            E = (p < np.exp(ell/3)*q)
            mass = (p*E).sum(axis=1)
            a0 = .05
            if tau@mass <= a0:
                cases |= 1
                assert np.all(np.diag(p) > 1-4*a0)
                continue
            cases |= 2
            d = np.argmin(np.where(mass >= a0/2, b/np.maximum(mass, 1.e-20), np.inf))
            assert b[d]/mass[d] <= 4*tau@b/a0+TOL
            e = E[d]
            he = k[:, e].sum(axis=1)
            post = h[d]*he/mass[d]
            close(post.sum(), 1.)
            assert post[he < mass[d]/4].sum() <= .25+TOL
            k_e = k[:, e]/he[:, None]
            p_e = p[d, e]/mass[d]
            close(post@k_e, p_e)
            l_e = np.log(k_e/p_e)
            rhs = np.log(k[:, e]/q[e])-np.log(p[d, e]/q[e])+np.log(mass[d]/he[:, None])
            close(l_e, rhs)
            good = ~bad[:, e]
            assert (l_e[good] >= (3/4-1/3)*ell+log(mass[d])-TOL).all()
            info_e = (post[:, None]*k_e*l_e).sum()
            info_d = (h[d, :, None]*k*np.log(k/p[d])).sum()
            assert info_d >= mass[d]*info_e-TOL
            selected += 1
    assert cases == 3
    for _ in range(100):
        p, q = rng.uniform(1.e-4, .999, size=2)
        kl = p*log(p/q)+(1-p)*log((1-p)/(1-q))
        assert kl >= 2*(p-q)**2-TOL
        assert kl >= -p*log(q)-log(2)-TOL
    for n1, n2, e in product((1, 4, 23), (1, 6, 11), (.001, .01)):
        s1, s2 = log(2*n1)-4*log(e), log(2*n2)-4*log(e)
        close(2*n1*exp(-s1), e**4)
        close(2*n2*exp(-s2), e**4)
        x = s1+s2+log(2/e)
        close(x, log(n1*n2)+log(8)-9*log(e))
        assert x-s1+log(e/2) >= s2-TOL
        assert log(2*(n1+1))+log(2*(n2+1))+log(2/e)-8*log(e) <= log(n1*n2)+log(32)-9*log(e)+TOL
    print("NPU108–119", nbooks, "small codes,", selected, "restricted conditions, both cases")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = manifest()
    upstream()
    geometry()
    gaussians()
    posterior_gates()
    spectral()
    trimmed_game()
    hard_threshold()
    strict_heads()
    renyi_rows()
    response()
    group_disk()
    finite_heat()
    double_response()
    gauge_patches()
    gauge_box_energy()
    decode_choices()
    controls()
    if args.lean:
        lean(names)

