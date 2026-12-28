"""BRD28–71. Offline identities and scale checks. No Wilson sampling."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import os
from pathlib import Path
import re
import subprocess
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(path)],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
    print(run.stdout, end="")
    run.check_returncode()
    names = re.findall(r"^theorem (\w+)", path.read_text(), re.MULTILINE)
    seen = re.findall(r"'Braid264\.(\w+)' depends on axioms: \[([^\]]*)\]", run.stdout)
    seen.extend((n, "") for n in re.findall(
        r"'Braid264\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(names) == len(set(names)) == 50 and sorted(names) == sorted(n for n, _ in seen)
    assert names and all(not ax or set(ax.split(", ")) <=
                         {"propext", "Classical.choice", "Quot.sound"} for _, ax in seen)
    print("BRD Lean", len(seen), flush=True)


def close(a, b, tol=3.e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def shift(x, axis, by=1):
    return np.roll(x, -by, axis=axis)


def diff(x, axis):
    return shift(x, axis)-x


def adj(x, axis):
    return shift(x, axis, -1)-x


def lap(x):
    return sum(adj(diff(x, j), j) for j in range(4))


pairs = list(combinations(range(4), 2))
triples = list(combinations(range(4), 3))


def d1(w):
    return np.stack([diff(w[b], a)-diff(w[a], b) for a, b in pairs])


def d1adj(z):
    w = np.zeros((4,)+z.shape[1:], z.dtype)
    for u, (a, b) in zip(z, pairs):
        w[a] -= adj(u, b)
        w[b] += adj(u, a)
    return w


def d2(z):
    return np.stack([diff(z[pairs.index((b, c))], a)
                     - diff(z[pairs.index((a, c))], b)
                     + diff(z[pairs.index((a, b))], c) for a, b, c in triples])


def d2adj(v):
    z = np.zeros((6,)+v.shape[1:], v.dtype)
    for u, (a, b, c) in zip(v, triples):
        z[pairs.index((b, c))] += adj(u, a)
        z[pairs.index((a, c))] -= adj(u, b)
        z[pairs.index((a, b))] += adj(u, c)
    return z


def hodge():
    """BRD33. Exact 16^n-scaled cochains, all orientations, anisotropic tori."""
    rng = np.random.default_rng(26431)
    checks = cells = 0
    for shape in ((3, 4, 5, 6), (5, 4, 4, 3), (6, 6, 5, 4)):
        w = rng.integers(-4, 5, size=(4,)+shape)
        v = rng.integers(-4, 5, size=(4,)+shape)
        for row in range(7):
            b = rng.integers(-7, 8, size=(6,)+shape)
            if row < 6:
                b[np.arange(6) != row] = 0
            assert not np.any(d2(d1(w))) and not np.any(d1adj(d2adj(v)))
            assert np.vdot(b, d1(w)) == np.vdot(d1adj(b), w)
            assert np.vdot(b, d2adj(v)) == np.vdot(d2(b), v)
            l = np.zeros_like(b)
            term = b.copy()
            for n in range(1, 9):
                l = 16*l + term
                term = 16*term - np.stack([lap(x) for x in term])
                projected = d1(d1adj(l))
                curl = d2adj(d2(l))
                assert np.array_equal(16**n*b, term+projected+curl)
                assert not np.any(d2(projected)) and not np.any(d1adj(curl))
                assert 0 <= np.vdot(b, projected) <= 16**n*np.vdot(b, b)
                checks += 1
                cells += b.size
    return checks, cells


def lazy():
    """BRD35–36. Exact binomial slices, lazy walk, high differences."""
    one = 0
    for h in range(128):
        p = [0]+[comb(2*h, i) for i in range(2*h+1)]+[0]
        dp = [p[i+1]-p[i] for i in range(len(p)-1)]
        assert sum(p) == 4**h and max(p)**2*(h+1) <= 16**h
        assert sum(map(abs, dp)) == 2*max(p)
        assert max(map(abs, dp))*(h+1) <= 2*4**h
        one += 1
    assert 2*7**8 < 8**8
    # Period length 35 exceeds twice the largest radius plus the stencil.
    d = 35
    H = np.zeros((d,)*4, dtype="int64")
    H[0, 0, 0, 0] = 1
    checks = 0
    for j in range(12):
        assert H.sum() == 16**j
        D = abs(diff(H, 0))
        assert int(D.sum())**2*(1+j) <= 64*256**j
        assert int(H.sum(axis=(2, 3)).max())*(1+j) <= 16*16**j
        assert int(D.sum(axis=(2, 3)).max())**2*(1+j)**3 <= 64**2*256**j
        # Integer proof of the factorized order bound on a one-dimensional marginal.
        h = H.sum(axis=(0, 1, 2))
        for order in range(1, 8):
            h = diff(h, 0)
            assert int(abs(h).sum())**2*(1+j)**order <= (64*order)**order*256**j
            checks += 1
        H = 16*H - lap(H)
    return one, checks



def grids():
    """BRD38. Enumerate all shifts of four-dimensional dyadic partitions."""
    rng = np.random.default_rng(26432)
    rows = tests = 0
    for side in (8, 16):
        a = np.array(list(product(range(side//4, 3*side//4), repeat=4)))
        points = rng.integers(1-side//4, side//4, size=(240, 2, 4))
        points[:4] = 0
        points[:4, 1] = np.eye(4, dtype=int)
        for x, y in points:
            if np.array_equal(x, y):
                continue
            xa = x + a
            ya = y + a
            assert np.all((0 <= xa) & (xa < side))
            assert np.all((0 <= ya) & (ya < side))
            # Largest nonzero bit determines the first shared box.
            bits = np.bitwise_or.reduce(xa ^ ya, axis=1)
            count = 0
            for j in range(1, side.bit_length()):
                d = 1 << j
                hit = (bits >= d//2) & (bits < d)
                assert np.all(xa[hit]//d == ya[hit]//d)
                assert np.all(np.any(xa[hit]//(d//2) != ya[hit]//(d//2), axis=1))
                assert d * hit.sum() <= 2*abs(x-y).sum()*len(a)
                count += int(hit.sum())
                tests += 1
            assert count == len(a)
            rows += count
    return tests, rows


identity = np.eye(4)[0]
colors = np.eye(4)[1:]


def norm(x):
    return np.sqrt(np.sum(x*x, axis=-1))


def unit(x):
    return x/norm(x)[..., None]


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def imag(x):
    r = x.copy()
    r[..., 0] = 0.
    return r


def expq(x):
    a = norm(x)
    r = x*np.sinc(a/np.pi)[..., None]
    r[..., 0] = np.cos(a)
    return r


def mul(a, b, *rest):
    w, x, y, z = np.moveaxis(a, -1, 0)
    r, s, t, u = np.moveaxis(b, -1, 0)
    out = np.stack([w*r-x*s-y*t-z*u, w*s+x*r+y*u-z*t,
                    w*t-x*u+y*r+z*s, w*u+x*t-y*s+z*r], axis=-1)
    for v in rest:
        out = mul(out, v)
    return out


def ad(q, x):
    return mul(q, x, inv(q))


def gauge(U, h):
    return np.stack([mul(h, U[a], inv(shift(h, a))) for a in range(len(U))])


def face(U, a, b):
    return mul(U[a], shift(U[b], a), inv(shift(U[a], b)), inv(U[b]))


def cubes():
    """BRD42. Two reductions from abc to cba on a noncommuting field."""
    rng = np.random.default_rng(26433)
    checks = 0
    for shape in ((3, 4, 5, 6), (6, 5, 4, 3), (5, 5, 5, 5)):
        U = unit(rng.normal(size=(4,)+shape+(4,)))
        h = unit(rng.normal(size=shape+(4,)))
        g = gauge(U, h)
        for a, b, c in triples:
            ab, ac, bc = face(U, a, b), face(U, a, c), face(U, b, c)
            left = mul(ab, ad(U[b], shift(ac, b)), bc)
            right = mul(ad(U[a], shift(bc, a)), ac, ad(U[c], shift(ab, c)))
            p = mul(U[a], shift(U[b], a), shift(shift(U[c], a), b))
            q = mul(U[c], shift(U[b], c), shift(shift(U[a], c), b))
            close(left, right)
            close(left, mul(p, inv(q)))
            close(face(g, a, b), ad(h, ab))
            checks += int(np.prod(shape))
    return checks


def paths(U, root, dyadic):
    """All vertices on a 4D box. Dyadic path from the low corner or direct from root."""
    d = U.shape[1]
    dest = np.indices((d,)*4).reshape(4, -1).T
    curr = np.zeros_like(dest) if dyadic else np.broadcast_to(root, dest.shape).copy()
    acc = np.tile(identity, (len(dest), 1))
    levels = [1 << k for k in range(d.bit_length()-2, -1, -1)] if dyadic else [1]
    for k in levels:
        goal = dest // k * k
        for axis in range(4):
            for sign in (1, -1):
                while True:
                    rows = np.flatnonzero(sign*(goal[:, axis]-curr[:, axis]) > 0)
                    if not len(rows):
                        break
                    if sign < 0:
                        curr[rows, axis] -= 1
                    q = U[(axis,)+tuple(curr[rows].T)]
                    acc[rows] = mul(acc[rows], q if sign > 0 else inv(q))
                    if sign > 0:
                        curr[rows, axis] += 1
    assert np.array_equal(curr, dest)
    out = acc.reshape((d,)*4+(4,))
    return mul(inv(out[tuple(root)]), out)


def score():
    """BRD40–43. Central differences with field dependent directions fixed at the base."""
    rng = np.random.default_rng(26434)
    d = 8
    shape = (d,)*4
    root = np.array([4, 4, 5, 3])
    h = unit(rng.normal(size=shape+(4,)))
    noise = imag(rng.normal(size=(4,)+shape+(4,)))
    amp = 3.
    checks = 0
    for pair in ((1, 2), (2, 3)):
        k = pairs.index(pair)
        b = np.zeros((6,)+shape)
        b[k, 4, 3:6, 3:6, 3:6] = rng.normal(size=(3,)*3)
        z = b/8 - np.stack([lap(a) for a in b])/256
        w = d1adj(z)
        dw = d1(w)
        sig = np.vdot(b, dw)
        assert sig > 0
        for delta in (0., 2.e-5, .002):
            U = gauge(expq(delta*noise), h)
            P = paths(U, root, True)
            Q = paths(U, root, False)
            close(P[tuple(root)], identity)
            close(Q[tuple(root)], identity)
            if not delta:
                close(P, Q)
            lifted = np.stack([imag(ad(P, face(U, i, j))) for i, j in pairs])
            expected = amp*np.einsum("abcde,abcdef->f", dw, lifted)
            eps = 1.e-5
            for color in colors:
                direction = w[..., None]*ad(inv(P), color)/amp
                act = []
                obs = []
                for sign in (-1, 1):
                    moved = mul(expq(sign*eps*direction), U)
                    # dA is evaluated without dropping any of the six orientations.
                    faces = np.stack([face(moved, i, j) for i, j in pairs])
                    act.append(amp**2*np.sum(1.-faces[..., 0]))
                    current = paths(moved, root, False)
                    G = amp*imag(ad(current, faces[k]))
                    obs.append(np.sum(b[k, ..., None]*G, axis=(0, 1, 2, 3)))
                numerical = (act[1]-act[0])/(2*eps)
                target = (obs[1]-obs[0])/(2*eps)
                assert abs(numerical-expected@color) < 2.e-6+2.e3*delta**2
                assert norm(target-sig*color) < 2.e-7+1.e2*delta
                checks += 1
    return checks



def radial():
    """BRD44–46. Exact rational entries, one-color negative control, small-ball test."""
    rows = neg = 0
    for a in (F(1, 32), F(1, 4), F(1), F(3)):
        points = list(product(range(-3, 4), repeat=3))
        mass = sum(range(1, len(points)+1))
        moment = F(0)
        prob = F(0)
        for k, xyz in enumerate(points, 1):
            x = tuple(F(t, 2) for t in xyz)
            p = F(k, mass)
            t = sum(y*y for y in x)
            d = a+t
            jac = [[(d*(i == j)-2*x[i]*x[j])/d**2 for j in range(3)]
                   for i in range(3)]
            assert sum(jac[i][i] for i in range(3)) == (3*a+t)/d**2 >= 1/d
            assert t/d <= 1 and t/d**2 <= 1/d
            assert all(abs(entry) <= 1/a for line in jac for entry in line)
            moment += p/d
            prob += p*(t <= a)
            if t == x[0]**2 and t > a:
                assert jac[0][0] < 0
                neg += 1
            rows += 1
        assert prob <= 2*a*moment
    assert neg > 0
    return rows, neg


def profile(R):
    """Separable test bump with exact integer arithmetic through the sixth difference."""
    y = range(-R-1, R+2)
    # Compact C^11 bump. It has all the derivatives used by these finite checks.
    phi = [max(R**2-9*i*i, 0)**12 for i in y]
    dy = phi[:]
    for _ in range(6):
        dy = [v-u for u, v in zip(dy, dy[1:]+dy[:1])]
    assert all(sum(z*i**k for z, i in zip(dy, y)) == 0 for k in range(6))
    # The finite geometry checks normalize the stencil separately at each radius.
    f = np.array([R**6*z/R**24 for z in dy])
    g = np.array([z/R**24 for z in phi])
    scale = max(abs(f))
    assert scale > 0
    field = np.outer(f/scale, g)
    assert field[-1, R+1] == 0 and field.min() < 0 and field.max() > 0
    return field, scale


def fourier():
    """BRD47–50. Multiplier, projected energy, temporal resolvent and band mass."""
    rng = np.random.default_rng(26435)
    n = 1500
    p = rng.uniform(-np.pi, np.pi, (n, 4))
    a = np.exp(1j*p)-1
    d = np.zeros((n, 6, 4), dtype=complex)
    for row, (i, j) in enumerate(pairs):
        d[:, row, i], d[:, row, j] = -a[:, j], a[:, i]
    axis = abs(a)**2
    lam = axis.sum(1)
    P = d@d.transpose(0, 2, 1).conj()/lam[:, None, None]
    close(P@P, P)
    for row, (i, j) in enumerate(pairs):
        close(P[:, row, row], (axis[:, i]+axis[:, j])/lam)
    H = 1-lam/16
    assert np.all((0 <= H) & (H <= 1))
    for steps in (1, 4, 17, 63):
        L = sum(H**j for j in range(steps))/16
        close(lam*L, 1-H**steps)
    b = np.geomspace(.001, 12., 48)
    t = np.arange(8192)*2*np.pi/8192
    u = np.arccosh(1+b/2)
    resolvent = 1/(b[:, None]+2.-2.*np.cos(t))
    cases = 0
    for N in (1, 2, 3, 4, 9, 16, 33, 64):
        time = np.arange(N)*2
        weights = abs(np.exp(1j*np.outer(time, t)).mean(0))**2
        K = np.exp(-np.abs(time[:, None]-time)*u[:, None, None]).mean((1, 2))
        exact = K/np.sqrt(b*(b+4))
        close((weights*resolvent).mean(1), exact)
        assert np.all(K <= 2*np.minimum(1., 1/(N*np.minimum(1., u))))
        assert np.all(K >= np.exp(-2*N*u))
        cases += len(b)
    work = 0
    for R in (12, 16, 24, 32, 48, 64, 128, 256):
        z, scale = profile(R)
        energy = np.sum(diff(z, 0)**2)
        f = np.fft.fft2(z, norm="ortho")
        power = abs(f)**2
        symbol = abs(np.exp(2j*np.pi*np.arange(len(z))/len(z))-1)**2
        transverse = symbol[:, None]+symbol
        half = np.sum(transverse**1.5*power)
        grad = np.sum(transverse*power)
        lap_sq = np.sum(transverse**2*power)
        close(np.sum(symbol[:, None]*power), energy)
        assert energy > 0 and half**2 <= grad*lap_sq*(1+1.e-11)
        # Probe an actual nonzero frequency of order 1/R, with the sixth difference.
        # Compare the factored polynomial and a direct finite transform.
        loc = np.arange(-R-1, R+2)
        g = np.maximum(1.-9*(loc/R)**2, 0.)**12
        for c in (1., 1.25, 1.5):
            e = np.exp(-1j*loc*c/R)
            lhs = ((e@z).sum())*scale/R**2
            rhs = (R*(np.exp(1j*c/R)-1))**6*(g@e)*g.sum()/R**2
            close(lhs, rhs, 5.e-6)
            assert abs(rhs) >= 1.e-3
            work += 1
    return n, cases, work



def stacked(R, N):
    L = np.log(R/(4*N))
    assert L > 0
    m = 1+int(np.floor(np.log2(R/(4*N))))
    widths = R/2.**np.arange(m)
    times = np.arange(-R-1, R+2)
    hats = np.clip(2.-2*abs(times[None, :])/widths[:, None], 0., 1.)
    scale = np.sqrt(L)
    return scale*hats.mean(axis=0), scale, hats, widths


def temporal():
    """Check all two-scale cross terms in the temporal part of BRD48."""
    cases = terms = 0
    for R in (16, 32, 40, 64, 128, 256, 512, 1024):
        for N in sorted({1, max(1, R//32), R//16}):
            w, scale, hats, widths = stacked(R, N)
            close(w[R+1+2*np.arange(N)], np.full(N, scale))
            assert np.sum(abs(w))*scale <= 6*R
            assert np.sum(w*w)*scale**2 <= 20*R
            symbol = abs(np.exp(2j*np.pi*np.arange(len(w))/len(w))-1)
            ft = np.fft.fft(hats, norm="ortho")
            cross = np.real((ft*symbol)@ft.conj().T)
            for i, j in product(range(len(hats)), repeat=2):
                assert abs(cross[i, j]) <= 5*2.**(-abs(i-j)/2)
                terms += 1
            value = np.sum(abs(np.fft.fft(w, norm="ortho"))**2*symbol)
            close(value, (scale/len(hats))**2*cross.sum())
            assert value <= 20 and widths[-1] >= 4*N
            cases += 1
    return cases, terms


def wall(U, R, N, r, amp):
    """Ordered (t,y,z) wall, central time R+1, untouched temporal column y=R+1."""
    o = R+1
    n = 2*o+1
    active = o+2*np.arange(N)
    w, weight, _, _ = stacked(R, N)
    close(w[active], np.full(N, weight))
    field, _ = profile(R)
    gradient = diff(field, 0)
    P = np.empty_like(U[0])
    P[:, -1, o] = identity
    for y in range(n-2, -1, -1):
        P[:, y, o] = mul(P[:, y+1, o], inv(U[1, :, y, o]))
    for z in range(1, o+1):
        P[:, :, o+z] = mul(P[:, :, o+z-1], U[2, :, :, o+z-1])
        P[:, :, o-z] = mul(P[:, :, o-z+1], inv(U[2, :, :, o-z]))
    J = np.empty((n, 4))
    J[o] = identity
    for t in range(1, o+1):
        J[o+t] = mul(J[o+t-1], U[0, o+t-1, -1, o])
        J[o-t] = mul(J[o-t+1], inv(U[0, o-t, -1, o]))
    # g is computed before using J or any upper links.
    local = P[active]
    yz = imag(ad(local, face(U, 1, 2)[active]))
    Zloc = amp*np.einsum("ab,tabc->tc", field, yz)
    g = ad(inv(local), expq(r*field[..., None]*Zloc[:, None, None, :]))
    carried = mul(J[:, None, None, :], P)
    Z = ad(J[active], Zloc)
    avg = Z.mean(axis=0)
    yt = ad(carried, face(U, 1, 0))
    Y = amp*imag(np.einsum("t,ab,tabc->c", w, gradient, yt))
    S = Y@unit(avg) if norm(avg) else 0.
    return dict(active=active, p=carried, g=g, z=Z, avg=avg, yt=yt, weight=weight,
                y=Y, s=S, f=field, dy=gradient)


def act(U, active, g):
    out = U.copy()
    out[0, active] = mul(g, U[0, active])
    return out


def seam():
    """BRD31–32 and 52–55. Check orientation, gauge, all unselected rows and the error."""
    rng = np.random.default_rng(26436)
    count = faces = untouched = gradient_rows = 0
    for (R, N), scale, r in product(((12, 2), (16, 2), (20, 3)), (.001, .1, 1.), (.002, .9)):
        amp = 4.
        n = 2*R+3
        o = R+1
        U = unit(identity+scale*rng.normal(size=(3, n, n, n, 4)))
        A = wall(U, R, N, r, amp)
        rows = A["active"]
        f, dy = A["f"], A["dy"]
        g = A["g"]
        moved = act(U, rows, g)
        B = wall(moved, R, N, r, amp)
        close(A["p"], B["p"])
        close(A["z"], B["z"])
        close(A["g"], B["g"])
        close(act(moved, rows, inv(B["g"])), U)
        rest = np.setdiff1d(np.arange(n), rows)
        close(B["yt"][rest], A["yt"][rest])
        untouched += len(rest)*n*n
        close(g[:, -1, o], np.tile(identity, (N, 1)))
        # Negative control. A column through the rotating support does change.
        i = np.unravel_index(np.argmax(abs(f)), f.shape)
        assert norm(moved[(0, o)+i]-U[(0, o)+i]) > 1.e-9
        h = unit(rng.normal(size=U[0].shape))
        C = wall(gauge(U, h), R, N, r, amp)
        close(C["s"], A["s"])
        close(C["avg"], ad(h[o, -1, o], A["avg"]))
        close(C["y"], ad(h[o, -1, o], A["y"]))
        close(C["g"], ad(h[rows], g))
        close(act(gauge(U, h), rows, C["g"]), gauge(moved, h))
        # Resample every coordinate not available to the per-layer rule.
        hidden = unit(rng.normal(size=U.shape))
        hidden[1:, rows] = U[1:, rows]
        close(wall(hidden, R, N, r, amp)["g"], g)
        Z = A["z"][:, None, None, :]
        V = U[1, rows]
        P = A["p"][rows]
        Q = mul(P, V, inv(shift(P, 1)))
        old = A["yt"][rows]
        new = B["yt"][rows]
        left = expq(r*shift(f, 0)[..., None]*ad(Q, Z))
        right = expq(-r*f[..., None]*Z)
        close(new, mul(left, old, right))
        err = norm(imag(new-old)-r*dy[..., None]*Z)
        bound = 3*r*norm(Z)*(norm(identity-Q)+norm(identity-old)+r*norm(Z)*dy**2)
        assert np.all(err <= bound+1.e-11)
        main = A["weight"]*amp*r*N*np.sum(dy**2)*A["avg"]
        limit = A["weight"]*amp*np.sum(abs(dy)*bound)+1.e-9
        assert norm(B["y"]-A["y"]-main) <= limit
        assert abs(B["s"]-A["s"]-norm(main)) <= limit
        for axis in (0, 1):
            V = U[1+axis, rows]
            Q = mul(P, V, inv(shift(P, 1+axis)))
            chord = norm(mul(V, shift(g, 1+axis))-mul(g, V))
            price = r*norm(Z)*(abs(diff(f, axis))+2*norm(identity-Q))
            assert np.all(chord <= price+1.e-11)
            if np.max(r*norm(Z)) < 1.:
                low = 2/np.pi*r*norm(Z)*abs(diff(abs(f), axis))
                assert np.all(chord+1.e-11 >= low)
            gradient_rows += chord.size
        count += 1
        faces += err.size
    return count, faces, untouched, gradient_rows


def coherent():
    """Commuting exact witness. All unperturbed y,t faces are one, but Z is nonzero."""
    count = 0
    for R, N in ((12, 1), (16, 2), (20, 3)):
        n = 2*R+3
        U = np.tile(identity, (3, n, n, n, 1))
        amp = 2.
        field, _ = profile(R)
        # U_y = 1, U_z has successive y-difference field. Each column sums to zero.
        primitive = (np.cumsum(field, axis=0)-field)[..., None]*colors[2]
        U[2] = expq(primitive)
        r = 1.e-5
        A = wall(U, R, N, r, amp)
        B = wall(act(U, A["active"], A["g"]), R, N, r, amp)
        z = amp*np.sum(field*np.sin(field))
        assert z > 0
        close(A["avg"], colors[2]*z)
        close(A["y"], np.zeros(4))
        D = A["dy"]
        exact = A["weight"]*amp*N*np.sum(D*np.sin(r*z*D))
        linear = A["weight"]*amp*N*r*z*np.sum(D**2)
        close(B["s"], exact)
        assert 0 < exact <= linear
        assert linear-exact <= A["weight"]*amp*N*(r*z)**3*np.sum(D**4)/6+1.e-12
        count += 1
    return count



def windows():
    """Finite positive transfer matrices, physical push direction, and BRD57a with a fixed axis."""
    rng = np.random.default_rng(26437)
    checks = 0
    for n, b in product((4, 7, 11), (2, 3)):
        size = n*b
        group = np.repeat(np.arange(b), n)
        for _ in range(16):
            # A transfer kernel, a deterministic permutation and one fixed axis per cycle.
            X = rng.random((size, size))
            H = X@X.T + np.diag(rng.random(size))
            ev, V = np.linalg.eigh(H)
            H /= ev[-1]
            ev = ev/ev[-1]
            Z = np.sum(H**2)
            p = np.sum(H**2, axis=1)/Z
            T = np.concatenate([j*n+rng.permutation(n) for j in range(b)])
            K = np.eye(size)[T]
            pushed = p[np.argsort(T)]
            close(pushed, K.T@p)
            axis = norm(rng.normal(size=(b, 3)))[group]
            axis[group == 0] = 0.
            close(axis[T], axis)
            S = rng.normal(size=size)
            q = rng.uniform(1., 10.)
            c = rng.uniform(.3, 2.)
            err = S[T]-S-c*q*axis
            B = S > np.sqrt(q)
            out = T[~B[T]]
            close(pushed[~B].sum(), p[np.isin(T, out)].sum())
            affinity = np.sqrt(p*pushed).sum()
            assert affinity <= np.sqrt(p[B].sum())+np.sqrt(pushed[~B].sum())+1.e-12
            backward = p[T]
            close(backward, K@p)
            close(np.dot(pushed, S), np.dot(p, S[T]))
            close(np.dot(backward, S), np.dot(p, S[np.argsort(T)]))
            gap = np.dot(pushed-p, S)
            assert gap**2 <= 4*(1.-affinity)*np.dot(p+pushed, S*S)+1.e-11
            weight = 1/np.sqrt(q**-2+axis**2)
            assert np.all(q <= weight*(1+(abs(S)+abs(S[T])+abs(err))/c)+1.e-11)
            for r, s in ((1, 2), (n, b), (2, n)):
                L = V[:, -r:]
                R = V[:, -s:]
                sigma = np.linalg.norm(L.T@K@R, 2)
                left, right = np.sqrt(Z)/ev[-r], np.sqrt(Z)/ev[-s]
                assert np.all(np.sum(L**2, axis=1) <= p*left**2+1.e-12)
                assert sigma <= left*np.sqrt(pushed[~B].sum())+right*np.sqrt(p[B].sum())+1.e-11
                x = abs(L@unit(rng.normal(size=r)))
                y = abs(R@unit(rng.normal(size=s)))
                rhs = (norm((1+(abs(S)+abs(err))/c)*x)*norm(weight*y)
                       + norm(weight*x)*norm(S*y)/c)
                assert q*np.dot(x, y[T]) <= rhs+1.e-11
                checks += 1
    return checks


def one_arm():
    """BRD67–68. Unnormalized hidden sums, opposite half steps and a nonnegative input."""
    rng = np.random.default_rng(26442)
    checks = omitted = 0
    for size, width in product((3, 5, 9, 13), (2, 4, 7)):
        for _ in range(12):
            W = np.exp(rng.normal(size=(size, size, width)))
            H = W.sum(axis=2)
            f = unit(rng.random(size))
            h = H@f
            plus = rng.permutation(size)
            minus = np.argsort(plus)
            first = W[plus]
            second = W[minus]
            # Hidden permutations depend on both endpoints. Both still preserve counting measure.
            first = np.take_along_axis(first, rng.random(W.shape).argsort(axis=2), axis=2)
            second = np.take_along_axis(second, rng.random(W.shape).argsort(axis=2), axis=2)
            central = abs(.5*np.log(first)+.5*np.log(second)-np.log(W))
            B = (W*central).sum(axis=2)/H
            midpoint = np.sqrt(H[plus]*H[minus])
            close(h@h[plus[plus]], h[plus]@h[minus])
            assert np.all(midpoint+1.e-10 >= np.sqrt(first*second).sum(axis=2))
            assert np.all(np.sqrt(first*second).sum(axis=2)+1.e-10 >= H*np.exp(-B))
            overlap = h[plus]@h[minus]
            assert overlap+1.e-10 >= norm(midpoint@f)**2
            # Inspect every possible cutoff as well as the universal HS threshold.
            c = np.sum(H**2*B)
            universal = 4*c/norm(h)**2
            for D in (np.quantile(B, .4), np.quantile(B, .85), universal):
                bad = H*(B>D)
                omitted += int((B>D).sum())
                assert D*norm(bad.ravel())**2 <= c+1.e-10
                lower = np.exp(-2*D)*norm((H-bad)@f)**2
                assert overlap+1.e-10 >= lower
                if D == universal:
                    assert norm(bad.ravel()) <= .5*norm(h)+1.e-10
                    assert lower+1.e-10 >= np.exp(-2*D)*norm(h)**2/4
                checks += 1
    return checks, omitted


def powers():
    """BRD59. Random cycle tests, using the observed worst d times overlap as the premise."""
    rng = np.random.default_rng(26438)
    checks = 0
    for dim, rank, m in product((18, 32), (1, 3), (2, 5, 9)):
        for _ in range(8):
            X = rng.normal(size=(dim, rank))
            V = np.linalg.qr(X)[0]
            K = np.eye(dim)[rng.permutation(dim)]
            columns = [V]
            for j in range(m):
                columns.append(K@columns[-1])
            C = max(d*np.linalg.norm(V.T@columns[d], 2) for d in range(1, m+1))
            A = np.column_stack(columns)
            error = np.linalg.norm(A.T@A-np.eye((m+1)*rank), 2)
            assert error <= 2*C*sum(1/d for d in range(1, m+1))+1.e-11
            checks += 1
    return checks


def angular(R, N):
    """BRD63. One half-plane, with enough margin for every translated angular cutoff."""
    times = 2*np.arange(N)
    L = np.log(R/(4*N))
    x = np.arange(R+3)
    t = np.arange(-R-2, R+2*len(times)+3)
    X, T = np.meshgrid(x, t, indexing="ij")
    p = (T[None, ...]-.5-times[:, None, None])
    phase = .5+np.arctan2(p, X)/np.pi
    ax = np.clip(2.-2*np.sqrt((X[:-1]+.5)**2+p[:, :-1]**2)/R, 0., 1.)
    at = np.clip(2.-2*np.sqrt(X[:, :-1]**2+(p[:, :, :-1]+.5)**2)/R, 0., 1.)
    hx = ax*np.diff(phase, axis=1)
    ht = at*np.diff(phase, axis=2)
    close(ht[:, 0], 1.*(t[None, :-1] == times[:, None]))
    curl = np.diff(ht, axis=1)-np.diff(hx, axis=2)
    assert np.max(np.sum(curl**2, axis=(1, 2))) <= 100/R**2
    assert np.max(abs(curl)) <= 20/R**2
    eta = np.hstack((hx.reshape(len(times), -1), ht.reshape(len(times), -1)))
    weights = 1.+np.log(R/(1+abs(times[:, None]-times)))
    corr = abs(eta)@abs(eta).T
    assert np.all(corr <= 20*weights)
    A = abs(eta).sum(axis=0)
    assert np.sum(A**2) <= 20*N**2*L and np.sum(A**4) <= 20*N**2
    assert np.sum(weights**2) <= 50*N**2*L**2
    # The covariance used here is a finite-test Gram, without a distributional claim.
    kernels = np.array([np.exp(-d*abs(times[:, None]-times)) for d in (1/R, .25, 1.)])
    for C in kernels:
        assert np.linalg.eigvalsh(C).min() >= -1.e-12
        assert np.sum(C*(eta@eta.T)) <= np.sum(weights*corr)+1.e-9
    return curl.size, len(times)**2


def angles():
    area = pairs_seen = 0
    for R in (32, 48, 64, 80, 96, 128, 160):
        for N in sorted({1, R//32, R//16}):
            a, p = angular(R, N)
            area += a
            pairs_seen += p
    return area, pairs_seen


def face_cost():
    """BRD65. Positive and reversed factors, independent axes, including exact curl zero."""
    rng = np.random.default_rng(26439)
    n = 512
    ops = np.array([1., 1., -1., -1.])
    cases = zero = 0
    for scale, r, closed in product((0., .0003, .03, 1.), (.0001, .02, .4), (False, True)):
        V = unit(identity+scale*rng.normal(size=(4, n, 4)))
        B = imag(rng.normal(size=(4, n, 4)))
        if closed:
            B[-1] = B[0]+B[1]-B[2]
            zero += n
        curl = np.einsum("i,ijk->jk", ops, B)
        T = norm(B).sum(axis=0)
        H = norm(V-identity).sum(axis=0)
        initial = mul(V[0], V[1], inv(V[2]), inv(V[3]))
        shifted = []
        # Verify the ordered product of the conjugated infinitesimal generators.
        prefixes = [np.tile(identity, (n, 1)), V[0],
                    mul(V[0], V[1], inv(V[2])), initial]
        transported = [ops[i]*ad(prefixes[i], B[i]) for i in range(4)]
        first = sum(transported)
        assert np.all(norm(first-curl) <= 2*T*H+1.e-10)
        for s in (.5, -.5):
            U = mul(expq(s*r*B), V)
            w = mul(U[0], U[1], inv(U[2]), inv(U[3]))
            lifted = mul(*(expq(s*r*x) for x in transported), initial)
            close(lifted, w)
            assert np.all(norm(w-initial-mul(s*r*first, initial)) <= (s*r*T)**2/2+1.e-10)
            shifted.append(w)
        error = abs(.5*(shifted[0][:, 0]+shifted[1][:, 0])-initial[:, 0])
        limit = r*r*(norm(curl)**2+T*T*(norm(identity-initial)+H**2))+r**4*T**4
        assert np.all(error <= 3*limit+2.e-12)
        cases += n
    return cases, zero



def extend(U, R, N, r):
    """BRD64. Both arms at once. Negative x edges are stored with the usual +x orientation."""
    o, j0 = R+1, R+2
    t0 = o + 2*N
    central = slice(t0-o, t0+o+1)
    wall0 = wall(U[1:, j0, central], R, N, r, 1.)
    t = np.arange(-t0, t0+1)
    x = np.arange(-j0, j0+1)
    P = np.empty_like(U[0])
    P[j0, t0, -1, o] = identity
    for j in range(1, j0+1):
        P[j0+j, t0, -1, o] = mul(P[j0+j-1, t0, -1, o], U[0, j0+j-1, t0, -1, o])
        P[j0-j, t0, -1, o] = mul(P[j0-j+1, t0, -1, o], inv(U[0, j0-j, t0, -1, o]))
    for a in range(1, t0+1):
        P[:, t0+a, -1, o] = mul(P[:, t0+a-1, -1, o], U[1, :, t0+a-1, -1, o])
        P[:, t0-a, -1, o] = mul(P[:, t0-a+1, -1, o], inv(U[1, :, t0-a, -1, o]))
    for y in range(2*o-1, -1, -1):
        P[:, :, y, o] = mul(P[:, :, y+1, o], inv(U[2, :, :, y, o]))
    for z in range(1, o+1):
        P[:, :, :, o+z] = mul(P[:, :, :, o+z-1], U[3, :, :, :, o+z-1])
        P[:, :, :, o-z] = mul(P[:, :, :, o-z+1], inv(U[3, :, :, :, o-z]))
    close(P[j0, central], wall0["p"])
    X = x[:, None]
    times = 2*np.arange(N)
    offset = t-.5-times[:, None, None]
    phase = .5+np.arctan2(offset, abs(X))/np.pi
    V = U.copy()
    for direction in (0, 1):
        rho = np.sqrt((X+.5*(direction == 0))**2+(offset+.5*(direction == 1))**2)
        eta = np.clip(2.-2*rho/R, 0., 1.)*diff(phase, 1+direction)
        c = np.einsum("lxt,la->xta", eta, wall0["z"])
        b = c[:, :, None, None, :]*wall0["f"][..., None]
        # Increasing x on the left arm points back to the first wall.
        rot = expq(r*b)
        V[direction] = mul(ad(inv(P), rot), U[direction])
        if direction == 0:
            V[0, :j0] = mul(U[0, :j0], ad(inv(P[1:j0+1]), rot[:j0]))
    close(V[1:, j0], act(U[1:, j0], wall0["active"]+t0-o, wall0["g"]))
    close(V[:, :, (0, -1)], U[:, :, (0, -1)])
    close(V[:, (0, -1)], U[:, (0, -1)])
    close(V[:, :, :, -1, o], U[:, :, :, -1, o])
    return V, P


def extension():
    rng = np.random.default_rng(26440)
    R, N = 10, 2
    n, m = 2*R+3, 2*R+5
    U = unit(rng.normal(size=(4, m, n+4*N, n, n, 4)))
    half, p = extend(U, R, N, -.05)
    other, q = extend(half, R, N, .1)
    end, z = extend(U, R, N, .05)
    close(other, end)
    close(p, q)
    close(p, z)
    undo, _ = extend(other, R, N, -.05)
    close(undo, U)
    return m*(n+4*N)*n**2, int((norm(U-half)>1.e-9).sum())


def scales():
    """Exact powers used in the three examples and the dyadic budget checks."""
    for p, a, b in ((400, F(3, 4), F(1, 8)), (6, F(1), F(1, 8)), (6, F(1), F(0))):
        loss = (a-2*b)/p
        norm_rate = b/p
        assert (loss, norm_rate) in ((F(1, 800), F(1, 3200)),
                                     (F(1, 8), F(1, 48)), (F(1, 6), F(0)))
    checks = 0
    for k in (32, 48, 64, 80, 128, 160):
        R = 2**k
        beta = R**6
        for N in (1, 2**(k*3//4), R//16):
            M = k  # use log_2 in the finite budget identities
            L = (R//(4*N)).bit_length()-1
            assert 2**L == R//(4*N)
            for q in (1, k, 2**(k//8)):
                xi = F(q*q*M, N*L**2)
                shift1_sq = F(q*q*R**4*M**2, beta*L)
                shift2_sq = F(q**4*R**2*M**2, N**2*beta*L**3)
                assert shift1_sq <= xi*M/R and shift2_sq == xi**2*L/R**4
                assert F(q*q*(k+1), R*L) <= 2*xi
                fourth = F(q**4*R**6*M**2, N**2*beta*L**4)
                assert fourth == xi**2
                checks += 1
    return checks


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for check in (hodge, lazy, grids, cubes, score, radial, fourier, temporal, seam, coherent,
                  windows, one_arm, powers, angles, face_cost, extension, scales):
        print("BRD", check.__name__, check(), flush=True)
    if "--lean" in sys.argv:
        lean()
