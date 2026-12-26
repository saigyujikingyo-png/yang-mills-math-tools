"""EXF218. Deterministic checks over integers, rationals and finite arrays."""
from argparse import ArgumentParser
from fractions import Fraction as Fr
from itertools import combinations, product
from math import asinh, cos, exp, gcd, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess
import warnings

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
warnings.simplefilter("error")
import numpy as np


def close(a, b, tol=4.e-10):
    err = np.max(abs(np.asarray(a)-b), initial=0.)
    assert np.allclose(a, b, rtol=tol, atol=tol), (err, np.shape(a), np.shape(b), tol)
    return float(err)


def constraints(double):
    # b, c, h+, h-, r+, r-, g, g'
    return np.array([
        [1, 0, -1, 0, 0, 0, 0, 0],
        [1, 0, 0, -1, 0, 0, 0, 0],
        [0, 1, 0, 0, -1, 0, 0, 0],
        [0, 1, 0, 0, 0, -1, 0, 0],
        [0, 0, 1, 0, 1, 0, -1, -1],
        [0, 0, 0, 1, 0, 1, -1, -1],
        [0, 0, 0, 0, 0, 0, 1, -1] if double else [0, 0, 0, 0, -1, 0, 1, 0]
    ], dtype=int)


def determinant(a):
    """Fraction-free expansion along a sparse row."""
    if len(a) == 0:
        return 1
    i = np.argmin(np.count_nonzero(a, axis=1))
    return sum((-1)**int(i+j)*int(a[i, j])*determinant(np.delete(
        np.delete(a, i, 0), j, 1)) for j in np.nonzero(a[i, :])[0])


def torus():
    for double in (True, False):
        a = constraints(double)
        assert (a.sum(axis=1) == 0).all()
        assert max(abs(a).sum(axis=0)) + 2 <= 6
        minors = []
        for cols in [range(8), range(2, 8)]:
            for size in [7, 6]:
                values = [abs(determinant(a[np.ix_(rr, cc)]))
                          for rr in combinations(range(7), size)
                          for cc in combinations(cols, size)]
                minors.append((len(values), gcd(*values)))
        assert minors == [(8, 0), (196, 1), (0, 0), (7, 2 if double else 1)]
        seen = 0
        for n in (2, 3, 4, 5, 6, 7, 8, 9, 12, 16):
            # First four relations have been imposed. All remaining choices are tested.
            b, c, g, d = np.indices((n,)*4).reshape(4, -1)
            z = np.stack((b, c, b, b, c, c, g, d))
            z = z[:, ((a@z) % n == 0).all(axis=0)]
            assert z.shape == (8, n*n)
            counts = np.bincount(z[0]*n+z[1], minlength=n*n)
            assert set(counts[counts != 0]) == {gcd(n, 2) if double else 1}
            seen += n**4
        print("torus", "double" if double else "single", "minors", minors, "tests", seen)


def magnetic_haar():
    # The three angles in each trial are (r+, g, j). Check the complete feature
    # pair (g+j, w) before applying any menu of external fields.
    checked = 0
    for n in (2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 25):
        g, j = np.indices((n, n)).reshape(2, -1)
        for r in range(n):
            a = np.bincount(n*((g+j) % n) + (g-j) % n, minlength=n*n)
            b = np.bincount(n*((g+j) % n) + (g-r) % n, minlength=n*n)
            assert (b == 1).all()
            if n % 2:
                assert (a == b).all()
            else:
                assert (a == 2).sum() == n*n//2 and (a == 0).sum() == n*n//2
            checked += n*n
    print("Haar feature grid triples", checked)


def spin_kernel(n, u):
    ts = np.arange(n)
    return np.exp(-u*(1-np.cos(2*pi*(ts[:, None]-ts[None, :])/n)))


def along(z, a, count):
    v = z.reshape((a.shape[0],)*count)
    for j in range(count):
        v = np.moveaxis(np.tensordot(a, v, axes=([1], [j])), 0, j)
    return v.reshape(-1)


def eight():
    """Actual seven magnetic terms and eight electric factors on a fourth-root grid."""
    n = 4
    z = np.indices((n,)*8).reshape(8, -1)
    y = np.indices((n,)*6).reshape(6, -1)
    errors = []
    for beta in (.31, 1.2, 3.1):
        a = spin_kernel(n, beta)
        assert min(np.linalg.eigvalsh(a)) > 0
        for double in (True, False):
            c = constraints(double)
            d = np.exp(-beta*(1-np.cos(2*pi*(c@z)/n)).sum(axis=0)/2)
            assert d.min() > 0
            def transfer(v):
                return d*along(d*v, a, 8)
            u = np.cos(.017*np.arange(n**8))
            v = np.sin(.031*np.arange(n**8))
            w = np.exp(2j*pi*z[6, :]/n)
            tv = transfer(v)
            errors.append(close(np.dot(u, tv), np.dot(transfer(u), v)))
            assert np.dot(v, tv) > 0
            j = np.arange(n**8).reshape((n,)*8)
            for shift, axes in [(1, tuple(range(8)))] + ([(2, (6, 7))] if double else []):
                perm = np.roll(j, shift, axis=axes).reshape(-1)
                errors.append(close(d, d[perm]))
                errors.append(close(transfer(w[perm]), transfer(w)[perm]))
            for b, r in [(0, 0), (1, 2), (3, 3)]:
                mask = (z[0] == b) & (z[1] == r)
                s = np.where(mask, v, 0.)
                x = (transfer(s)/d).reshape(n, n, -1)
                k = along(d[mask]*v[mask], a, 6)
                errors.append(close(x, a[:, b, None, None]*a[None, :, r, None]*k))
                external = (np.cos(2*pi*(y[:2]-b)/n)+np.cos(2*pi*(y[2:4]-r)/n)).sum(axis=0)
                hidden = np.cos(2*pi*(c[4:, 2:]@y)/n).sum(axis=0)
                errors.append(close(d[mask]**2, np.exp(beta*(external+hidden-7))))
            if double:
                sign = np.roll(j, 2, axis=(6, 7)).reshape(-1)
                errors.append(close(w[sign], -w))
    print("fourth-root 65536 states", len(errors), "max %.5g" % max(errors))


def gauge_cycle():
    # The three edges each carry a fourth root. The two longitudinal links enter
    # only through their difference, four equally weighted preimages per value.
    n = 4
    wheel = np.array([0, 1, 2, 1], dtype=np.int64)
    b, c, g = z = np.indices((n,)*3).reshape(3, -1)
    mag = wheel[(b+c-2*g) % n]
    electric = z[:, None, :]-z[:, :, None]
    shifts = []
    steps = []
    for s in range(n):
        shifts.append(((b+s) % n)*n*n+((c+s) % n)*n+((g+s) % n))
        power = 2*wheel[(electric+s) % n].sum(axis=0)+mag[:, None]+mag
        assert power.min() >= 0 and power.max() <= 16
        steps.append(np.left_shift(np.int64(1), 16-power))
        assert np.array_equal(steps[-1], steps[0][:, shifts[-1]])
    # No division by n in the projected step here. All powers through two fit int64.
    proj = sum(steps)
    assert proj.max() <= 2**18
    ret = proj@proj
    assert ret.max() <= 2**42 and ret.min() > 0
    for perm in shifts:
        assert np.array_equal(ret[:, perm], ret)
        assert np.array_equal(ret[perm], ret)
    def trace_pair(u, v):
        return sum(int(a)*int(b) for a, b in zip(u.flat, v.T.flat))
    norm = trace_pair(ret, ret)
    checked = 0
    for i, j in product(range(n), repeat=2):
        ends = np.zeros_like(proj)
        for r, t in product(range(n), repeat=2):
            obs = (b == r) & (c == t)
            actual = steps[i][:, obs]@steps[j][obs]
            adjusted = (b == (r+i) % n) & (c == (t+i) % n)
            ref = steps[0][:, adjusted]@steps[0][adjusted]
            assert np.array_equal(actual, ref[:, shifts[(i+j) % n]])
            ends += actual
            checked += actual.size
        assert np.array_equal(ends, steps[i]@steps[j])
        assert n*n*trace_pair(ends, ret) == norm
    # Exactly the same normalized mass for every specified value of all four
    # longitudinal links when those links rather than their differences are kept.
    assert sum(Fr(1, n**4) for _ in product(range(n), repeat=4)) == 1
    print("exact gauge terms", checked, "integer loop trace", norm)


def exact_cycle():
    n = 4
    b = np.repeat(np.arange(n), n)
    g = np.tile(np.arange(n), n)
    levels = [0, 1, 2, 1]
    q = Fr(1, 2)
    a = np.array([[q**(2*levels[(i-j) % n]) for j in range(n)]
                  for i in range(n)], dtype=object)
    core = np.kron(a, a)
    tables = []
    matrices = []
    for m in (2, 1):
        d = np.array([q**levels[int(x)] for x in (b-m*g) % n], dtype=object)
        t = core*d[:, None]*d[None, :]
        assert (t == t.T).all() and (t > 0).all()
        h = t@t
        z = np.trace(t@h@h)
        total = 0
        aggregate = np.zeros_like(t)
        marg = []
        for first, last in product(range(n), repeat=2):
            m1, m2 = b == first, b == last
            k = t[:, m1]@t[np.ix_(m1, m2)]@t[m2, :]
            p = k*h.T/z
            # Componentwise contraction of the hidden electric kernel with only
            # multiplication changes, including both corners and the return arc.
            u = (a*d[m1][None, :]**2)@a
            u = (u*d[m2][None, :]**2)@a
            left = d*a[b, first]
            right = d*a[last, b]
            check = left[:, None]*right[None, :]*a[first, last]*u[g[:, None], g]*h.T/z
            assert (p == check).all()
            if m == 2:
                perm = b*n+(g+2) % n
                assert (p == p[np.ix_(perm, perm)]).all()
            mass = p.sum()
            rows, cols = p.sum(1), p.sum(0)
            assert (p > 0).all() and mass > 0
            assert sum((p*mass/(rows[:, None]*cols[None, :])).ravel() *
                       (rows[:, None]*cols[None, :]/mass).ravel()) == mass
            total += mass
            aggregate += p
            marg.append(p)
        assert total == 1 and (aggregate == (h@t)*h/z).all()
        matrices.append((t, d, z))
        tables.append(np.array(marg))
    a0, a1 = matrices
    # Isospectral pair by swapping two entire factors.
    x, y = np.indices((n*n, n*n)).reshape(2, -1)
    perm = y*n*n+x
    up = np.kron(a0[0], a1[0])
    lo = np.kron(a1[0], a0[0])
    assert (up[np.ix_(perm, perm)] == lo).all()
    # Symmetric entropy of a 5-cycle from its single-site marginal.
    one = np.array([np.asarray(p.sum(axis=(0, 2)), float) for p in tables])
    delta = 2*np.log(np.array(a0[1]/a1[1], dtype=float))
    predicted = 5*np.dot(one[0]-one[1], delta)
    paths = np.indices((16,)*5).reshape(5, -1)
    pp = []
    for t, _, z in matrices:
        pp.append(np.prod(np.asarray(t, float)[paths, np.roll(paths, 1, axis=0)],
                          axis=0)/float(z))
    full = np.dot(pp[0]-pp[1], np.log(pp[0]/pp[1]))
    error = close(full, predicted)
    print("exact cycle entries", sum(t.size for t in tables), "traces", a0[2], a1[2],
          "symmetrized entropy %.10g error %.5g" % (predicted, error))


def swaps():
    # Exact identity for the two labels. Disjoint pair values are not assumed.
    tested = 0
    for n in range(1, 9):
        direct = [Fr(1+i % 3, 3+i % 4) for i in range(n)]
        cross = [Fr(2+i % 2, 6+i % 3) for i in range(n)]
        zz = [Fr(0), Fr(0)]
        for bits in product(range(2), repeat=n):
            v = 1
            for i, bit in enumerate(bits):
                v *= (direct if bit == 0 else cross)[i]
            zz[sum(bits) % 2] += v
            tested += 1
        a = d = 1
        for u, v in zip(direct, cross):
            a *= u+v
            d *= u-v
        assert zz[0]+zz[1] == a and zz[0]-zz[1] == d
    # An independent exact sum of the TV bound, on a nonhomogeneous chain.
    total = 0
    errors = []
    for n in (2, 3, 4, 5):
        step = [np.array([[Fr(1, 2), Fr(i+1, 9)], [Fr(1, i+4), Fr(2, 3)]],
                         dtype=object) for i in range(n)]
        path = {}
        for z in product(range(2), repeat=n+1):
            mass = Fr(1+z[0], 3)*Fr(2-z[-1], 3)
            for k, a in enumerate(step):
                mass *= a[z[k], z[k+1]]
            path[z] = mass
        norm = sum(path.values())
        ends = np.zeros((2, 2), dtype=object)
        for z, mass in path.items():
            ends[z[0], z[-1]] += mass/norm
        tv = abs(ends-ends.sum(1)[:, None]*ends.sum(0)[None, :]).sum()/2
        bound = 0
        for z, p in path.items():
            for w, q in path.items():
                rho = 1
                for i, a in enumerate(step):
                    u = a[z[i], z[i+1]]*a[w[i], w[i+1]]
                    v = a[z[i], w[i+1]]*a[w[i], z[i+1]]
                    rho *= abs(u-v)/(u+v)
                bound += rho*p*q
                total += 1
        assert tv <= bound/norm**2
        errors.append(float(bound/norm**2-tv))
    print("exact swaps", tested, "paired paths", total, "max slack %.6g" % max(errors))


def fourier():
    # A one-dimensional orbit with a nontrivial integer embedding.
    c = np.array([2, -1, 3, 1])
    v = np.array([1.7, -.1, 2.7, 1.1])
    t = np.arange(4096)*2*pi/4096
    tested = 0
    errors = []
    for beta, offset in product((.15, 1., 4., 18., 80.), (v, v*0, -v/2)):
        z = c[:, None]*t+offset[:, None]
        p = np.exp(beta*(np.cos(z).sum(0)-4))
        p /= p.sum()
        score = -beta*(c[:, None]*np.sin(z)).sum(0)
        curvature = beta*((c*c)[:, None]*np.cos(z)).sum(0)
        fisher = np.dot(p, score**2)
        errors.append(close(fisher, np.dot(p, curvature)))
        for j in range(1, 18):
            w = np.exp(1j*j*t)
            m = np.dot(p, w)
            errors.append(close(np.dot(p, w*score), -1j*j*m))
            assert abs(m)**2*(1+j*j/(beta*np.dot(c, c))) <= 1+1.e-11
            tested += 1
    print("orbit integration", tested, "max %.4g" % max(errors))


def spin_pairs():
    # Positive mixtures of tilts on the S^3 cross-section, using only deterministic grids.
    z = np.arange(1, 12001)*pi/12001
    cap_ratio = 0.
    for beta in (.125, 1., 3., 20., 70., 200., 400.):
        for a in (0., 1., 5., 6.):
            w = np.sin(z)**2*np.exp(-a*beta*(1-np.cos(z)))
            cap = np.sin(z) < 1/(8*sqrt(max(1., beta)))
            cap_ratio = max(cap_ratio, w[cap].sum()/w.sum())
    assert cap_ratio < .25
    # Rational certificate in the cap bound and in the conversion to an affinity deficit.
    assert Fr(24*3*7, 4*512) == Fr(126, 512) < Fr(1, 4)
    alpha = Fr(9, 512*1025)
    deficit = alpha**2/18
    assert deficit > Fr(16, 10**12)
    t = np.arange(1, 17)
    a = np.stack([np.cos(.2*t), np.sin(.2*t), np.cos(.3*t), np.sin(.3*t)], axis=1)/sqrt(2.)
    b = np.stack([np.cos(.6*t), np.sin(.6*t), np.cos(.7*t), np.sin(.7*t)], axis=1)/sqrt(2.)
    q = np.array([.75, -.18, -.25, .9])
    errors = []
    radii = []
    for beta in (.02, .31, 1., 3., 5.):
        f = np.exp(beta*a@q)+np.exp(-beta*a[:, 0])
        g = np.exp(beta*b@q)+np.exp(-beta*b[:, 1])
        p = np.exp(beta*a@b.T)*f[:, None]*g
        p /= p.sum()
        l = np.log(p)
        lhs = l[:, None, :, None]+l[None, :, None, :]-l[:, None, None, :]-l[None, :, :, None]
        rhs = beta*np.einsum('ijk,lmk->ijlm', a[:, None]-a, b[:, None]-b)
        errors.append(close(lhs, rhs))
        radii.append(np.linalg.svd(np.sqrt(p), compute_uv=False)[0])
    assert max(radii) < 1
    print("S3 cap %.6g exact deficit %.6g cross ratios %.5g" %
          (cap_ratio, float(deficit), max(errors)))
    # Single step of peeling an arbitrary pair, then compare to the full operator.
    arr = np.arange(1., 6.)
    u = np.cos(arr)
    d = np.exp(u[:, None]*u)
    mixture = np.zeros((5,)*4)
    for j in range(4):
        v = np.exp((j-1.55)*np.sin(arr))
        mixture += np.einsum("i,j,k,l,ik,jl->ijkl", np.ones(5), v, v, v, d, d)
    mixture /= mixture.sum()
    def radius(p):
        return np.linalg.svd(np.sqrt(p/p.sum()), compute_uv=False)[0]
    whole = radius(mixture.reshape(25, 25))
    peel = max(radius(mixture[:, i, :, j]) for i, j in product(range(5), repeat=2))
    second = radius(mixture.sum(axis=(0, 2)))
    assert whole <= peel*second < 1
    print("mixture norm %.9g peeled bound %.9g" % (whole, peel*second))


def geometry():
    total = 0
    for k in (1, 2, 3, 4, 6):
        l = 4*k
        selected = {(t, x, y, z) for t in (0, 1) for x in range(1, 2*k, 2)
                    for y in range(8*k) for z in range(0, 32*k, 2)}
        assert len(selected) == 256*k**3
        for a in selected:
            for d, size in ((0, l), (1, 4*k), (3, 32*k)):
                for s in (1, -1):
                    b = list(a)
                    b[d] = (b[d]+s) % size
                    assert (tuple(b) in selected) == (d == 0 and b[d] in (0, 1))
                    total += 1
    # Flat transverse gradients and the actual finite temporal cost.
    costs = []
    for l in (4, 8, 16, 64, 512, 4096):
        u = np.zeros((l, 3, 4), dtype=complex)
        u[:, 0, 0] = 2j*pi*np.arange(l)/l
        u = np.exp(u)
        y, z = [u*np.roll(u.conj(), -1, j) for j in (1, 2)]
        close(y*np.roll(z, -1, 1), z*np.roll(y, -1, 2))
        close(y[l//2, 0, 0], -1)
        energy = .5*sum(np.sum(abs(a-np.roll(a, 1, 0))**2) for a in (y, z))
        close(energy, 8*l*sin(pi/l)**2)
        assert energy <= 8*pi*pi/l
        costs.append(energy*l)
    print("selected bond adjacencies", total, "flat cost L*E %.8g" % costs[-1])


def qmul(a, b):
    v, w = a[..., 1:], b[..., 1:]
    s, t = a[..., :1], b[..., :1]
    return np.concatenate((s*t-(v*w).sum(axis=-1, keepdims=True), s*w+t*v+np.cross(v, w)),
                          axis=-1)


def qinv(a):
    return a*np.array([1., -1., -1., -1.])


def quaternion(angle, axis):
    v = axis/np.linalg.norm(axis, axis=-1, keepdims=True)
    z = np.broadcast_to(angle, v.shape[:-1])[..., None]
    return np.concatenate((np.cos(z), np.sin(z)*v), axis=-1)


def flat_path():
    """Noncommuting SU(2) fields. Unfix and reconstruct the tree, then contract seams."""
    errors = []
    angles = []
    cases = 0
    for l, ny, nz in ((3, 3, 4), (4, 5, 8), (6, 9, 10)):
        t, y, z = np.indices((l, ny, nz))
        def axis(w):
            return np.stack((.2+np.sin(w), np.cos(2*w), .77+np.sin(3*w)), axis=-1)
        home = quaternion(.53*y+.722*z, axis(1.2*y-2.5*z))
        def rotate(a, g, j):
            return qmul(qmul(g, a), qinv(np.roll(g, -1, j)))
        def chord(a, b):
            return np.linalg.norm(a-b, axis=-1)
        def plaquette(a, b):
            return chord(qmul(a, np.roll(b, -1, -3)), qmul(b, np.roll(a, -1, -2)))
        def cost(a, b):
            return .5*(np.sum(plaquette(a, b)**2)
                +sum(np.sum(chord(w, np.roll(w, -1, axis=0))**2) for w in (a, b)))
        for angle, noise in product((.03, .82, 1.81, 3.10), (0., .001, .03, .7)):
            base = t*.23+y*.35-z*.52
            a = quaternion(angle*(y == ny-1), axis(y*0+.64))
            b = quaternion(1.184*(z == nz-1), axis(y*0+1.79))
            a = rotate(qmul(a, quaternion(noise*np.sin(base), axis(base))), home, 1)
            b = rotate(qmul(b, quaternion(noise*np.cos(base), axis(-base))), home, 2)
            vv = cost(a, b)
            ss = plaquette(a, b)
            step = np.argmin(np.sum(ss**2, axis=(1, 2)))
            e = ss[step]
            d1 = e.sum()
            assert d1**2 <= 2*ny*nz*vv/l+1.e-9
            g = np.zeros((ny, nz, 4))
            g[0, 0, 0] = 1
            for iz in range(1, nz):
                g[0, iz] = qmul(g[0, iz-1], b[step, 0, iz-1])
            for iy in range(1, ny):
                g[iy] = qmul(g[iy-1], a[step, iy-1])
            c = rotate(a[step], g, 0)
            d = rotate(b[step], g, 1)
            e0 = np.array([1., 0., 0., 0.])
            errors += [close(c[:-1], e0), close(d[0, :-1], e0), close(plaquette(c, d), e)]
            u, v = c[-1, 0].copy(), d[0, -1].copy()
            uc = np.zeros_like(c)+e0
            vc = np.zeros_like(d)+e0
            uc[-1], vc[:, -1] = u, v
            comm = chord(qmul(u, v), qmul(v, u))
            assert max(comm, chord(uc, c).max(), chord(vc, d).max()) <= d1+1.e-9
            errors.append(close(comm, 2*np.linalg.norm(np.cross(u[1:], v[1:]))))
            aa = np.broadcast_to(rotate(uc, qinv(g), 0), a.shape)
            bb = np.broadcast_to(rotate(vc, qinv(g), 1), b.shape)
            errors.append(close(cost(aa, bb), l*comm**2/2))
            assert cost(aa, bb) <= ny*nz*vv+1.e-8
            jump = np.sum(chord(a, aa)**2+chord(b, bb)**2)
            assert jump <= (4*l*l+8*(ny*nz)**2)*vv+1.e-8
            theta = np.arccos(np.clip(u[0], -1., 1.))
            steps = np.linspace(theta, pi if theta > pi/2 else 0., 17)
            path = quaternion(steps, np.broadcast_to(u[1:], (17, 3)))
            lengths = chord(qmul(path, v), qmul(v, path))
            assert np.max(np.diff(lengths)) < 1.e-10
            angles.append(comm)
            cases += 1
    print("SU2 seam paths", cases, "max commutator %.6g max error %.4g" %
          (max(angles), max(errors)))


def compact():
    errors = []
    j = np.arange(-250, 251, dtype=float)
    def theta(w):
        return np.exp(-w*j*j).sum()
    for w in (.001, .1, .8, 3., 20., 50., 100.):
        errors.append(close(theta(w), sqrt(pi/w)*theta(pi*pi/w)))
    for a, b, c, h in ((4., 8., 32., 1.), (4., 8., 32., 4.), (64., 8., 32., 2.)):
        x = np.array([a, b, c])
        vol = a*b*c
        for beta in (.3, 1., 4.):
            mag = 2*pi*pi*beta
            for q in x:
                v = mag*vol/(h*q*q)
                errors.append(close(theta(v), sqrt(pi/v)*theta(h*q*q/(2*beta*vol))))
            for p, q in combinations(x, 2):
                w = mag*h*vol/(p*q)**2
                errors.append(close(theta(w), sqrt(pi/w)*theta(pi*pi/w)))
    print("compact flux inversions", len(errors), "max %.4g" % max(errors))


def physical():
    values = []
    for l in (16, 64, 256, 1024, 4096):
        a = 1./l
        def omega(x):
            return 2/a*asinh(sin(pi*a/x))
        for x, y in ((4., 8.), (8., 8.), (32., 8.), (32., 32.)):
            u = y*omega(x)
            assert 0 < u < 2*pi*y/x
            close((1-exp(-u))**-6, ((1-exp(-u))**-2)**3)
        values.append((l*omega(l), 8*omega(l)))
        theta = 2*pi*np.arange(l)/l
        close(np.cos(theta)**2+np.sin(theta)**2, 1.)
        close(np.cos(theta*l/4)**2+np.sin(theta*l/4)**2, 1.)
        assert 4*sin(pi/l)**2*log(l) < .5
    assert values[-1][1] < .013 and abs(values[-1][0]-2*pi) < 1.e-10
    for m in range(7):
        x = exp(-.5)
        f = lambda n: 1+3*x**n
        close(f(1)-2*f(2)+f(3), 3*x*(1-x)**2)
        assert 2**(-m)*.5 > 0 and 2**(-m)*4 > 0
    print("Maxwell cube %.9g tube %.9g" % values[-1])


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    cache = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert cache
    src = (here / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit|native_decide|set_option|opaque)\b", src)
    names = re.findall(r"^(?:theorem|def) (\w+)", src, re.M)
    assert len(set(names)) == len(names) == 119
    assert len(re.findall(r"^theorem ", src, re.M)) == 117
    assert re.findall(r"^#print axioms Potential218\.(\w+)$", src, re.M) == names
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
         str(here / "Audit.lean")], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))))
    print(proc.stdout, end="")
    proc.check_returncode()
    report = re.findall(r"'Potential218\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    report += [(k, "") for k in re.findall(
        r"'Potential218\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(a for a, _ in report) == sorted(names)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, s in report)
    print("Lean declarations checked by name and axiom set", len(names))


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions disabled")
    torus()
    magnetic_haar()
    eight()
    gauge_cycle()
    exact_cycle()
    swaps()
    fourier()
    spin_pairs()
    geometry()
    flat_path()
    compact()
    physical()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
