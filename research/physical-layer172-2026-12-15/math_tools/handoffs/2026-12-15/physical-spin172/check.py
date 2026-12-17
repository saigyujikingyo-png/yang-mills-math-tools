"""Independent deterministic finite checks for ES1–100. No Wilson sampling."""
from fractions import Fraction as F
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
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Spin172\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    assert len(results) == 54
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def close(x, y, tol=2e-11):
    if not np.allclose(x, y, atol=tol, rtol=tol):
        raise AssertionError(float(np.max(np.abs(np.asarray(x)-np.asarray(y)))))


def mul(x, y):
    x, y = np.asarray(x), np.asarray(y)
    a = x[..., :1]*y[..., :1]-(x[..., 1:]*y[..., 1:]).sum(-1, keepdims=True)
    b = x[..., :1]*y[..., 1:]+y[..., :1]*x[..., 1:]+np.cross(x[..., 1:], y[..., 1:])
    return np.concatenate((a, b), -1)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def expq(x):
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), x*np.sinc(r/np.pi)), -1)


def logq(x):
    r = np.linalg.norm(x[..., 1:], axis=-1, keepdims=True)
    return x[..., 1:]*np.divide(np.arctan2(r, x[..., :1]), r,
                                 where=r != 0., out=np.ones_like(r))


def fd(fun, n, h=2e-6):
    return np.column_stack([((fun(x)-fun(-x))/(2*h)).ravel() for x in h*np.eye(n)])


def spin(z, s):
    sums = (z[..., ::2, :]+z[..., 1::2, :])*.5
    dif = (z[..., ::2, :]-z[..., 1::2, :])*.5
    turn = np.stack((-dif[..., 1, :], dif[..., 0, :]), -2)
    s = np.asarray(s)[..., None, None]
    u = dif*np.cos(s)+turn*np.sin(s)
    return np.stack((sums+u, sums-u), -2).reshape(z.shape)


def spin_test(rng):
    z = .16*rng.normal(size=(4, 3))
    action = lambda x: 2*np.log(np.sinc(np.linalg.norm(x, axis=-1)/np.pi)).sum()
    for s in (0., .51, -1.5, 2.7, np.pi):
        y = spin(z, s)
        close(spin(y, -s), z)
        close((y*y).sum(), (z*z).sum())
        if s == np.pi:
            close(y, z[[1, 0, 3, 2]])
        def perturb(f):
            a = logq(mul(expq(f.reshape(4, 3)), expq(z)))
            return logq(mul(expq(spin(a, s)), inv(expq(y))))
        jac = fd(perturb, 12)
        sign, ld = np.linalg.slogdet(jac)
        assert sign == 1
        close(ld, action(y)-action(z), 3e-9)
        if s == .51:
            assert abs(ld) > 1.e-7
    print('ES20–22   five SU(2)^4 rotations, 12x12 Haar Jacobians and inverse maps')


def local_test(rng):
    # Both the signed face incidence and the interior star incidence.
    for width in (4, 15, 47, 121):
        for inc in ((1, 1, -1, -1), (1, -1)*4):
            k = len(inc)
            n = 113
            z = rng.normal(size=(n, k, 4, 3))*.015
            t = rng.uniform(.2, np.pi-.2, n)
            h = rng.uniform(-1., 1., (n, k))/width
            incid = lambda v: np.einsum('i,nijk->njk', inc, v)
            d, b = incid(z), incid(h[:, :, None, None]*z)
            j = (spin(b, np.pi/2)-spin(b, -np.pi/2))/2.
            linear = (d*j).sum((1, 2))
            square = lambda v: (incid(v)**2).sum((1, 2))/2.
            for sign in (-1., 1.):
                v = spin(z, sign*(t[:, None]+h))
                err = square(v)-square(z)-sign*linear
                assert (np.abs(err) <= 3*k*(z*z).sum((1, 2, 3))/width**2).all()
                assert (((v*v).sum(-1)**2).sum(-1) <=
                        4*((z*z).sum(-1)**2).sum(-1)).all()
                if k == 4:
                    q = expq(v*np.array(inc)[None, :, None, None])
                    face = mul(mul(q[:, 0], q[:, 1]), mul(q[:, 2], q[:, 3]))
                    true = (1.-face[..., 0]).sum(-1)
                    r = np.linalg.norm(v, axis=-1)
                    assert (abs(true-square(v)) < 8*(r**3).sum((1, 2))).all()
    # Oscillating tangent links in one Abelian SU(2) subgroup, with
    # the two differences in quadrature, produce an area-size signed term.
    beta = 1.e7
    for d in (8, 32, 128, 512):
        x = np.arange(d+1)
        def price(sign):
            angle = x*(np.pi/2+sign*np.pi/d)
            z = np.stack((np.cos(angle), np.sin(angle)), -1)/np.sqrt(2*beta)
            return 4*beta*(np.sin(np.diff(z, axis=0)/2)**2).sum()
        a, b = price(1)-price(0), price(-1)-price(0)
        # Each raw price has Taylor error at most d/(3 beta).
        assert abs(a-d*np.sin(np.pi/d)) <= 2*d/(3*beta)+1.e-10
        assert abs(b+d*np.sin(np.pi/d)) <= 2*d/(3*beta)+1.e-10
        assert a > 3. and abs(a+b) <= 4*d/(3*beta)+1.e-10
    print('ES23–27,60,66   two incidences, two signs, nonabelian faces,'
          ' fixed-sign Wilson counterexample')


def grid(n):
    X = list(product(*(range(k+1) for k in n)))
    inside = [x for x in X if all(0 < u < k for u, k in zip(x, n))]
    g = len(inside)
    idx = dict(zip(inside, range(g)))
    edges = []
    for x in X:
        for i in range(4):
            if x[i] == n[i]:
                continue
            y = x[:i]+(x[i]+1,)+x[i+1:]
            if x in idx or y in idx:
                edges.append((idx.get(x, g), idx.get(y, g)))
    a, b = np.array(edges).T
    T = np.vstack((np.eye(g), np.zeros(g)))
    return a, b, T[b]-T[a], np.array(inside)


def chart(rng):
    for n in ((2,)*4, (3, 2, 3, 2), (3,)*4, (4, 3, 3, 4), (6, 5, 4, 3)):
        a, b, D, x = grid(n)
        e, g = D.shape
        lap = D.T@D
        k = x
        V = np.sqrt(16/math.prod(n))*np.sin(
            np.pi*x[:, None, :]*k[None, :, :]/n).prod(2)
        val = 4*(np.sin(np.pi*k/(2*np.asarray(n)))**2).sum(1)
        close(V.T@V, np.eye(g))
        close(lap@V, V*val)
        B = D@np.linalg.inv(lap)
        close((B*B).sum(1), (((D@V)/val)**2).sum(1))
        assert np.max((B*B).sum(1)) < 1.
        if g > 36:
            continue
        base = expq(.008*rng.normal(size=(e, 3)))
        def gauge(y, h):
            t = expq(np.vstack((h.reshape(g, 3), np.zeros(3))))
            return mul(mul(t[a], y), inv(t[b]))
        def div(y):
            return D.T@logq(y)
        solve = lambda y: -fd(lambda h: div(gauge(y, h)), 3*g)
        m = solve(base)
        L = np.kron(lap, np.eye(3))
        T = np.linalg.cholesky(L)
        invT = np.linalg.inv(T)
        assert np.linalg.norm(invT@(m-L)@invT.T, 2) < .5
        assert np.linalg.slogdet(m)[0] == 1
        assert np.linalg.norm(m-m.T) > 1.e-4
        # The colour-skew linear part has zero trace off the slice as well.
        nz = logq(base)
        ld = lambda a: np.linalg.slogdet(a)[1]
        delta = ld(m)-ld(L)
        assert abs(delta) < 10*(nz*nz).sum()
        small = solve(expq(nz/2))
        half_delta = ld(small)-ld(L)
        assert abs(half_delta) < .32*abs(delta)
        # Basis calculation for -[Z, f_x+f_y]/2 at first order.
        lin = np.empty_like(L)
        for j, h in enumerate(np.eye(3*g)):
            f = np.vstack((h.reshape(g, 3), np.zeros(3)))
            lin[:, j] = (D.T@np.cross(nz, f[a]+f[b])).ravel()
        close(np.trace(np.linalg.solve(L, lin)), 0.)
        target = .002*rng.normal(size=(g, 3))
        for amount in (.003, .018):
            y = gauge(base, amount*rng.normal(size=(g, 3)))
            for _ in range(5):
                f = np.linalg.solve(solve(y), (div(y)-target).ravel())
                y = gauge(y, f)
            close(div(y), target)
            if amount == .003:
                other = y
            else:
                close(y, other)
    print('ES6–7,52–54   five Dirichlet spectra and covariances,'
          ' four off-slice Jacobians, two-start inversion')


def radial():
    # For the 2^4-edge-length box there is a single interior vertex.
    # Flat input gives u=-8 log h and det M=8^3(theta/sin theta)^2.
    t, w = np.polynomial.legendre.leggauss(320)
    for beta in (.15, 1., 5., 100.):
        cap = .54
        theta, wt = (t+1)*cap/2, w*cap/2
        z = (theta/cap)**4
        cutoff = np.where(z <= .25, 1., np.exp(-((z-.25).clip(0)/(1-z))**3))
        h0 = 1/(2*np.pi**2)
        radial_haar = 4*np.pi*h0*np.sin(theta)**2
        m = 8**3/np.sinc(theta/np.pi)**2
        density = (beta/(2*np.pi))**1.5*np.exp(-beta*(8*theta)**2/2)
        q = cutoff/h0*m*density
        ok = wt@(radial_haar*q)
        gauss = wt@(8*4*np.pi*(8*theta)**2*cutoff*density)
        close(ok, gauss)
        assert -1.e-10 < ok < 1.+1.e-10
        wrong = wt@(radial_haar*cutoff/h0*8**3*density)
        if beta == .15:
            assert ok < .7 and ok-wrong > .002
    # The inverse fourth moment diverges logarithmically. In four dimensions
    # the radial factor after the negative fourth power is exp(-r²/2)/(2r).
    def trunc(a):
        lo = math.log(a)
        r = np.exp((1-t)*lo/2)
        return -.25*lo*(w@np.exp(-r*r/2))
    close(trunc(1.e-12)-trunc(1.e-6), 3*math.log(10))
    print('ES8,51,59   exact radial density against Gaussian integral,'
          ' missing determinant and critical logarithm')


def walls(rng):
    # Exhaust all free-site frame values in the quaternion group Q8 on a
    # four-site cycle. Sites 0 and 2 are the boundary, 1 exchanged, 3 fixed.
    Q = np.vstack((np.eye(4), -np.eye(4)))
    E = np.array([[0, 1], [1, 2], [2, 3], [3, 0], [0, 2]])
    def act(h, u):
        return mul(mul(h[..., E[:, 0], :], u), inv(h[..., E[:, 1], :]))
    def cost(u):
        return ((1.+.32*((u-Q[0])**2).sum(-1))**2).sum((-1, -2))
    Y = Q[rng.integers(8, size=(2, len(E)))]
    gauges = Q[np.array(list(product(range(8), repeat=4)))]
    fixed = Q[rng.integers(8, size=(2, 4))]
    G = np.broadcast_to(fixed, (len(gauges), 2, 4, 4)).copy()
    G[:, :, 1] = gauges[:, :2]
    G[:, :, 3] = gauges[:, 2:]
    def preimage(h):
        z = act(h, Y)
        z[..., :, :2, :] = z[..., ::-1, :2, :].copy()
        # Also alter a mixed edge with both endpoints in the boundary.
        z[..., 0, 4, :] = mul(Q[2], z[..., 0, 4, :])
        return act(inv(h), z)
    ref = preimage(fixed)
    X = preimage(G)
    v = np.broadcast_to(Q[0], G.shape).copy()
    v[:, :, 1] = mul(mul(inv(G[:, :, 1]), G[:, ::-1, 1]),
                     mul(inv(fixed[::-1, 1]), fixed[:, 1]))
    close(X, act(v, ref))
    k = mul(G, v)
    close(act(G, X), act(k, ref))
    assert len(np.unique(k.reshape(len(k), -1), axis=0)) == 8**4
    sums = []
    for j in range(2):
        u = act(gauges, ref[j])
        weights = np.exp(-((1.+.32*((u-Q[0])**2).sum(-1))**2).sum(1))
        cond = weights.reshape((8,)*4).mean((1, 3))
        sums.append((weights.mean(), cond.max()/weights.mean()))
    mass = np.exp(-cost(act(G, X))).mean()/(sums[0][0]*sums[1][0])
    assert 0 < mass <= sums[0][1]*sums[1][1]+1.e-12
    # ES42: distinct noncommuting frames on every site.
    v = expq(.9*rng.normal(size=(2, 4, 3)))
    u = mul(inv(v[0]), v[1])
    u[::2] = Q[0]
    xy = np.stack((act(u, Y[1]), act(inv(u), Y[0])))
    h = np.stack((mul(v[1], inv(u)), mul(v[0], u)))
    close(act(v, xy), act(h, Y)[::-1])
    close(h[:, ::2], v[::-1, ::2])
    close(h[:, 1::2], v[:, 1::2])
    print('ES34–35,42   all 4096 free Q8 frames, fixed-output integral,'
          ' exact terminal ungauging')


def geometry(rng):
    shape = (18, 24, 24, 24)
    i = np.indices(shape, sparse=True)
    d = 2
    # Wrapped first slab, then an unfinished child, plus one fractional site.
    f = np.broadcast_to((i[0] >= 13) | (i[0] < 2), shape).astype(float)
    f[2:13, 2:11, :, :] = 1.
    f[2, 11, 5, 3] = .57
    y = f.copy()
    for a in range(4):
        y = sum(np.roll(y, j, a) for j in range(-d, d+1))/(2*d+1)
    bounds = np.zeros(shape, dtype=bool)
    for a in range(4):
        assert np.max(abs(y-np.roll(y, 1, a))) <= 1/(2*d+1)+1.e-12
        bounds |= f != np.roll(f, 1, a)
    for a in range(4):
        bounds = np.logical_or.reduce([np.roll(bounds, j, a) for j in range(-d, d+1)])
    assert np.all(bounds[(y > 1.e-12) & (y < 1-1.e-12)])
    # Verify that distinct-owner faces touch a wall. Cover a torus with
    # offset, nonuniform coordinate meshes; each edge has one owner.
    cuts = [[1, 7, 13], [2, 8, 13, 19], [1, 6, 13, 19], [0, 7, 12, 18]]
    box = np.zeros(shape, dtype=np.int64)
    wall = np.zeros(shape, dtype=bool)
    for a, xx in enumerate(cuts):
        box = 5*box + np.searchsorted(xx, i[a], side='right') % len(xx)
        wall |= np.isin(i[a], xx)
    owner = []
    for a in range(4):
        # Box at start for half-open meshes contains the entire unit edge.
        owner.append(box.copy())
        assert np.all(np.roll(wall, -1, a)[box != np.roll(box, -1, a)])
    l = rng.integers(0, 2, size=int(box.max())+1)
    for a, b in product(range(4), repeat=2):
        if a >= b:
            continue
        labels = np.stack((l[owner[a]], np.roll(l[owner[b]], -1, a),
                           np.roll(l[owner[a]], -1, b), l[owner[b]]))
        mixed = np.max(labels, axis=0) != np.min(labels, axis=0)
        assert np.all((wall | np.roll(wall, -1, a) | np.roll(wall, -1, b))[mixed])
    # Exact Rademacher mgf and simultaneous cut prices.
    c = rng.normal(size=11)
    signs = np.array(list(product((-1., 1.), repeat=len(c))))
    close(((signs@c)**2).mean(), c@c)
    assert np.exp(.45*(signs@c)).mean() <= np.exp(.45**2*(c@c)/2)
    for N in (128, 512, 1024):
        w = rng.exponential(size=N)
        p = (w**(4/3)).sum()**.75*N**.25
        ok = np.ones(N, dtype=bool)
        for s in (1, 4, 12):
            cost = sum(np.roll(w, j) for j in range(-s, s+1))
            close(cost.sum(), w.sum()*(2*s+1))
            ok &= cost <= 8*(2*s+1)*p/N
        assert np.mean(ok) >= .625
    print('ES17–19,24,62–66   torus and mixed-owner faces, 2048 signs, three cut widths')


def gibbs(rng):
    # A single mixed interior point between two length-two segments.
    # Each cell-boundary gauge is fixed at the identity of Q8. R is
    # 512 times 2**(-(1 + distance^2/2)^2) in the unframed identity field.
    Q = np.vstack((np.eye(4), -np.eye(4))).astype(np.int64)
    R = np.array([1, 32, 256])[1+Q@Q.T]
    V = R@R
    D = V@V
    # Four links. First two untouched, last two exchanged. At the
    # mixed vertex use A,B; both other interior frames are free.
    ratio = sum(F(int(V[0, a]*V[0, b]), int(D[a, b]))**2
                for a, b in product(range(8), repeat=2))
    assert ratio == F(36501616272883305594392404489970421893006129,
                      19681713638782808064478333690409386878211250)
    assert F(18, 10) < ratio < 2
    frames = np.array(list(product(range(8), repeat=4)))
    def value(h):
        return np.array([1, 32, 256])[1+h[..., 0].astype(int)]
    def edge(g, U):
        return mul(mul(g[..., :-1, :], U), inv(g[..., 1:, :]))
    for a, b in ((0, 1), (1, 4), (1, 2), (5, 5), (7, 3)):
        h = np.zeros((len(frames), 2, 5), dtype=np.int64)
        h[:, :, 2] = [a, b]
        h[:, :, 1] = frames[:, :2]
        h[:, :, 3] = frames[:, 2:]
        g = Q[h]
        z = edge(g, Q[0])
        z[:, :, 2:] = z[:, ::-1, 2:].copy()
        U = edge(inv(g), z)
        num = value(edge(g, U)).astype(float).prod(-1)
        # For any interior frame, conditional normalizer is the matrix
        # product along this path divided by the three free-site volumes.
        for i in rng.choice(len(h), 8, replace=False):
            for j in range(2):
                T = np.eye(8, dtype=np.int64)
                for u in U[i, j]:
                    T = T@value(mul(mul(Q[:, None], u), inv(Q[None])))
                assert T[0, 0] == D[a, b]
        out = np.prod(num * (8**3/D[a, b]), axis=1)
        close(out.mean(), (8.*V[0, a]*V[0, b]/D[a, b])**2)
    # ES79: the degree-one projection in a four-dimensional cube.
    # At every dyadic scale, the bulk fourth energy has a logarithmic cost.
    for r in (4, 8, 12, 16):
        X = np.moveaxis(np.indices((2*r+1,)*4, dtype=float), 0, -1)-r
        norm = np.linalg.norm(X, axis=-1)
        g = X/np.maximum(norm, 1.)[..., None]
        g[(r,)*4] = np.array([1., 0., 0., 0.])
        wall = np.max(abs(X), axis=-1) == r
        total, boundary = 0., 0.
        for k in range(4):
            cost = (np.diff(g, axis=k)**2).sum(-1)**2
            both = np.take(wall, range(2*r), axis=k) & np.take(wall, range(1, 2*r+1), axis=k)
            total += cost.sum()
            boundary += cost[both].sum()
        assert 0. < total <= 10*r*(1+math.log(r))*boundary
    print('ES77–86   Q8 Gibbs reverse mass %.10f, four radial projections' % float(ratio))


def placement(rng):
    # Check LY6–8,17 local placement covariance at an uncut child.
    # Sum the temporary h over Q8^4, freezing both endpoints.
    Q = np.vstack((np.eye(4), -np.eye(4)))
    vals = Q[np.array(list(product(range(8), repeat=4)))].reshape(-1, 2, 2, 4)
    def edges(g, u):
        return mul(mul(g[..., :-1, :], u), inv(g[..., 1:, :]))
    def law(z, g):
        h = np.broadcast_to(g, (len(vals),)+g.shape).copy()
        h[:, :, 1:3] = vals
        local = ((1+.1*((edges(h, z)-Q[0])**2).sum(-1))**2).sum(1)
        total = local.sum(1)
        tilt = np.exp(-total)
        # A positive smooth choice whose normalizer depends on the whole
        # temporary frame. Every candidate cost uses both copies.
        weights = np.exp(-5.*local/total[:, None])
        choices = weights/weights.sum(1, keepdims=True)
        return tilt.mean(), tilt@choices/tilt.sum()
    for j in range(12):
        g = Q[rng.integers(8, size=(2, 4))]
        Y = Q[rng.integers(8, size=(2, 3))]
        X = edges(inv(g), edges(g, Y)[::-1])
        m, p = law(Y, g)
        n, q = law(X, g)
        close(m, n)
        close(p, q)
        close(p.sum(), 1)
    print('LY6–8,17   12 full exchanges with 4096 temporary Q8 frames each')


def hierarchy(rng):
    for J in range(41):
        a = [F(1, 2)-F(1, 6*2**(J-i)) for i in range(J+1)]
        b = a[0]/2
        assert a[-1] == F(1, 3)
        assert b-a[0] == -b and b <= F(1, 4)
        for u, v in zip(a, a[1:]):
            assert v == 2*u-F(1, 2)
            assert F(4, 3)*(2*b-v)+4*u-2 <= 0
        assert F(8, 3)*b+4*a[-1]-2 <= 0
    for k in range(6, 57):
        delta = F(1, 2**k)
        a, b = F(1, 2)-delta, F(1, 4)-delta
        while a > F(1, 3):
            new = max(F(11, 50), 2*a-F(1, 2))
            assert F(4, 3)*(2*b-new)+4*a-2 <= 0
            a = new
        assert 2*b <= 4*a and b <= 3*a
        assert F(8, 3)*b+4*a-2 <= 0
    # Terminal exponent 0.35 without a further split is too large.
    assert F(8, 3)*F(1, 4)+4*F(35, 100)-2 == F(1, 15)
    # A missing divergence cannot simply be charged by d^2 per wall site.
    for k in (8, 12, 20, 50):
        d, beta = 2.**(3*k), 2.**(12*k)
        t = d**(4/3)
        weight = 1+t+d*d+d*d/np.sqrt(beta)*(1+t)**1.5
        assert (t/d)/(weight/d**2) > d**(1/3)/4.
    for r in range(4, 100):
        n = int(rng.integers(6*r, 30*r))
        hits = np.zeros(n+1, int)
        for off in range(r):
            cuts = list(range(r+off, n-r+1, r))
            assert min(np.diff([0, *cuts, n])) >= r
            assert max(np.diff([0, *cuts, n])) <= 2*r
            hits[cuts] += 1
        assert hits.max() == 1
    # Integrate a subtree at a completely exchanged frame. For every
    # boundary pair, both its local wall placement law and new-wall
    # conditionals have to be included when summing over local choices.
    n = 4
    p = rng.uniform(size=(n, n))
    normalize = lambda x: x / x.sum(-1, keepdims=True)
    law = normalize(rng.uniform(size=(n, n, 3)))
    wall = normalize(rng.uniform(size=(n, n, 3, n)))
    child = rng.uniform(size=(n, n, n))
    mass = np.ones((n, n))
    wrong = mass.copy()
    for i in range(15):
        ok = child+(1-child)*mass[:, :, None]
        score = np.einsum('ijk,ijkl,ijl->ij', law, wall, ok)
        mass = p+(1.-p)*score
        close(mass, 1.)
        # Paying the pointwise upper bound instead of summing this
        # normalized choice even inside an inactive subtree is unsafe.
        wrong = p+(1.-p)*3*wrong
    assert wrong.max() > 1.e5
    print('ES87–100   92 layer families, 96 nested meshes, determinant trace,'
          ' conditional tree and two invalid budgets')


def exponents():
    p, a, b, k, v = F(27, 20), F(1, 80), F(1, 160), F(1, 800), F(1, 80)
    assert p*(1+2*b)+6*a+3*v-F(3, 2) == -F(33, 1600)
    assert 3-4/p == F(1, 27)
    assert min(b-k, a-b, v-b-k) == F(1, 200)
    assert F(4, 3)+F(62, 3)*F(1, 124) == F(3, 2)
    p, a, b = F(4, 3), F(1, 7), F(1, 14)
    assert 3-4/p == 4*a+p*(1+b)-2 == 0
    assert 4*a+p*(1+2*b)-2 > 0  # charging every bad face for d layers fails
    assert F(8, 3)*b-F(2, 3) == -F(10, 21)
    assert max(b-a, a-F(1, 2), -3*a, 1+b-2, 1+b-3, -b) == -F(1, 14)
    for d in (9, 23, 157):
        N = d*d
        assert 1-(1-F(8, N))**4 <= F(32, N)
    # Three physical controls mentioned in the note.
    assert F(2)**6/F(3)**3 == F(64, 27)
    assert (1+F(1, 2))*(1+F(1, 8)) > (1+F(1, 4))**2
    assert all(F(1, 2**(n+1)) < F(1, 2**n) for n in range(12))
    a, b = F(1, 3), F(1, 6)
    assert p*(a+b)-F(2, 3) == 0 and 2*b-a/2 == b
    assert p*b+4*a-2 == -F(4, 9)
    assert max(b-a, a-F(1, 2), -b) == -b
    assert F(3, 4)*160001+2 < 120003
    print('ES16,48,64,67–70,83–86   exact powers and failed thick bad-cell budget')


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    rng = np.random.default_rng(172)
    spin_test(rng)
    local_test(rng)
    chart(rng)
    radial()
    walls(rng)
    geometry(rng)
    exponents()
    gibbs(rng)
    hierarchy(rng)
    placement(rng)
    if '--lean' in sys.argv:
        lean()
    print('PASS finite checks. No Wilson ensemble or continuum inference.')
