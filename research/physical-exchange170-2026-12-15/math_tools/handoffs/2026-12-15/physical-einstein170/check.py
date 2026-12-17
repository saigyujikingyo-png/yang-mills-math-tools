"""Finite offline checks for EZ1--77. Python 3, NumPy. No Wilson ensembles."""
from pathlib import Path
from itertools import product
from fractions import Fraction as Fr
import math
import os
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libraries = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libraries:
        raise RuntimeError("Read-only Mathlib cache required for --lean.")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2',
                           '-DwarningAsError=true', str(here / 'Audit.lean')],
                          env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True)
    print(proc.stdout, end='')
    proc.check_returncode()
    assert proc.stdout.count('depends on axioms:') == 21 and 'sorryAx' not in proc.stdout


def close(x, y, tol=2e-11):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError(float(np.max(np.abs(x-y))))


def geometry():
    def status(h):
        a = [min(h[i-1], h[i]) for i in range(4)]
        inner = [x < 0 for x in a]
        if 0 < sum(inner) < 4:
            assert sum(inner[i] != inner[i-1] for i in range(4)) == 2
            return inner, Fr(-min(a), max(a)-min(a))
        return inner, None
    passed = unequal = 0
    for v in product((-5, -1, 1, 3, 5), repeat=4):
        a, s = status(v)
        for dh in product((0, 2, 4), repeat=4):
            b, t = status(tuple(x-y for x, y in zip(v, dh)))
            assert all(not x or y for x, y in zip(a, b))
            if s is None or t is None:
                continue
            assert 0 < s <= t < 1
            w = (1-t)/(1-s)
            assert w*s+(1-w) == t
            assert w*w*s*(1-s)+(t-s)*w == t*(1-t)
            passed += 1
            unequal += s != t
    assert 1000 < unequal < passed
    print(f'EZ6-8    {passed} nested crosses, {unequal} different bridge times')


def flux():
    # Two correlated discrete sites on each side of a free two-coordinate
    # real Gaussian bridge. Its posterior does not factor by coordinate.
    a = np.array([[-.9, -.2], [.3, .95], [.8, -.25]])
    b = np.array([[-.2, -.8], [.45, .5], [.85, -.5]])
    p, q = np.array([.2, .45, .35]), np.array([.55, .21, .24])
    beta, eps = 1.17, .023
    ell = math.log1p(1/eps)
    s = np.array([.35, .68])
    speed = np.array([.66, 1.43])
    z, w = np.polynomial.legendre.leggauss(132)
    grid = np.array(np.meshgrid(6*z, 6*z)).reshape(2, -1).T
    weight = (36*w[:, None]*w).ravel()
    target = np.array([0., 1., 1.])

    def gauss(x, t):
        return np.exp(-.5*beta*(x*x/t).sum(axis=-1))*beta/(2*math.pi*math.sqrt(np.prod(t)))

    def calc(t, y):
        theta = s+t*speed
        xx = grid[:, None, :]-a
        left = gauss(xx, theta)*p
        right = gauss(grid[:, None, :]-b, 1-theta)*(q*y)
        u, v = left.sum(1), right.sum(1)
        mu = u*v*weight
        pi = (left*target).sum(1)/u
        da = 1/(ell*(eps+1-pi))
        dpi = (((-beta*xx/theta)*left[:, :, None]) *
               (target[None, :, None]-pi[:, None, None])).sum(1)/u[:, None]
        val = (mu*np.log((1+eps)/(1+eps-pi))/ell).sum()
        grad = (mu[:, None]*(da[:, None]*dpi)**2*speed).sum()*ell/beta
        return val, grad, mu.sum()

    for y in (np.ones(3), np.array([0., .4, .2]), np.array([1., 0., 0.])):
        middle, rate, total = calc(0, y)
        step = 1e-5
        up, down = calc(step, y), calc(-step, y)
        close(-(up[0]-down[0])/step, rate, 1e-9)
        close(total, (p[:, None]*gauss(a[:, None, :]-b, np.ones(2))*q*y).sum())
        assert 0 < middle < total and rate > 0
    print('EZ9-11   two-coordinate heat flux, three exterior tilts, direct kernel normalization')


def posterior():
    rng = np.random.default_rng(17023)
    count = 0
    for eps in (.2, .003, 1e-8, 1e-12):
        ell = math.log1p(1/eps)

        def a(p):
            return np.log((1+eps)/(eps+(1-p)))/ell

        for _ in range(250):
            x = rng.choice([0., 1., rng.uniform(), 1-eps, 1e-10], 16)
            prob = rng.dirichlet(np.ones(16))
            groups = np.arange(16).reshape(4, 4)
            m = prob[groups].sum(1)
            fine_gap = ((1-x[groups])*prob[groups]).sum(1)/m
            rough_gap = prob@(1-x)
            y_gap = np.repeat(fine_gap, 4)
            # Stable Bregman computation especially at small x-y.
            z = np.log((eps+(1-x))/(eps+y_gap))
            cost = np.maximum(0., np.expm1(z)-z)/ell
            fy = np.log((1+eps)/(eps+fine_gap))/ell
            ay = np.log((1+eps)/(eps+rough_gap))/ell
            assert np.all((a(x)-np.repeat(fy, 4))**2 <= 5*cost+1e-12)
            assert m@fy >= ay-1e-12
            assert m@(fy**2) >= ay**2-1e-12
            assert np.all(a(x) <= x+1e-10)
            count += len(x)
        for p in np.linspace(0, 1, 1001):
            assert a(p) <= p+1e-10
        ratio = (.5*(1-a(.5))**2+.5*a(.5)**2)/(.5-a(.5))
        if eps < 1e-10:
            assert ell*ratio > 25
    # One-sided reference, unequal thresholds, independent width optimizers.
    for _ in range(1200):
        t = rng.dirichlet([.1]*5, size=4)
        aa = a(t)
        bb = a(1-t)
        h = np.clip(aa+rng.uniform(-.01, .01, aa.shape), 0, 1)
        g = np.clip(bb+rng.uniform(-.01, .01, bb.shape), 0, 1)
        w = (1-(1-h).prod(0))*(1-g).prod(0)
        assert (w >= .95).sum() <= 1
    print(f'EZ3,15,20,58   {count} convex contrasts, 1200 competing readouts, large-jump obstruction')


def gauge_linear():
    rng = np.random.default_rng(17044)

    def difference(x, axis, relative):
        if relative:
            pad = [(0, 0)]*4
            pad[axis] = (1, 1)
            x = np.pad(x, pad)
        return np.diff(x, axis=axis)

    def adjoint(x, axis, relative):
        return -difference(x, axis, not relative)

    sq = lambda a: np.square(a).sum()
    for relative in (True, False):
        for m in (2, 3, 6, 11):
            n = m-1 if relative else m+1
            for _ in range(12):
                v = [rng.integers(-7, 8, tuple(m if i == j else n for i in range(4)))
                     for j in range(4)]
                d = [adjoint(v[i], i, relative) for i in range(4)]
                curl = sum(sq(difference(v[i], j, relative)-difference(v[j], i, relative))
                           for i in range(4) for j in range(i))
                grad = sum(sq(difference(v[i], j, relative))
                           for i in range(4) for j in range(4) if i != j)
                assert curl+sq(sum(d)) == grad+sum(map(sq, d))
    # The linearized forest Hessian has no kernel, verified independently
    # by rank over F_2 via xor rows for the radius-one 4-cube.
    basis, edge = {}, {}
    for x in product(range(-1, 2), repeat=4):
        for i in range(4):
            if x[i] < 1 and not (x == (0,)*4 and i == 0):
                edge[x, i] = 1 << len(edge)
    for x in product(range(-2, 3), repeat=4):
        for i in range(4):
            for j in range(i):
                y, z = list(x), list(x)
                y[i] += 1
                z[j] += 1
                row = (edge.get((x, i), 0) ^ edge.get((tuple(y), j), 0) ^
                       edge.get((tuple(z), i), 0) ^ edge.get((x, j), 0))
                while row:
                    key = row.bit_length()
                    if key in basis:
                        row ^= basis[key]
                    else:
                        basis[key] = row
                        break
    assert len(edge) == len(basis) == 215
    print('EZ28,42-43   96 exact rectangular Hodge identities, forest rank 215/215')


def line_projector():
    # A genuine noncommutative quaternionic line over one 4-cell in the
    # complex 2x2 representation. Discretize parallel transport by products
    # of polar-normalized projections, using the same frame on shared edges.
    rng = np.random.default_rng(17045)
    verts = list(product(range(2), repeat=4))
    ident = np.eye(2, dtype=complex)
    def unit():
        q = rng.normal(size=4)*.024
        q[0] = 1.
        a, b, c, d = q/np.linalg.norm(q)
        return np.array([[a+1j*b, c+1j*d], [-c+1j*d, a-1j*b]])
    edge = {}
    for x in verts:
        for i in range(4):
            if x[i] == 0:
                y = tuple(1 if j == i else x[j] for j in range(4))
                edge[x, y] = unit()
                edge[y, x] = edge[x, y].conj().T
    m = np.zeros((16, 2, 16, 2), dtype=complex)
    for i, x in enumerate(verts):
        for j, y in enumerate(verts[:i+1]):
            u, loc = ident.copy(), x
            for k in range(4):
                if loc[k] != y[k]:
                    nex = tuple(y[l] if l == k else loc[l] for l in range(4))
                    u = u@edge[loc, nex]
                    loc = nex
            m[i, :, j, :] = u
            m[j, :, i, :] = u.conj().T
    m = m.reshape(32, 32)
    close(m, m.conj().T)
    def frame(x):
        trig = np.pi*x/2
        f = np.where(verts, np.sin(trig), np.cos(trig)).prod(axis=1)
        b = np.repeat(f, 2)
        a = m*b*b[:, None]
        ev, u = np.linalg.eigh(a)
        assert ev[-2] > .94 and ev[-3] < .06
        u = u[:, -2:]
        v = u@(u.conj().T@np.kron(f[:, None], ident))
        return v/math.sqrt(np.trace(v.conj().T@v).real/2)
    def link(a, b, div=12):
        prev = frame(a)
        out = ident.copy()
        for t in np.linspace(1/div, 1, div):
            u = frame((1-t)*a+t*b)
            step = prev.conj().T@u
            rad = math.sqrt(np.trace(step.conj().T@step).real/2)
            close(step.conj().T@step, rad**2*ident)
            out = out@(step/rad)
            prev = u
        return out
    for x, y in list(edge)[::2]:
        close(link(np.array(x), np.array(y), 4), edge[x, y])
    origin = np.array([.23, .26, .22, .33])
    delta = np.array([[0,0,0,0],[1,0,0,0],[1,1,0,0],[0,1,0,0]])
    ratios = []
    for s in [.1, .05, .025, .0125, .00625]:
        corners = origin+s*delta
        ring = ident.copy()
        for n, x in enumerate(corners):
            ring = ring@link(x, corners[(n+1) % 4])
        ratios.append(np.linalg.norm(ring-ident)/s**2)
    assert .001 < min(ratios) and max(ratios)/min(ratios) < 2
    print('EZ45-46   32 exact edge readouts, scaled loop/area', np.round(ratios, 5))



def seams():
    # Test the 5-step covering with the same inequalities as geometry,
    # but enumerate all distance classes of the circle instead of centres.
    seen = 0
    for target in [1, 64, 1048576]:
        H = 16
        r = [0]*4+[target]
        Q = [0]*5
        for a in range(4, -1, -1):
            Q[a] = 1 << ((max(16, 8*r[a])-1).bit_length())
            if a:
                r[a-1] = 10*H*Q[a]
        margin = [4*H*m+10 for m in Q]
        bounds = [0]
        for m in margin:
            bounds.append(10*(bounds[-1]+m+10))
        k = 0
        for a in range(5):
            left, right = bounds[a], bounds[a+1]
            radius = left+margin[a]
            cut = right-margin[a]
            assert cut-radius >= 4
            samples = sorted(set((0, 1, left, left+1, radius-1, radius, cut,
                                  right, right+1, 50*bounds[-1])))
            for pos in product(samples, repeat=4):
                old = a > 0 and sum(s <= left for s in pos) < a
                now = sum(s <= right for s in pos) <= a
                centre = False
                for j in range(16):
                    if j.bit_count() != a:
                        continue
                    # Check using the actual shrunk interval lengths.
                    ds = [radius-x if (j >> i) & 1 else x-cut for i, x in enumerate(pos)]
                    centre |= min(ds) >= margin[a]
                if now and not old:
                    assert centre
                    k += 1
                if old:
                    assert 2*H*Q[a]+r[a]+target+2+H*Q[a] < r[a-1]
                seen += 1
        assert k > 0
    print(f'EZ37,53-56   {seen} 4D seam positions at three target radii')


def resampling():
    rng = np.random.default_rng(17036)
    for _ in range(120):
        prob = rng.dirichlet(np.ones(15))
        h = rng.uniform(.01, 1., size=15)
        v = rng.uniform(0, 1., size=15)
        k = np.diag(1-h)+h[:, None]*(h*prob)/(h@prob)
        close(k.sum(1), 1.)
        close(prob[:, None]*k, prob*k.T)
        close(prob@k, prob)
        assert np.linalg.eigvalsh(prob[:, None]*k).min() >= -1.e-14
        m = np.sum(v*prob*h)/(h@prob)
        ref = rng.uniform()
        delta = ((1-h[:, None])*(v[:, None]-v)
                 +(h-h[:, None])*(v-ref)+h[:, None]*(m-ref)-h*(m-ref))
        close(delta, (k@v)[:, None]-k@v)
    # Recompute the two-point log-fee on fibres with zeros and tiny masses.
    ratios = []
    for _ in range(500):
        prob = rng.dirichlet(np.full(30, .4))
        w = rng.choice([0., .001, .5, 1.], 30)
        w /= prob@w
        h = np.sqrt(w)
        fee = prob@(w*np.log(np.maximum(w, 1.e-300)))
        penalty = 1+np.log(np.maximum(w, 1))
        pair = (prob*penalty)@((h[:, None]-h)**2)@prob
        ratios.append(pair/fee)
        close(pair, prob@(((h-1)**2+2*h*(1-prob@h))*penalty))
        p = prob@((w > 0).astype(float))
        assert 0 < p <= 1+1.e-13
        assert .1 < pair/fee < 10
    for n in (5, 30, 65, 100):
        p = 2.**(-n)
        assert p*math.log(1/p)/(p*(1-p)) > .6*n
    print('EZ32,36,59-61   120 reversible kernels, 500 fibre pairs and rare zero endpoints')


def closed_paths():
    k = 32
    costs = []
    for n in [8, 16, 64, 128, 1024, 8192, 65536, 2**24]:
        rate = 1/math.sqrt(n)
        delta = n**-4
        def tr(s):
            return n*math.cosh(rate*s)+math.exp(rate*s)*math.expm1(delta*s)
        def entries(s):
            rem = math.exp(rate*s)*math.expm1(delta*s)/n
            return math.cosh(rate*s)+rem, math.sinh(rate*s)+rem, rem
        x = tr(1)**2/tr(2)
        assert abs(x-n) < 2
        assert -.001 < x*(tr(1)*tr(3)/tr(2)**2-1) < 3
        a, b, r = entries(1/k)
        same, diff, _ = entries(2/k)
        close(same, a*a+b*b+(n-2)*r*r)
        close(diff, 2*a*b+(n-2)*r*r)
        plain = a**k/tr(1)
        mixed = b*b*a**(k-2)/tr(1)
        conductance = [plain*b*b/same]+[mixed*a*b/diff]*(k-2)+[mixed*a*a/same]
        assert n*n*min(conductance) >= .4/k**2
        assert 0 < n*(1-n*plain) < 1
        costs.append(n*n*min(conductance))
        if n <= 128:
            partner = np.arange(n) ^ 1
            W = r*np.ones((n, n))
            W[np.arange(n), np.arange(n)] = a
            W[np.arange(n), partner] = b
            close(np.trace(np.linalg.matrix_power(W, k)), tr(1))
            path = np.zeros(k, dtype=int)
            for i in range(k):
                mass = np.prod(W[path, np.roll(path, -1)])/tr(1)
                fibre = W[path[i-1], :]*W[:, path[(i+1) % k]]
                close(mass*fibre[1]/sum(fibre), conductance[i])
                path[i] = 1
    close(costs[-1]*k*k, .5, 1.e-6)
    print(f'EZ62-63   8 exact-size scales, 128 explicit updates, min N²k² cost {min(costs)*k*k:.8f}')


def votes():
    rng = np.random.default_rng(17069)
    for a in range(2, 105):
        m, k, r = 8*a-1, 4*a, 2*a-1
        assert k-a-(a+1) == r and m+1 == 2*k
        assert Fr(1, 8)+Fr(8, 1024*a) < Fr(a, m)
        assert Fr(7*r, 32)-Fr(1, 2) == (Fr(r, 2)-1)/2-Fr(r, 32)
        for votes in range(m+1):
            if a+1 < votes < m-a-1:
                continue
            # The opposite count can be made as large as this by resetting
            # any a bands. The derivative test has the first band fixed at 1.
            assert k-min(votes, m-votes)-a >= r
            if votes:
                assert abs((votes-1)-(k-1)) >= r
    def pmf(u):
        out = np.array([1.])
        for x in u:
            out = np.convolve(out, [1.-x, x])
        return out
    def f(u):
        return pmf(u)[8:].sum()
    for i in range(300):
        u = rng.uniform(size=15)
        y = np.minimum(1., 1.-u+rng.uniform(0., .002, 15))
        close(f(u)+f(1.-u), 1.)
        assert f(u)+f(y) <= 1.03+1.e-12
        h = i % 15
        v = u.copy()
        v[h] = rng.uniform()
        close(f(v)-f(u), (v[h]-u[h])*pmf(np.delete(u, h))[7])
        truth = np.zeros(15)
        truth[rng.choice(15, size=i%4, replace=False)] = 1.
        if i % 5 < 2:
            truth = 1.-truth
        risk = rng.uniform(0., .03, 15)
        base = np.abs(truth-risk)
        b = rng.choice(15, size=2, replace=False)
        base[b] = int(truth.sum() <= 3)
        coef = np.array([1.])
        for p in risk:
            coef = np.convolve(coef, [1., p])
        assert abs(f(base)-int(truth.sum() >= 12)) <= coef[3]+1.e-12
    # Independent verification of the generating trace. Marginalize each
    # labelled pair, then enumerate the 2^15 remaining states directly.
    def w(t):
        return .5*(1.+np.exp(-2*t)*np.array([[1., -1.], [-1., 1.]]))
    s = 1/600
    starts = np.rint(np.arange(16)*8200/15).astype(int)
    pair = w(s)
    yes = pair*np.array([[0, 1], [1, 1]])
    no = pair-yes
    prod = np.eye(2)[None, :, :]
    paths = (np.arange(1 << 15)[:, None] >> np.arange(15)) & 1
    mass = np.ones((len(paths), 1))
    for i, dist in enumerate(np.diff(starts)/8200):
        edge = np.stack([no, yes]) @ w(dist-s)
        p = np.zeros((len(prod)+1, 2, 2))
        p[:-1] += prod@edge[0]
        p[1:] += prod@edge[1]
        prod = p
        idx, nxt = paths[:, i], paths[:, (i+1) % 15]
        y = np.zeros((len(paths), i+2))
        y[:, :-1] += mass*edge[0, idx, nxt, None]
        y[:, 1:] += mass*edge[1, idx, nxt, None]
        mass = y
    coef = np.trace(prod, axis1=1, axis2=2)
    close(coef, mass.sum(0))
    close(sum(coef), np.trace(w(1.)))
    assert min(coef) > 0
    print('EZ64-73   103 majority families, 300 adversarial double resets, 32768 ring paths')


def full_table():
    # Test log costs in log space at the two caps and away from both.
    rng = np.random.default_rng(17077)
    seen = 0
    for r in [3, 5, 7, 19, 47, 209]:
        sig = 7*r/32-.5
        for logx in [24., 35., 270., 4000., 1.e6]:
            t = np.r_[rng.uniform(-logx, 0., 1000), -logx/2, -8*math.log(4), 0.]
            eps = np.minimum(-math.log(4), np.maximum(-logx/16, t/8))
            price = (r/2-1)*t-r*eps/2
            cap = np.maximum(-sig*logx, 2*sig*t)
            # On the upper cap the loss is bounded by (r/2) log(4).
            assert np.max(price-cap) <= r*math.log(4)/2+1.e-6
            good = t <= -logx/2
            close(eps[good], -logx/16)
            close(cap[good], -sig*logx)
            seen += len(t)
    for n in (23, 131, 4096, 2**17):
        p = np.full(n, 1./n)
        p[:2] += np.array([.12, -.12])/n
        cancel = np.zeros(n)
        cancel[:3] = [1., .5, .01]
        alpha = np.r_[p@cancel, p*(1.-cancel)]
        h = lambda z: -np.sum(z*np.log(np.maximum(z, 1.e-300)))
        mutual = h(alpha)-sum(p[i]*h(np.array([t, 1-t])) for i, t in enumerate(cancel[:3]))
        chi = (n+1)*np.sum((alpha-1/(n+1))**2)
        assert math.log(n+1)-mutual <= chi+sum(p[:3])*math.log(2.)+1.e-12
        assert 0 < n*(math.log(n+1)-mutual) < 5.
    print(f'EZ74-77   {seen} adaptive column charges, four full tables with erasure')


def controls():
    for k in [16, 64, 256, 65536, 2**30]:
        p = 4*math.sin(math.pi/k)**2
        q = 4*math.sin(2*math.pi/k)**2
        t = .45/p
        def effective(u):
            v = np.array([p, q])
            w = np.array([.2, .8])*np.exp(-2*u*v)
            w /= w.sum()
            return w@v, w@(v**2)-(w@v)**2
        mean, var = effective(t)
        h = t*1e-5
        slope = (effective(t+h)[0]-effective(t-h)[0])/(2*h)
        assert p < mean < q and var > 0
        close(slope/var, -2., 1.e-8)
        close(k*(2*math.pi/k), 2*math.pi)
        assert 4*(2*math.pi/k) < 2*math.pi
        assert math.log(k)*p < 1
    close((2/math.sqrt(3))**6, 64/27)
    print('EZ §physical   two-mode derivative, lattice momentum and two aspect orders')


if __name__ == '__main__':
    if not __debug__ or sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    geometry()
    flux()
    posterior()
    gauge_linear()
    line_projector()
    seams()
    resampling()
    closed_paths()
    votes()
    full_table()
    controls()
    if '--lean' in sys.argv:
        lean()

