"""BFR. Offline finite checks of the conditioned strip, no production samples."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    results = re.findall(r"'BandFree237\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'BandFree237\.(\w+)' does not depend on any axioms", proc.stdout))
    names = sorted(re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert len(names) == 36 and sorted(name for name, _ in results) == names
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('Lean 4.32.0', len(results), 'standard axiom checks')


count = Counter()
errors = defaultdict(float)
rng = np.random.default_rng(237)


def eq(item, a, b=0):
    err = float(np.max(np.abs(np.asarray(a)-np.asarray(b)), initial=0.))
    assert err < 5e-9, (item, err)
    errors[item] = max(errors[item], err)
    count[item] += 1


def upper(item, a, b):
    eq(item, np.maximum(np.asarray(a)-np.asarray(b), 0))


def ld(A):
    sign, value = np.linalg.slogdet(A)
    assert sign == 1
    return value


def block(A, l, r=None):
    return A[np.ix_(l, l if r is None else r)]


def svd_corr(A, l, r):
    a = np.linalg.cholesky(block(A, l))
    b = np.linalg.cholesky(block(A, r))
    W = np.linalg.solve(b, np.linalg.solve(a, block(A, l, r)).T)
    s = np.linalg.svd(W, compute_uv=False)
    assert s[0] < 1
    return s, -0.5*np.log1p(-s*s).sum()


def diff(shape, axis):
    n = math.prod(shape)
    ids = np.arange(n).reshape(shape)
    return np.eye(n)[np.roll(ids, -1, axis=axis).ravel()] - np.eye(n)


def geometry(k, d, a, b):
    """x-major. Face row r=0 at t=-d-1, shoulder row at r=D."""
    N, D = 4*k, d+1
    M = 2*D
    dx = diff((N,), 0)
    x, r = np.indices((N, M)).reshape(2, -1)
    pins = (r == D) & ((x <= a) | ((b <= x) & (x <= 2*k)))
    pine = (r == D) & ((x < a) | ((b <= x) & (x < 2*k)))
    scal = (r > 0) & ~pins
    xcol = (r > 0) & ~pine
    tcol = r > 0
    X = np.kron(np.eye(N), np.diff(np.eye(M), axis=0).T)
    T = np.kron(dx, np.eye(M))
    K = block(X.T@X+block(T, tcol).T@block(T, tcol), scal[tcol])
    C = np.hstack((X[:, xcol[tcol]], T))
    zero = np.r_[np.ones(xcol.sum(), bool), tcol]
    return x, r, scal, xcol, tcol, K, C, zero


def full_four():
    """Direct original plaquettes and the actual two shoulder masks.
    Reduced y,z periods 2 make all transverse Fourier modes real.
    """
    shape = 8, 8, 2, 2  # x,t,y,z
    N = math.prod(shape)
    pos = np.indices(shape).reshape(4, -1)
    x, t, y, z = pos
    grad = [diff(shape, a) for a in range(4)]
    C = []
    blank = np.zeros((N, N))
    for i, j in combinations(range(4), 2):
        rows = [blank]*4
        rows[i], rows[j] = -grad[j], grad[i]
        C.append(np.hstack(rows))
    C = np.vstack(C)
    eq('BFR5 exact gradients', C@np.vstack(grad))
    cols = []
    for i in range(4):
        c = np.full(N, (0, 3, 1, 2)[i], int)
        for j in range(4):
            c ^= (pos[j] % 2)*(i ^ j)
        cols.append(c)
    cols = np.concatenate(cols)
    for d in (1, 2):
        xp, rp, vs, vx, vt, K, B, zero = geometry(2, d, 1, 3)
        band = np.minimum(t, 8-t) <= d
        ro = (t == 0) & ((x <= 1) | ((x >= 3) & (x <= 4)))
        rx = (t == 0) & ((x < 1) | ((x >= 3) & (x < 4)))
        keep = np.r_[band & ~rx, band, band & ~ro, band & ~ro]
        T = C[:, keep]
        for i in range(4):
            H = T[:, cols[keep] == i]
            eq('BFR4 colors', H.T@H, 6*np.eye(H.shape[1]))
        eig = np.linalg.eigvalsh(T.T@T)
        upper('BFR4 raw gap', 1/(9600*4), eig[eig > 1e-7].min()/6)
        assert (eig > 1e-7).sum() == (2*K.shape[0]+len(xp)-1 +
                                       3*(K.shape[0]+B.shape[1]))
        for _ in range(6):
            A = rng.normal(size=4*N)*keep
            F = C@A
            field = A.reshape(4, *shape)
            result = 0
            for u, v in product(range(2), repeat=2):
                trans = (1.-2*((u*y+v*z) % 2)).reshape(shape)/2
                wave = (field*trans).sum(axis=(3,4))
                # Include both exterior tangential rows for the difference.
                raw = wave[:, :, np.arange(-d-1, d+2) % 8]
                c, e, ay, az = raw
                e = e[:, :-1]
                if not (u or v):
                    for w in (ay, az):
                        sel = w[:, :-1].ravel()[vs]
                        result += sel@K@sel
                    g = np.r_[c[:, :-1].ravel()[vx], e.ravel()[vt]]
                    result += np.sum((B[:, zero]@g)**2)
                    continue
                q = 4*(u+v)
                f = (-2*u*ay-2*v*az)/q
                perp = ((2*v*ay-2*u*az)/np.sqrt(q))[:, :-1].ravel()[vs]
                c0 = c-(np.roll(f,-1,axis=0)-f)
                e0 = e-np.diff(f, axis=1)
                eq('BFR5 incoming', e0[:, 0], -f[:, 1])
                assert np.linalg.norm(e0[:, 0]) > 0
                g = np.r_[c0[:, :-1].ravel()[vx], e0.ravel()]
                E = perp@K@perp+np.sum((B@g)**2)+q*(perp@perp+g@g)
                result += E
                # Undo the incoming shift by a single-layer gradient.
                phi = np.zeros_like(f)
                phi[:, 1] = -e0[:, 0]
                cr = c0+np.roll(phi,-1,axis=0)-phi
                er = e0+np.diff(phi, axis=1)
                eq('BFR5 restored', er[:, 0])
                eq('BFR5 shoulder', cr[:, :-1].ravel()[~vx])
                size = np.sum(cr**2)+np.sum(er**2)+np.sum(q*phi**2)+perp@perp
                upper('BFR5 lift', size, 25*(g@g+perp@perp))
                eq('BFR5 restored curvature', np.roll(er,-1,axis=0)-er-np.diff(cr,axis=1),
                   np.roll(e,-1,axis=0)-e-np.diff(c,axis=1))
            eq('BFR5 all modes', F@F, result)


def pieces(N, c1, c2, s, x, vs, vx, zero):
    l = (x <= c1-s) | (x >= c2+s)
    r = (c1+s <= x) & (x <= c2-s)
    lx, rx = (side & np.roll(side, -len(x)//N) for side in (l, r))
    el, er = np.r_[lx[vx], l], np.r_[rx[vx], r]
    edge = np.isin(x, [c1-s, c1+s, c2-s, c2+s])
    wall = np.r_[np.zeros(vx.sum(), bool), edge]
    return ((l[vs], r[vs], edge[vs]), (el, er, wall), (el[zero], er[zero]), (lx, rx))


def zero_mode(C, k, d, tests):
    rows = C.shape[0]
    rank = lambda A: np.linalg.matrix_rank(A, tol=1e-8)
    _, s, V = np.linalg.svd(C, full_matrices=True)
    assert (s > 1e-8).sum() == rows-1
    K = V[rows-1:].T
    eq('BFR6 private kernel', C@K)
    upper('BFR6 dual gap', 1/(96*k*k), s[-2]**2)
    P = np.eye(rows)-np.ones((rows, rows))/rows
    eq('BFR7 projected covariance', C@np.linalg.pinv(C), P)
    # The bottom row is made of leaves. In particular it is NOT Neumann
    # in x, unlike the de-gauged nonzero frequency block.
    eq('BFR6 leaf', np.sum(C**2, axis=1)[::2*(d+1)], 1)
    for s, (_, _, (l, r), (fl, fr)) in tests:
        for side, faces in ((l, fl), (r, fr)):
            assert side.sum()-rank(K[side]) == faces.sum()
            eq('BFR7 face support', C[faces][:, ~side])
            eq('BFR7 face kernel', C[faces][:, side]@K[side])
            # One time-edge sum on each extreme wall, opposite orientation.
            hist = C[faces].sum(axis=0)
            nz = hist[hist != 0]
            assert len(nz) == 2*(2*d+1) and nz.sum() == 0
        assert rank(K[l])+rank(K[r])-rank(K[l|r]) == 3
        assert rows-rank(C[:, ~(l|r)])-fl.sum()-fr.sum() == 4
        corr, info = svd_corr(P, fl, fr)
        a, b = fl.mean(), fr.mean()
        eq('BFR7 dimensions', 1-a-b, 4*s/(4*k))
        eq('BFR7 correlation', corr**2, np.r_[a*b/((1-a)*(1-b)), np.zeros(len(corr)-1)])
        eq('BFR7 flux', info, .5*np.log((1-a)*(1-b)/(1-a-b)))
        upper('BFR7 cap', info, .5*np.log(2*k/(2*s)))


def times(D, q, dual):
    r = np.arange(0 if dual else 1, D)
    return 2*np.arcsinh(np.sqrt(q+4*np.sin(np.pi*r/(2*D))**2)/2)


def endpoint(g, b, dual):
    if dual:
        return np.cosh((b-.5)*g)/(2*np.sinh(.5*g)*np.sinh(b*g))
    return np.sinh(b*g)/(2*np.sinh(.5*g)*np.cosh((b+.5)*g))


def chain_tests():
    for b in range(2, 17):
        for q in (.0005, .02, .19, 1., 3.7, 8., 11.9):
            g = 2*np.arcsinh(np.sqrt(q)/2)
            H = np.diff(np.eye(b), axis=0)
            A = H.T@H+q*np.eye(b)
            inv = np.linalg.inv(A)
            z = inv[0, -1]/inv[0, 0]
            eq('BFR8 chain', z, np.cosh(.5*g)/np.cosh((b-.5)*g))
            upper('BFR8 cap', z, 1/np.cosh((b-1)*g))
            for dual in (False, True):
                A1 = A.copy()
                A1[0, 0] += not dual
                v = np.linalg.inv(A1)[-1, -1]
                eq('BFR13 path', v, endpoint(g, b, dual))
                for l in (1, 2, 3):
                    w = endpoint(g, b+l, dual)
                    upper('BFR13 change', abs(np.log(w/v)), 2*l*g/np.sinh(2*(b-1)*g))


def check_modes(k, d, q, K, C, tests, dual):
    g = times(d+1, q, dual)
    A = (C.T@C+q*np.eye(C.shape[1])) if dual else (K+q*np.eye(len(K)))
    cov = np.linalg.inv(A)
    cases = []
    for s, test in tests:
        n = 2*s
        l, r, wall = test[int(dual)]
        x, info = svd_corr(cov, l, r)
        obs = l | r
        prec = np.linalg.inv(block(cov, obs))
        # Flip just the middle piece in the exterior precision.
        flip = 1.-2*r[obs]
        update = prec-prec*flip[:, None]*flip[None, :]
        eq('BFR9 wall support', update[~wall[obs]])
        eq('BFR3 affinity', info, .5*(ld(prec-update/2)-ld(prec)))
        b = n if dual else n+1
        chain = np.repeat(np.cosh(.5*g)/np.cosh((b-.5)*g), 4)
        if not dual:
            order = np.zeros_like(x)
            order[:min(len(x), len(chain))] = chain[:len(x)]
            upper('BFR8 singular values', x, order)
        upper('BFR8-9 cap', info, -.5*np.sum(np.log1p(-chain*chain)))
        if dual:
            lc, rc, gaps = C[:, l], C[:, r], C[:, ~obs]
            H = gaps@gaps.T+q*np.eye(len(C))
            L, R = lc@lc.T, rc@rc.T
            eq('BFR9 determinants', 2*info, ld(H+L)+ld(H+R)-ld(H)-ld(H+L+R))
            J = C[:, obs]
            Y = np.eye(J.shape[1])+J.T@np.linalg.solve(H, J)
            eq('BFR9 observations', info, svd_corr(Y, l[obs], r[obs])[1])
        cases.append((s, l, r, info))
    for (s, l, r, old), (u, ls, rs, new) in combinations(cases, 2):
        mid = svd_corr(cov, ls, r)[1]
        gap = 2*s
        for loss in (old-mid, mid-new):
            step = u-s
            a = endpoint(g, gap, dual)
            b = endpoint(g, gap+step, dual)
            cost = 2*np.sum(np.log(a/b if dual else b/a))
            upper('BFR12 two moves', [0., loss], [loss, cost])
            upper('BFR12 derivative', cost,
                  4*step*np.sum(g/np.sinh(2*(gap-1)*g)))
            gap += step


def strips():
    # Small transverse slices for direct dense algebra (not scaling samples).
    for k, d, a, b, c1, c2, last in (
            (8, 1, 6, 10, 3, 13, 2), (12, 2, 10, 14, 4, 20, 3),
            (12, 3, 10, 14, 4, 20, 3), (13, 4, 10, 17, 4, 23, 3)):
        N, D = 4*k, d+1
        x, r, vs, vx, vt, K, C, z = geometry(k, d, a, b)
        tests = [(s, pieces(N, c1, c2, s, x, vs, vx, z)) for s in range(1, last+1)]
        zero_mode(C[:, z], k, d, tests)
        upper('BFR4 scalar gap', 1/D**2, np.linalg.eigvalsh(K)[0])
        dx = diff((N,), 0)
        for i in range(1, D):
            normed = np.sin(np.pi*i*(r-D)/D)/np.sqrt(D)
            W = (normed[:, None]*np.eye(N)[x])[vs]
            eq('BFR11 sine norm', W.T@W, np.eye(N))
            mass = 4*np.sin(np.pi*i/(2*D))**2
            eq('BFR11 protected line', K@W, W@(dx.T@dx+mass*np.eye(N)))
            g = 2*np.arcsinh(np.sqrt(mass)/2)
            G = np.linalg.inv(dx.T@dx+mass*np.eye(N))
            eq('BFR11 line covariance', G[0]/G[0, 0],
               np.cosh((2*k-np.arange(N))*g)/np.cosh(2*k*g))
        check_modes(k, d, 0., K, C, tests, False)
        for q in (4*np.sin(np.pi/(32*k))**2, .05, .71, 6.3):
            for dual in (False, True):
                check_modes(k, d, q, K, C, tests, dual)


def tables():
    """Independent projections on pairs of finite positive tables."""
    for n in (2, 3):
        states = np.array(list(product(range(n), repeat=4)))
        a, b, c, d = states.T
        swap = ((a*n+d)*n+c)*n+b
        for _ in range(16):
            raw = np.exp(rng.uniform(-5., 5., (n, n)))
            raw /= raw.sum()
            p = raw[a,b]*raw[c,d]
            one = np.sqrt(p)
            I = np.eye(len(p))
            rr = p[swap]/p
            U = (I-np.sqrt(rr[:, None])*I[swap])/(1+rr[:, None])
            eq('BFR3 projection', U@U, U)
            D = (one-U@one)@(one-U@one)
            eq('BFR3 harmonic', D, np.sum(2*p*p[swap]/(p+p[swap])))
            P = np.zeros_like(I)
            for i in range(4):
                _, m = np.unique(np.delete(states, i, axis=1), axis=0, return_inverse=True)
                tab = np.eye(m.max()+1)[m.ravel()]
                A = one[:, None]*tab/np.sqrt(p@tab)[None,:]
                P += A@A.T
            g = np.linalg.eigvalsh(4*I-P)[1]
            L = (P+U)/5
            z, v = np.linalg.eigh(I-L)
            w = (v.T@one)**2
            upper('BFR14 projection gap', g*D/(5*(1+g)), z[0])
            eq('BFR15 two moments', [w@z, w@(z*z)], [D/5, D/25])
            for t in (1.e-6, .005, .04, .1, .18, .33, .85):
                loss = w[z >= t].sum()
                upper('BFR15 moment floor',
                      [(1-5*t)*D/(25*(1-t)), max(0., np.sqrt(D)-np.sqrt(5*t))**2], loss)
                upper('BFR16 single', loss, (1+2/np.sqrt(5*t))**2*D)


def rational():
    F = Fraction
    for k in range(1, 27):
        g = F(1, 9600*k*k)
        assert k*k*g/(5*(1+g)) >= F(1, 48005)
        for j in range(1, 200):
            t, x = F(k, 30), F(j, 200)
            assert x*(x-t) <= (1-t)*int(x >= t)
            if t <= F(1, 10):
                assert (1-5*t)/(25*(1-t)) >= F(1, 50)
            count['BFR14-15 rational'] += 1
    for h in range(2, 138):
        assert 2*(h//2)-1 >= F(h, 3)
        for k in range(4*h+4, 10*h+4, 7):
            R, S = F(k, h), F(4*h+4, h)
            assert (R**2*S)/8 <= int(R)**2*int(S)
            count['BFR11 rational'] += 1


def tilted_pairs():
    x, weights = np.polynomial.legendre.leggauss(320)
    X = (10*x)[:, None]
    Y = X.T
    weight = 100*weights[:, None]*weights[None, :]/(2*np.pi)
    gaussian = weight*np.exp(-.5*(X*X+Y*Y))
    for r in [0., .05, .2, .37, .55, .68]:
        b = 1-r*r
        z = r*X*Y/b
        p = weight*np.exp(-.5*(X*X+Y*Y)/b+z)/np.sqrt(b)
        eq('BFR3 quadrature mass', p.sum(), 1)
        D = np.sum(p*(1-np.tanh(z))**2)
        I = -.5*np.log(b)
        eq('BFR3 tilted', D, np.exp(-I)*np.sum(gaussian/np.cosh(r*X*Y)))
        upper('BFR3 tilted caps', [np.exp(-I)/(4*np.sqrt(1+2*I)), D], [D, np.exp(-I)])


def nested():
    """An inhomogeneous sign chain tests the projection/heat-bath argument."""
    N, left, right = 16, 4, 12
    ids = np.arange(2**N)
    bits = 1 << np.arange(N)
    spins = 2*((ids[:, None]&bits) != 0).astype(int)-1
    flip = ids ^ (bits[left:right].sum())
    def project(f, s):
        outside = np.ones(N, bool)
        for c in (left, right):
            outside[c-s+1:c+s] = False
        group = ids & bits[outside].sum()
        z = np.bincount(group, weights=p)[group]
        h = np.bincount(group, weights=p*f)[group]
        return (h-h[flip])/(z+z[flip])
    for _ in range(3):
        J = rng.uniform(.15, 1.4, N)
        p = np.exp((spins*np.roll(spins, -1, axis=1))@J)
        p /= p.sum()
        one = np.ones(len(p))
        q = [project(one, s) for s in (1, 2, 3)]
        for s, f in enumerate(q, 1):
            eq('BFR16 nested', project(f, 1), f)
            eq('BFR16 odd', f[flip], -f)
            mask = bits[[left-s, left+s, right-s, right+s]].sum()
            eq('BFR16 support', f, f[ids&mask])
        D = [p@((one-f)**2) for f in q]
        eq('BFR16 telescope', D[2]-D[0], sum(p@((f-g)**2) for f, g in zip(q, q[1:])))
        Q = (q[0]+q[1])/2
        energy = 0.
        for c in range(4):
            H = Q.copy()
            for a in range(c, N, 4):
                other = ids ^ bits[a]
                H = (p*H+p[other]*H[other])/(p+p[other])
            energy += p@((Q-H)**2)/5
        upper('BFR16 energy', energy, 16*D[2]/(5*2**2))


def prefactors():
    """Equal correlations give an independent chi-square integral for BFR19."""
    z, wt = np.polynomial.legendre.leggauss(320)
    x = 24*(z+1)
    for n in (8, 16, 64, 128, 512, 2048):
        limit = n+16*np.sqrt(2*n)+80
        y = (z+1)*limit/2
        p = wt*limit/2*np.exp((n/2-1)*np.log(y/2)-y/2-math.lgamma(n/2))/2
        eq('BFR19 chi mass', p.sum(), 1)
        eq('BFR19 fourth', p@((y-n)**4)/(48*n+12*n*n), 1)
        for rho in (.40, .73):
            v = rho*rho*y
            h = np.exp(-.5*x[:,None]**2/v)@(p/np.sqrt(2*np.pi*v))
            def inverse(a):
                return math.exp(math.lgamma(n/2-a)-math.lgamma(n/2))/(2*rho*rho)**a
            for f, mass, bound in ((1/np.cosh(x), np.pi, 8.), (np.exp(-x), 2., 4.)):
                value = (48*wt*f)@h
                delta = mass*inverse(.5)-np.sqrt(2*np.pi)*value
                upper('BFR19 expansion', [0., delta], [delta, .5*bound*inverse(1.5)])
                ratio = value*np.sqrt(2*np.pi*rho*rho*n)/mass
                upper('BFR19 prefactor', abs(ratio-1), 12/(rho*rho*n))


def physical(m):
    """All real transverse multiplicities at an admissible RIB geometry.
    Reports bounds only. No continuum extrapolation and no spectrum fitting.
    """
    k, d, h = 64*m, 32, 6
    j, D = h//2, d+1
    n = 2*j
    a, b = k-12, k+12
    assert 4*h+2 < d < min(a, 2*k-b) and 2*d+2 < 4*k/m
    refs = {(1, 'scalar'): (283.025908, 12100.730165, -273.527598),
            (1, 'Maxwell'): (849.541704, 146955.479359, -840.043393),
            (2, 'scalar'): (1132.103633, 48402.920659, -1121.227706),
            (2, 'Maxwell'): (3396.774879, 587954.453440, -3385.898952)}
    def freq(n):
        i = np.arange(n//2+1)
        return 4*np.sin(np.pi*i/n)**2, 1+((i > 0)&(i < n//2)).astype(int)
    fy, wy = freq(8*k)
    fz, wz = freq(32*k)
    assert wy.sum()*wz.sum() == 256*k*k
    # I_j upper bound, one-seam lower bound on I_(j+1).
    def cap(g, length):
        return 4*np.log1p(2/np.expm1(2*length*g))
    high = high0 = low = low0 = curl = 0.
    for y in range(0, len(fy), 32):
        q = (fy[y:y+32, None]+fz).ravel()
        wt = (wy[y:y+32, None]*wz).ravel()
        start = int(y == 0)
        for r in range(D):
            g = 2*np.arcsinh(np.sqrt(q+4*np.sin(np.pi*r/(2*D))**2)/2)
            curl += np.sum(wt[start:]*cap(g[start:], n-1))
            if r:
                A = cap(g, n)
                B = -.5*np.log1p(-np.exp(-2*(n+2)*g))
                high += np.sum(wt*A)
                low += np.sum(wt*B)
                if y == 0:
                    high0 += A[0]
                    low0 += B[0]
    for typ, lo, hi in [('scalar', low, high),
                        ('Maxwell', 3*(low+low0), 3*(high+high0+curl+.5*np.log(2*k/n)))]:
        log_bound = 2*np.log1p(4*k/np.sqrt(5))-lo
        print(f'm={m} k={k} {typ:7}  I_(j+1)>={lo:.6f}  I_j<={hi:.6f}'
              f'  log(1-nu_1)<={log_bound:.6f}')
        assert 0 < lo < hi and log_bound < 0
        assert np.max(np.abs(np.array([lo, hi, log_bound])-refs[m, typ])) < 2.e-6


def finite_info():
    """True two-piece mutual information on a full finite geometry.
    Assemble induced graphs, independently of the curl code in geometry().
    Isolated dual face rows contribute cancelling log(q) terms.
    """
    k, d, a, b, h = 15, 11, 13, 17, 2
    N, D = 4*k, d+1
    assert 4*h+2 < d < min(a, 2*k-b)
    def freq(n):
        p = np.arange(n//2+1)
        return 4*np.sin(np.pi*p/n)**2, 1+((p > 0)&(p < n//2)).astype(int)
    y, my = freq(8*k)
    z, mz = freq(32*k)
    Q = (y[:, None]+z).ravel()
    mult = (my[:, None]*mz).ravel()
    assert mult.sum() == 256*k*k
    xx = np.arange(N)
    def logdet(side, dual):
        width = 2*D-int(not dual)
        x, r = np.indices((N, width))
        hidden = side & np.roll(side, -1) if dual else side
        active = ~hidden[x]
        if not dual:
            active &= ~(((x <= a) | ((x >= b) & (x <= 2*k))) & (r == D-1))
        num = active.sum()
        ids = np.full(active.shape, -1, dtype=int)
        ids[active] = np.arange(num)
        T = np.zeros((num, num))
        for ax in (0, 1):
            target = np.roll(ids, -1, axis=ax)
            mask = active & (target >= 0)
            if dual and ax == 0:
                # The edge (x,x+1) comes from the time column at x+1.
                assert np.array_equal(mask, ~side[(x+1) % N])
            if ax == 1:
                mask &= r < width-1
                if dual:
                    mask &= ~(((x < a) | ((x >= b) & (x < 2*k))) & (r == D-1))
            i, j = ids[mask], target[mask]
            T[i, j] = T[j, i] = -1.
        np.fill_diagonal(T, -T.sum(axis=1) if dual else 4.)
        eig = np.linalg.eigvalsh(T)
        assert eig[0] > -1e-10 and (dual or eig[0] > 0)
        q = Q[int(dual):]
        sums = np.concatenate([np.log(eig+v[:, None]).sum(axis=1, dtype=np.longdouble)
                               for v in np.array_split(q, 32)])
        return num, sums
    data = {}
    for dual in (False, True):
        n0, total = logdet(np.zeros(N, bool), dual)
        for s in (1, 2):
            L = (xx <= a-3*h-s) | (xx >= b+3*h+s)
            R = (xx >= a-3*h+s) & (xx <= b+3*h-s)
            nl, l = logdet(L, dual)
            nr, r = logdet(R, dual)
            ng, g = logdet(L|R, dual)
            assert nl+nr == n0+ng
            info = (l+r-g-total)/2
            upper('BFR9 full mode sign', 0., info.min())
            data[dual, s] = float(mult[int(dual):]@info), float(info[0])
            if dual:
                A, B = (side.sum()-1 for side in (L, R))
                p, q = A/N, B/N
                flux = .5*np.log((1-p)*(1-q)/(1-p-q))
                scalar, zero = data[False, s]
                mx = 3*(scalar+zero+data[True, s][0]+flux)
                print(f'k=15 s={s} true I scalar={scalar:.6f} Maxwell={mx:.6f}')
                ref = [(2494.060442, 19699.884411), (154.712586, 2050.626608)]
                assert np.max(np.abs(np.array([scalar, mx])-ref[s-1])) < 2.e-6


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: check.py [--lean]')
    rational()
    tilted_pairs()
    tables()
    nested()
    chain_tests()
    prefactors()
    full_four()
    strips()
    for m in (1, 2):
        physical(m)
    finite_info()
    for key in sorted(count):
        print(f'{key:<28} {count[key]:>5} {errors[key]:.3g}')
    print('max floating defect or positive excess', max(errors.values()))
    if '--lean' in sys.argv:
        lean()
