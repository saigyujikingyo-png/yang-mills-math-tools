"""Deterministic finite checks for Return 171. No production samples or network."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, cos, exp, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217171)
ERRORS = {}


def near(label, a, b, tol=5e-10):
    a, b = np.asarray(a), np.asarray(b)
    e = float(np.max(np.abs(a-b))/max(1., np.max(np.abs(b))))
    if not e <= tol:
        raise ArithmeticError((label, e, a, b))
    ERRORS[label] = max(e, ERRORS.get(label, 0.))


def loewner(a, b):
    c = (b-a+(b-a).T)/2
    if np.linalg.eigvalsh(c)[0] < -2e-10:
        raise ArithmeticError("Loewner comparison")


def matchings(vertices):
    if not vertices:
        yield []
    else:
        for j in range(1, len(vertices)):
            for sub in matchings(vertices[1:j]+vertices[j+1:]):
                yield [(vertices[0], vertices[j])]+sub


def res(a, m):
    i = np.eye(len(a))
    return i-np.linalg.inv(i+m*a)


def matching_tests():
    # Exact covariance of all matching indicators, then overlapping,
    # noncommuting, non-projective pair Markov kernels.
    for n in (2, 4, 6, 8, 10):
        edges = list(combinations(range(n), 2))
        ms = list(matchings(tuple(range(n))))
        X = np.array([[a in m for a in edges] for m in ms], dtype=int)
        p = F(1, n-1)
        cov = X.T@X
        for i, e in enumerate(edges):
            total = F()
            for j, f in enumerate(edges):
                actual = F(int(cov[i, j]), len(ms))-p*p
                expect = p-p*p if e == f else -p*p if set(e) & set(f) else 2*p*p/(n-3)
                assert actual == expect
                total += abs(actual)
            assert total == 4*p*(1-p)
        if n > 6:
            continue
        I = np.eye(2**n)
        pts = np.array(list(product(range(2), repeat=n)))
        D = {}
        for a, b in edges:
            idx = pts[:, a]+2*pts[:, b]
            outside = np.delete(pts, [a, b], axis=1)
            equal = (outside[:, None] == outside[None, :]).all(axis=2)
            q = RNG.integers(0, 3, size=4)
            z = (q[idx, None] == q[idx][None, :])*equal
            z = z/z.sum(axis=1)[:, None]
            D[a, b] = I-(.13*I+.57*z+.30*equal/4)
        H, T, second, RR = 0., 0., 0., 0.
        for m in ms:
            h = sum(D[a] for a in m)
            t = I.copy()
            for a in m:
                t = t@(I-D[a])
            loewner(res(h, 1), I-t)
            loewner(I-t, 2*res(h, 1))
            H += h/len(ms)
            T += t/len(ms)
            second += h@h/len(ms)
            RR += res(h, 1)/len(ms)
        near("RT1", H, sum(D.values())/(n-1))
        loewner(second-H@H, 4*H)
        loewner(res(H, .2), RR)
        loewner(RR, res(H, 1))
        for m in (1, 2, 7, 68, 100000):
            a = I-np.linalg.matrix_power(T, m)
            loewner(.1*res(H, m), a)
            loewner(a, 4*res(H, m))
        J = np.eye(2)[pts[:, 0]]/sqrt(2**(n-1))
        for m in (1, 7, 200):
            U = np.linalg.qr(np.column_stack([J, RNG.normal(size=(2**n, 2**n-2))]))[0]
            h = U.T@(I-T)@U
            d, B, G = h[:2, :2], h[2:, :2], h[2:, 2:]
            deff = d-B.T@np.linalg.solve(G+np.eye(len(G))/m, B)
            near("XC19", res(h, m)[:2, :2], res(deff, m))
            loewner(d/(1+m/(n-1)), deff)
    print("RT1–7  exact matching covariance through 10 copies and noncommuting pair matrices")


def logistic_flow():
    # Toy radial conditional law p(z) proportional to exp(-z)*sqrt(z*(1-z)).
    # The unnormalised fields have independent logistic flows with a scalar
    # time change chosen so that the sum increases by exactly s.
    for dim in (3, 8):
        def flow(z, s):
            u = 0.
            for _ in range(12):
                x = z*np.exp(u)/(1-z+z*np.exp(u))
                u += (s-(x-z).sum())/(x*(1-x)).sum()
            return z*np.exp(u)/(1-z+z*np.exp(u))

        def logphi(z, s):
            x = flow(z, s)
            q, p = z*(1-z), x*(1-x)
            return -(x-z).sum()+1.5*np.log(p/q).sum()+log(q.sum()/p.sum())

        def velocity(z):
            return z*(1-z)/(z*(1-z)).sum()

        def divergence(z):
            w = velocity(z)
            a = 1-2*z
            return ((1-w)*a).sum()/(z*(1-z)).sum()+w@(.5*a/(z*(1-z))-1)

        for t in (-.3, -.09, .1, .27):
            x = RNG.uniform(.2, .8, dim)
            y = flow(x, t)
            near("RT11", (y-x).sum(), t)
            near("RT12 inverse", flow(y, -t), x)
            h = 1e-5
            ds = (logphi(x, t+h)-logphi(x, t-h))/(2*h)
            dz = (logphi(flow(x, h), t)-logphi(flow(x, -h), t))/(2*h)
            near("RT12 derivative", ds, divergence(y), 2.e-8)
            near("RT23 continuity", ds, dz+divergence(x), 2.e-8)
            ell = RNG.normal(size=dim)*.03
            s = lambda z: t+ell@(z-x)
            B = lambda z: flow(z, -s(z))
            basis = np.eye(dim)*h
            jac = np.array([(B(x+e)-B(x-e))/(2*h) for e in basis]).T
            y = B(x)
            q, p = x*(1-x), y*(1-y)
            truth = (1-ell@velocity(x))*np.prod(p/q)*q.sum()/p.sum()
            near("RT63 determinant", np.linalg.det(jac), truth, 2e-8)
    print("RT8–18,23,63  conserved logistic lift, weighted adjoint and flow Jacobian")


def torus_flux(x):
    # x may have batch axes before its four spatial axes.
    axes = tuple(range(x.ndim-4, x.ndim))
    w = np.zeros(x.shape[-4:])
    for k in range(4):
        L = w.shape[k]
        shape = [1]*4
        shape[k] = L
        w += (4*np.sin(np.pi*np.arange(L)/L)**2).reshape(shape)
    winv = np.divide(1., w, out=np.zeros_like(w), where=(w != 0))
    u = np.fft.ifftn(np.fft.fftn(x, axes=axes)*winv, axes=axes).real
    return [u-np.roll(u, -1, k) for k in axes], winv


def transport():
    for L, N in product((2, 4, 7), (1, 2, 5)):
        shape = (L,)*4
        a = RNG.normal(size=shape)
        R = RNG.normal(size=(N,)+shape)
        ps = RNG.uniform(.3, 1.7, size=R.shape)
        small = RNG.normal(size=R.shape)
        F0, winv = torus_flux(a)
        gp, _ = torus_flux(ps)
        near("RT26 Green", sum((f*f).sum() for f in F0),
             (abs(np.fft.fftn(a))**2*winv).mean())
        assert winv.mean() < .5
        near("RT24", (a*R.mean(axis=0)).sum()-a.sum()*R.mean(),
             sum((f*(R.mean(axis=0)-np.roll(R.mean(axis=0), -1, j))).sum()
                 for j, f in enumerate(F0)))
        mu = ps.reshape(N, -1).mean(axis=1)
        first = (ps*R-small).sum()
        second = sum((g*(R-np.roll(R, -1, j+1))).sum() for j, g in enumerate(gp))
        last = sum((mu[i]-mu[j])*(R[i]-R[j]).sum()
                   for i, j in combinations(range(N), 2))/N
        near("RT25", ps.sum()*R.mean()-small.sum(), first-second-last)
        for _ in range(12):
            g, h, u, v = RNG.normal(size=(4, 6))
            r, s = g/(g@g), h/(h@h)
            near("RT29", r@(np.outer(u, h)-np.outer(g, v))@s, r@u-s@v)
    for k in [1, 2]:
        for n in range(4, 300, 2):
            N, M = n-k, 41
            B = M*N
            assert F((n-1)*k*N, N**2) <= 3
            assert F((n-1)*N*(N-1), (N*(N-1))**2) <= F(3, N)
            assert F((n-1)*N*(N-1)*M*M, (B*(N-1))**2) <= F(3, N)
            assert F((n-1)*N*(N-1)*M*M, 2*(B*N)**2) <= F(1, N)
    print("RT19–31  four-dimensional cell flows, signed corrections and matching factors")


def quat(a, b):
    a, b = np.asarray(a), np.asarray(b)
    x, y = a[..., 1:], b[..., 1:]
    return np.concatenate([a[..., :1]*b[..., :1]-(x*y).sum(axis=-1, keepdims=True),
                           a[..., :1]*y+b[..., :1]*x+np.cross(x, y)], axis=-1)


def inv(x):
    return np.asarray(x)*np.array([1, -1, -1, -1])


def unit(shape):
    a = RNG.normal(size=shape+(4,))
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def boundary():
    # Exact Q8 orbit test. At inverse temperature log(2)/2 all edge
    # Boltzmann weights are 1,1/2,1/4. Scale each by four.
    q = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    h = q[np.array(list(product(range(8), repeat=4)))]
    U = q[[1, 6, 2, 7]]
    V = q[[5, 0, 7, 1]]
    def mismatch(x, y, g):
        z = quat(quat(g, y), inv(np.roll(g, -1, axis=1)))
        m = np.sum((x-z)**2, axis=-1)
        assert set(np.unique(m)) <= {0, 2, 4}
        return m
    def weights(x, y, g):
        return (4 >> (mismatch(x, y, g)//2)).prod(axis=1)
    base = weights(U, V, h)
    marginal = np.zeros((8, 8), dtype=int)
    for i, j in product(range(8), repeat=2):
        g = q[[i, (i+j) % 8, j, (3*i+j) % 8]]
        nxt = np.roll(g, -1, axis=0)
        X, Y = U.copy(), V.copy()
        X[:2] = quat(quat(g[:2], V[:2]), inv(nxt[:2]))
        Y[:2] = quat(quat(inv(g[:2]), U[:2]), nxt[:2])
        pick = (h[:, 0] == g[0]).all(axis=1) & (h[:, 2] == g[2]).all(axis=1)
        f = h[pick].copy()
        k = f.copy()
        k[:, 1] = quat(quat(g[1], inv(k[:, 1])), g[1])
        w = weights(X, Y, h)
        # BT27–30 / A3 for a genuinely restricted marginal. On a
        # four-cycle every edge touches the boundary {0,2}. The radius
        # restriction and the nonlinear density use different powers.
        p, z, t = mismatch(U, V, f), mismatch(X, Y, k), mismatch(X, Y, h)
        assert np.array_equal(p, z)
        wt = np.exp(-np.sum((1.+.13*t)**1.5, axis=1))
        wp = np.exp(-np.sum((1.+.13*p)**1.5, axis=1))
        near("A3", wp[p.sum(axis=1) <= 6].sum()/wt.sum(),
             wt[pick & (t.sum(axis=1) <= 6)].sum()/wt.sum())
        assert np.array_equal(base[pick], weights(X, Y, k))
        assert base[pick].sum() == w[pick].sum()
        assert F(int(base[pick].sum()), int(base.sum()))/F(int(w[pick].sum()), int(w.sum())) == F(int(w.sum()), int(base.sum()))
        marginal[i, j] = base[pick].sum()
    assert marginal.sum() == base.sum()
    # The conditional-density integral in RT50, exactly.
    total = F()
    for i, j in product(range(8), repeat=2):
        take = (h[:, 0] == q[i]).all(axis=1) & (h[:, 2] == q[j]).all(axis=1)
        total += F(int(base[take].sum()), 64*int(marginal[i, j]))
    assert total == 1
    print("RT48–50, A3  exact Q8 gauge changes on 4096 configurations with 64 boundary values")


def bath():
    # The same random matching is used in both directions. The
    # correction xi removes the mismatch without moving the first mean.
    d = 9
    I = np.eye(d)
    S = [I]
    for _ in range(7):
        s = I[RNG.permutation(d)]
        S += [s, s.T]
    for k in (1, 3, 7):
        q = np.repeat(np.arange(1., k+1), 2)
        weights = np.r_[q.sum(), q]
        weights /= weights.sum()
        P = sum(p*s for p, s in zip(weights, S))
        H = I-P.T@P
        gamma = np.linalg.eigvalsh(H)[1]
        if gamma < 1.e-8:
            continue
        for _ in range(20):
            a, z, v = RNG.normal(size=(3, d))
            b = np.full(d, a.mean())-P.T@a
            u = np.linalg.solve(H+1./d, b)
            xi = [(s-P)@u for s in S]
            near("BT16 centred", weights@np.array(xi[:len(weights)]), np.zeros(d))
            near("BT16 partner", sum(p*s.T@x for p, s, x in zip(weights, S, xi)), b)
            price = sum(p*(x@x) for p, x in zip(weights, xi))
            near("BT16 norm", price, u@b)
            assert gamma*price <= a@a+1.e-10
            near("BT17 sign", sum(p*((a+x)@(z-s@v)) for p, s, x in zip(weights, S, xi)),
                 a@z-a.sum()*v.mean())
            for s in S:
                near("BT13 RT25", (z-s@v).sum(), (z-v).sum())
    for _ in range(128):
        p = np.linalg.qr(RNG.normal(size=(4, 4)))[0]
        q = np.linalg.qr(RNG.normal(size=(4, 4)))[0]
        b = p[:, :3].T@q[:, :3]
        c = p[:, 3]@q[:, 3]
        near("BT20 singular values", np.linalg.svd(b, compute_uv=False), [1, 1, abs(c)])
        near("BT20 norm", np.sum(b*b), 2+c*c)
    print("BT13–17,20  bijection compensation, signed averaging and mixed Hessian")


def hodge():
    I = np.eye(4)
    # Dot products via determinants fix one consistent orientation.
    for _ in range(100):
        x, a = unit((2,))
        s = unit((6,)).sum(axis=0)
        H = np.array([[np.linalg.det(np.stack((u, s, a, v))) for u in I] for v in I])
        near("RT87 skew", H+H.T, 0.)
        near("RT87 s", H@s, np.zeros(4))
        e = quat(I[1:], x)
        near("RT87 tangent", e@(H@x), np.cross(e@s, e@a))
        y = np.linalg.solve(I-.7*H, (I+.7*H)@x)
        near("RT87 Haar sphere", y@y, 1.)
        near("RT87 energy", s@y, s@x)
    print("RT87  quaternion tangent frames and exact Cayley rotations")


def wilson():
    L, beta = 8, 13.
    shape = (L,)*4
    X = unit((2,)+shape+(4,))
    g = unit(shape)
    def shift(a, i):
        return np.roll(a, -1, axis=i)
    def gauge(U, a):
        return np.stack([quat(quat(a, U[..., i, :]), inv(shift(a, i)))
                         for i in range(4)], axis=-2)
    def areas(U):
        ans = []
        for i, j in combinations(range(4), 2):
            left = quat(U[..., i, :], shift(U[..., j, :], i))
            right = quat(U[..., j, :], shift(U[..., i, :], j))
            ans.append(beta*(1-(left*right).sum(axis=-1)))
        return np.stack(ans, axis=-1)
    def exchange(pair, mask):
        u, v = pair
        return np.stack([np.where(mask, gauge(v, g), u),
                         np.where(mask, gauge(u, inv(g)), v)])
    p0 = np.stack([areas(y) for y in X])
    near("gauge plaquettes", areas(gauge(X[1], g)), p0[1])
    grid = np.indices(shape)
    for depth in (0, 1, L//2, L):
        m = grid[0] < depth
        Y = exchange(X, m[..., None, None])
        near("twisted swap", exchange(Y, m[..., None, None]), X)
        p1 = np.stack([areas(y) for y in Y])
        seam = np.stack([(m != shift(m, i)) | (m != shift(m, j))
                         for i, j in combinations(range(4), 2)], axis=-1)
        near("RT57 outside", p1.sum(axis=0)[~seam], p0.sum(axis=0)[~seam])
        assert seam.sum() <= 6*L**3
        d2 = ((X[0]-gauge(X[1], g))**2).sum(axis=-1)
        near("relative mismatch", d2, ((Y[0]-gauge(Y[1], g))**2).sum(axis=-1))
        for h, (i, j) in enumerate(combinations(range(4), 2)):
            d = d2[..., i]+d2[..., j]+shift(d2[..., j], i)+shift(d2[..., i], j)
            assert np.max(p1[..., h].sum(axis=0)-2*p0[..., h].sum(axis=0)-8*beta*d) < 1e-9
    a, b, c, d = unit((4, 811))
    def shear(x, y):
        x = quat(y, x)
        y = quat(inv(x), y)
        return quat(x, y), y
    i, j = shear(a, b)
    k, l = shear(c, d)
    j, l = shear(*shear(j, l))
    near("RT59", np.stack([i, j, k, l]), np.stack([b, a, d, c]))
    print("RT57–59  8^4 SU(2) fields, four cuts and 811 double swaps")


def gate():
    # On a nonconstant circle Fourier mode K P K is a scalar
    # sinc(pi*l*a)^4 times the real symmetric radial matrix R0.
    # The clock below uses the radial return in the zero-displacement
    # comparison; the true label mismatch differs by <= 4*m*epsilon.
    M = 32
    print("RT72–82   b   radial m/b^4   label change bound at n=2")
    for b in (16, 32, 64, 128, 256):
        x = np.arange(b+1)
        p = np.exp2(-x.astype(float))+b**-3
        p /= p.sum()
        assert ((p[1:]/p[:-1] >= .5) & (p[1:] <= p[:-1])).all()
        assert p@((x-p@x)**2)+1/12 <= 8
        root = np.sqrt(p)
        R0 = np.zeros((b+1, b+1))
        for c in (0, 1):
            P = np.eye(b+1)
            for i in range(c, b, 2):
                a = root[i:i+2]
                P[i:i+2, i:i+2] = np.outer(a, a)/(a@a)
            near("RT74 projection", P@P, P)
            near("RT74 equilibrium", P@root, root)
            R0 += .5*P
        R0[b, :] = R0[:, b] = 0
        lam, u = np.linalg.eigh(R0)
        assert lam[0] >= -1.e-12 and lam[-1] < 1
        q = (u.T@root)**2
        loss = lambda m: (1-1/M)*(1-q@(lam**m))
        low, high = 1, 80*b**4
        assert loss(low) < .25 < loss(high)
        while low+1 < high:
            m = (low+high)//2
            if loss(m) >= .25:
                high = m
            else:
                low = m
        assert .02 < high/b**4 < 80
        # Any top visit on two conserved copies requires x+x' >= b.
        # Conditional on bins, the sum of the two fractional parts
        # exceeds one with probability exactly 1/2.
        si = x[:, None]+x[None, :]
        blocked = p@((si >= b).astype(float)+.5*(si == b-1))@p
        err = blocked+8*high*b**-8
        print(f"          {b:3d}  {high/b**4:10.5f}    {err:.6g}")
        assert err < 200/b**2
        assert loss(high)+4*high*b**-8 < .4


def controls():
    a, b = 1/tanh(pi/32), 1/tanh(3*pi/32)
    h = 4*a*b/(a+b)**2
    assert .759 < h < .760 and .437 < h**3 < .439
    for L in (128, 1024):
        for ratio in (1, 64):
            E = 2*L*asinh(sin(pi/(L*ratio)))
            assert abs(E-2*pi/ratio) <= 25/L**2
        for j in (1, L//4):
            x = np.arange(L)
            k = 2*pi*j/L
            u = sqrt(2/L)*np.stack([np.sin(k*x), np.cos(k*x)])
            near("UV pair Gram", u@u.T, np.eye(2))
            near("two-mode trace", (u*u).sum(axis=0), np.full(L, 2/L))
            if j == L//4:
                near("UV root", 8*sin(k/2)**2, 4)
    L, beta = 1024, 16
    C = lambda t: (1-L**-2)*exp(-t/beta)+L**-2*exp(-t/L**2)
    assert log(C(0)/C(1)) > .0624 and log(C(512)/C(513)) < 1.e-6
    assert F(2)-40*F(1, 20) == 0
    assert (1+3*exp(-.5))*(1+3*exp(-1.5)) > (1+3*exp(-1))**2
    assert F(1, 2**20) < F(1, 10**6)
    print("controls  U(1), Maxwell, BZ polynomial, critical geometry, UV modes, beta^-1")


def force():
    # Flat periodic colour components decouple, so one real component
    # suffices for the incidence and gauge-cancellation tests.
    L = 3
    V = L**4
    x = np.arange(V).reshape((L,)*4)
    I = np.eye(V)
    B = [I-I[np.roll(x, -1, axis=j).ravel()] for j in range(4)]
    G = np.vstack(B)
    C = np.block([[B[i] if k == j else -B[j] if k == i else np.zeros_like(I)
                   for k in range(4)] for i, j in combinations(range(4), 2)])
    D = np.kron(np.eye(4), G.T@G)
    H = C.T@C
    near("RT115 flat", H, D-G@G.T)
    near("RT116 flat", H@G, 0.)
    lam = .3
    R = np.linalg.inv(D+lam*np.eye(4*V))
    near("RT117 rows", R.sum(axis=1), np.full(4*V, 1/lam))
    near("RT119 flat", np.trace(R@R@H), np.trace(R)-lam*np.sum(R*R)-np.sum((R@G)**2))
    # Analytic product rule checked against quadrature in a one-circle
    # smooth potential. This is just the scalar integration by parts
    # used in RT120 and RT122–124, not a set of Wilson samples.
    x = 2*pi*np.arange(1024)/1024
    Y = 3-3*np.cos(x)
    p = np.exp(-Y)
    p /= p.sum()
    f, M = 3*np.sin(x), 3*np.cos(x)
    Q, K = 2.1+.6*np.cos(x)+lam, -.6*np.sin(x)
    r = 1/Q
    near("RT120 scalar", p@((r*f)**2), p@(r*r*M-2*r**3*K*f))
    u, du, ddu = np.sin(3*x), 3*np.cos(3*x), -9*np.sin(3*x)
    near("RT122 scalar", p@((-ddu+f*du+M*u)*r*f),
         p@(du*(r*M-r*r*K*f)+u*M*r*f))
    near("RT124 sign", p@du, p@(f*u))
    # Local high moments in RT134. Here an independent smooth positive
    # 2-by-2 matrix depends on two periodic variables. The rank-one
    # projection does not commute with its resolvent.
    a = np.arange(48)*2*pi/48
    z = np.array(list(product(a, repeat=2)))
    n = len(z)
    f2, m2 = 3*np.sin(z), 3*np.cos(z)
    p2 = np.exp(m2.sum(axis=1))
    p2 /= p2.sum()
    Q2 = np.empty((n, 2, 2))
    Q2[:, 0, 0], Q2[:, 1, 1] = 3+.2*np.sin(z[:, 0]), 2+.2*np.cos(z[:, 1])
    Q2[:, 0, 1] = Q2[:, 1, 0] = .4
    r2 = np.linalg.inv(Q2)
    A = r2@np.diag([1., 0.])@r2
    Af = (A@f2[..., None])[..., 0]
    q = (Af*f2).sum(axis=1)
    div = (np.diagonal(A, axis1=1, axis2=2)*m2).sum(axis=1)
    dq = 2*Af*m2
    for i in range(2):
        k = np.zeros_like(A)
        k[:, i, i] = .2*np.cos(z[:, 0]) if i == 0 else -.2*np.sin(z[:, 1])
        dA = -r2@k@A-A@k@r2
        dAf = (dA@f2[..., None])[..., 0]
        div += dAf[:, i]
        dq[:, i] += (f2*dAf).sum(axis=1)
    for power in (2, 3, 4):
        near("RT134 local", p2@q**power, p2@(q**(power-1)*div
             +(power-1)*q**(power-2)*(dq*Af).sum(axis=1)))
    # The gauge-side phase difference and commutator in RT143 are
    # separate. This check uses a bilinear extension as in the text.
    phase = np.exp(-2j*pi*np.tile(np.indices((L,)*4)[0].ravel(), 4)/L)
    w = H@RNG.normal(size=4*V)
    b = RNG.normal(size=4*V)
    near("RT143 gauge", w@(phase*(G@(G.T@b))),
         (G.T@(phase*w)-phase[:V]*(G.T@w))@(G.T@b))
    near("RT143 commutator", w@(H@(phase*b)),
         w@(phase*(H@b))+w@((H*phase[None, :]-phase[:, None]*H)@b))
    # On a finite reversible spectral measure the envelope in RT126
    # follows pointwise, even in the presence of an exact zero mode.
    vals = np.r_[0., np.geomspace(1.e-9, 1.e3, 101)]
    for t in (.1, 1, 4, 128):
        assert np.max((1-np.exp(-t*vals))**2-t*vals) <= 1.e-14
    print("RT115–126  flat incidence, gauge cancellation and two signs of the force identity")
    print("RT134,143  local high moments and phased gauge and Hessian terms")


def lean():
    root = HERE.parents[3]/"VerifiedCore"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib cache not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    source = HERE/"Audit.lean"
    if "sorry" in source.read_text() or "axiom " in source.read_text():
        raise AssertionError("unexpected declaration")
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", str(source)], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0", source.read_text().count("theorem "), "finite statements")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O")
    matching_tests()
    logistic_flow()
    transport()
    boundary()
    wilson()
    gate()
    bath()
    hodge()
    force()
    controls()
    print("largest scaled numerical residual %.3g (%s)" %
          (max(ERRORS.values()), max(ERRORS, key=ERRORS.get)))
    if args.lean:
        lean()
