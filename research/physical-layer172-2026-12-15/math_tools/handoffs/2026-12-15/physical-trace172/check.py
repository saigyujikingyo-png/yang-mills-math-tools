"""Offline algebra and finite models for Trace 172. No production samples."""
import argparse
from fractions import Fraction as F
from itertools import product
from math import asinh, exp, pi, sin, tanh
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217172)
ERRORS = {}


def near(name, x, y, tol=2e-10):
    x, y = np.asarray(x), np.asarray(y)
    err = float(np.max(abs(x-y))/max(1., np.max(abs(y))))
    if not err <= tol:
        raise AssertionError((name, err, x.shape, y.shape))
    ERRORS[name] = max(err, ERRORS.get(name, 0.))


def matrix_cutoff():
    for n in (4, 11, 17):
        X = RNG.normal(size=(n, n))
        M = X+X.T
        H = (X-X.T)@(X-X.T)
        p = RNG.uniform(size=n)
        G = RNG.normal(size=(n, n))
        P = np.diag(p)
        v, f = RNG.normal(size=(2, n))
        near("TT5 one", (P@v)@M@(P@v)-(P@P@v)@M@v,
             -.5*np.sum((p[:, None]-p)**2*M*np.outer(v, v)))
        terms = -.5*np.sum((p[:, None]-p)**2*M*(H@(P@P)@H.T))
        near("TT5 two", np.sum((P@H@P)*(M@P@H@P))-
             np.sum((P@P@H@P@P)*(M@H)), terms)
        A, B = f@H@P, f@(np.eye(n)-P@P)@H@P
        assert -(A-B)@A <= B@B/4+1e-10
        near("TT54 positive", np.sum((P@P@H@P@P)*(np.outer(f, f)@H)), (A-B)@A)
        near("TT8 transpose", np.linalg.norm(G.T@H), np.linalg.norm(H@G))
    print("TT5,8,54  two-slot localization and rank-one term")


def dot(a, b):
    return np.einsum("ni,ni->n", a, b)


def mv(A, v):
    return np.einsum("nij,nj->ni", A, v)


def cols(A):
    return A.swapaxes(-2, -1)


def ff(*a):
    return np.array(a).transpose(2, 0, 1)


def periodic():
    # An exact finite Fourier test function on a two-dimensional flat torus.
    # No gauge, no Ricci term. M and the test resolvent do not commute.
    x, y = np.meshgrid(np.arange(72)*2*pi/72, np.arange(72)*2*pi/72)
    x, y = x.ravel(), y.ravel()
    n = len(x)
    q = np.stack([x, y], axis=1)
    J = np.eye(2)[None, :, :]
    Y, f, M, DM = np.full(n, 3.), np.zeros_like(q), np.zeros((n, 2, 2)), np.zeros((n, 2, 2, 2))
    for a, v in ((1., [1, 0]), (.5, [0, 1]), (.4, [1, -1])):
        v = np.array(v)
        z = q@v
        Y -= a*np.cos(z)
        f += a*np.sin(z)[:, None]*v
        M += (a*np.cos(z))[:, None, None]*np.outer(v, v)
        DM -= (a*np.sin(z))[:, None, None, None]*np.einsum("i,j,k->ijk", v, v, v)
    u, H, lap = np.zeros_like(f), np.zeros_like(M), np.zeros_like(f)
    for a, v, offset in ((1., [1, 2], 0.), (.35, [1, 0], pi/2), (-.2, [1, -1], 0.)):
        v = np.array(v)
        z = q@v+offset
        u += a*np.cos(z)[:, None]*v
        H -= a*np.sin(z)[:, None, None]*np.outer(v, v)
        lap += (v@v)*a*np.cos(z)[:, None]*v
    cd = .15*np.sin(x+y)
    dc = .15*np.cos(x+y)
    zero = np.zeros_like(x)
    T = ff([2+.2*np.cos(y), cd], [cd, 3+.2*np.cos(x)])
    DT = np.stack((ff([zero, dc], [dc, -.2*np.sin(x)]),
                   ff([-.2*np.sin(y), dc], [dc, zero])), axis=-1)
    lam = .33
    R = np.linalg.inv(T+lam*J)
    DR = np.stack([-R@DT[..., i]@R for i in range(2)], axis=-1)
    b = mv(R, f)
    U = np.einsum("nijk,nj->nik", DR, f)
    E, DE = M-T, DM-DT
    C = (E-lam*J)@R
    zeta = np.einsum("nijk,njk->ni", DT, R)
    sigma = np.einsum("nijk,njk->ni", DE, R)
    div = sigma-mv(C, zeta)
    A = C+cols(C)+U
    near("TT9", div, sum((DE[..., j]@R+(E-lam*J)@DR[..., j])[..., j] for j in range(2)))
    assert np.max(abs(C-cols(C))) > .01
    for kappa in (0., .05):
        alpha = 1+kappa*Y
        mass = np.exp(-Y-.5*kappa*Y**2)
        mass /= mass.sum()
        L1u = lap+alpha[:, None]*(mv(H, f)+mv(M, u))+kappa*f*dot(f, u)[:, None]
        for phase in ([1., 1.], [1j, np.exp(.7j)]):
            p = np.array(phase)
            phi = 1+.2*np.sin(x)+1j*(.6*np.cos(y)+.1*np.sin(x-y))
            DP = np.stack([.2*np.cos(x)+.1j*np.cos(x-y),
                           -.6j*np.sin(y)-.1j*np.cos(x-y)], axis=-1)
            c2 = dot(DP, mv(cols(C), p*u))
            ce = np.einsum("nij,nij->n", H, C*p[None, :, None])
            near("TT12", mass@(alpha*phi*dot(p*u, mv(C, f))), mass@(phi*(ce+dot(u, p*div))+c2))
            main = 2*alpha*phi*dot(f, p*u)
            dterm = dot(DP, p*u-mv(cols(H), p*b)-mv(cols(C), p*u))
            comm = mv(M, p*b)-p*mv(M, b)
            rank = kappa*dot(u, f)*dot(f, p*b)
            total = phi*(dot(L1u, p*b)-np.einsum("nij,nij->n", H, A*p[None, :, None])
                         - dot(p*u, div)-dot(u, alpha[:, None]*comm)-rank)+dterm
            near("TT11,59", mass@main, mass@total)
            if kappa and phase[0] == 1.:
                assert np.all(dot(f, b) >= -1e-12)
    print("TT9,11,12,59  ordinary and tilted torus quadrature, sign and order")


def cross(a):
    a, b, c = a
    return np.array([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def quat(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:], a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qrot(q):
    v = q[1:]
    return np.eye(3)+2*q[0]*cross(v)+2*cross(v)@cross(v)


def su2():
    # Right-invariant fields have velocity e_i q. The bracket has minus sign.
    axes = np.eye(4)[1:]
    Lie = [np.stack([quat(a, e) for e in np.eye(4)], axis=1) for a in axes]
    for i, j in product(range(3), repeat=2):
        expected = sum((-2*np.cross(axes[i][1:], axes[j][1:]))[l]*Lie[l] for l in range(3))
        near("TT37 bracket", Lie[j]@Lie[i]-Lie[i]@Lie[j], expected)
    beta = 13.
    for _ in range(8):
        q = RNG.normal(size=4)
        q /= np.linalg.norm(q)
        c, a = RNG.normal(size=(2, 4))
        f = np.array([-beta*c@X@q for X in Lie])/np.sqrt(beta)
        g = np.array([a@X@q for X in Lie])/np.sqrt(beta)
        Df = np.array([[-c@Y@X@q for Y in Lie] for X in Lie])
        Dg = np.array([[a@Y@X@q/beta for Y in Lie] for X in Lie])
        B = Df+np.array([sum(-2*np.cross(axes[j][1:], axes[l][1:])*f[l]/np.sqrt(beta)
                             for l in range(3)) for j in range(3)])
        near("TT37 commutator", Df@g+Dg@f-Dg.T@f, B@g)
    # One axis of the connection matrix is the edge-to-point colour map.
    L = 3
    vertices = np.arange(L**4).reshape((L,)*4)
    n = L**4
    dst = [np.roll(vertices, -1, k).ravel() for k in range(4)]
    x = (0, 0, 0, 0)
    eye = np.eye(3*n)
    q = RNG.normal(size=(4, n, 4))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    one = np.zeros_like(q)
    one[..., 0] = 1
    def matrices(links):
        T = []
        for k in range(4):
            mat = np.zeros_like(eye)
            for i, j in enumerate(dst[k]):
                mat[3*i:3*i+3, 3*j:3*j+3] = qrot(links[k, i])
            T.append(mat)
        G = [eye-a for a in T]
        delta = sum(a.T@a for a in G)
        R = np.linalg.inv(delta+.27*eye)
        return G, delta, R
    G0, delta0, R0 = matrices(one)
    for links in (one, q):
        G, delta, R = matrices(links)
        perturb = sum(a.T@(a-b)+(a-b).T@b for a, b in zip(G, G0))
        near("TT79 factor", delta-delta0, perturb)
        near("TT79 resolvent", R-R0, -R@perturb@R0)
        inc = sum(np.sum((a@R)**2, axis=0) for a in G)
        inc0 = sum(np.sum((a@R0)**2, axis=0) for a in G0)
        d0 = sum(np.sum(((a-b)@R0)**2, axis=0) for a, b in zip(G, G0))
        d1 = sum(np.sum(((a-b)@R)**2, axis=0) for a, b in zip(G, G0))
        assert np.all((R-R0)**2 <= 2*(np.outer(inc, d0)+np.outer(d1, inc0))+1e-12)
        v = RNG.normal(size=3)
        i = vertices[x]
        j = dst[0][i]
        A = qrot(links[0, i])
        RG = R@G[0]
        z = np.zeros((3*n, 3))
        z[3*j:3*j+3] = (-cross(v)@A).T
        z[3*i:3*i+3] = (-cross(v)).T
        lhs = (z.T*RG[3*i:3*i+3]).sum()
        gamma = np.zeros(3)
        for l in (i, j):
            for c in range(3):
                a = (np.eye(3) if l == i else A)[:, c]
                gamma += cross(a).T@RG[3*i:3*i+3, 3*l+c]
        near("TT10", lhs, v@gamma)
        if links is one:
            near("TT14 flat", gamma, np.zeros(3))
        else:
            assert np.linalg.norm(gamma) > .001
        # Directional derivative of a non-flat transported Green matrix,
        # including the two connection slots on the varied axis.
        h = 2e-5
        def deform(t):
            qq = links.copy()
            qq[0, i] = quat(np.r_[np.cos(t), np.sin(t), 0., 0.], qq[0, i])
            return matrices(qq)[1:]
        dp, rp = deform(h)
        dm, rm = deform(-h)
        Gamma = np.zeros_like(eye)
        Gamma[:3, :3] = -cross(axes[0][1:])
        K = (dp-dm)/(2*h)+Gamma@delta-delta@Gamma
        near("TT9 covariant derivative", (rp-rm)/(2*h)+Gamma@R-R@Gamma, -R@K@R, 2e-8)
    print("TT9,10,14,37  SU(2) axes, brackets, star, covariant Green derivative")


def local_frame():
    # Zero extension inside a finite four-dimensional periodic grid.
    # Compute d*J by differences of translated brackets, independently
    # of dA.  Perturb honest SU(2) links and check the quadratic error.
    shape = (6,)*4+(4, 3)
    v = np.zeros(shape)
    v[(slice(2, 4),)*4] = RNG.normal(size=(2,)*4+(4, 3))
    a = RNG.normal(size=shape)
    adj = np.zeros_like(a)
    lhs = flat = 0.
    err = np.zeros(2)
    shift = lambda A, i: np.roll(A, -1, axis=i)
    for i in range(4):
        for j in range(i+1, 4):
            def read(w):
                wi, wj = w[..., i, :], w[..., j, :]
                return (wi, shift(wj, i), -shift(wi, j), -wj)
            u, z = read(v), read(a)
            J = sum(2*np.cross(u[k], u[l]) for k in range(4) for l in range(k+1, 4))
            adj[..., i, :] += J-np.roll(J, 1, axis=j)
            adj[..., j, :] += np.roll(J, 1, axis=i)-J
            lhs += np.sum(sum(z)*J)
            flat += np.sum(sum(u)**2)
            for l, t in enumerate((.001, .0005)):
                real, imag = 1., np.zeros_like(z[0])
                for w in z:
                    b = t*w
                    c = np.sqrt(1-np.sum(b*b, axis=-1, keepdims=True))
                    real, imag = (real*c-np.sum(imag*b, axis=-1, keepdims=True),
                                  c*imag+real*b+np.cross(imag, b))
                err[l] += np.sum((imag-t*sum(z))**2)
    near("TT74 adjoint", lhs, np.sum(a*adj))
    div = sum(v[..., i, :]-np.roll(v[..., i, :], 1, axis=i) for i in range(4))
    near("TT74 flat", flat+np.sum(div**2), sum(np.sum((v-shift(v, i))**2) for i in range(4)))
    assert abs(lhs) > .1 and 15.9 < err[0]/err[1] < 16.1
    print("TT74,75,79  flat curl, translated brackets, SU(2) plaquette remainder, resolvent")


def moving_center():
    # A measured circle and a reservoir on (0,1) with Y_res=logit(z).
    # R=z(1-z) d/dz, p(z)=6 z(1-z). The flow gives an explicit density.
    x = np.arange(192)[:, None]*(2*pi/192)
    z, wt = np.polynomial.legendre.leggauss(96)
    z = .5*(1+z)[None, :]
    mass = .5*wt*6*z*(1-z)*np.exp(2*np.cos(x))
    mass /= mass.sum()
    f = 2*np.sin(x)
    W = .3+np.sin(2*x)
    delta = f*W-2*np.cos(2*x)
    y = -.8*np.cos(x)+.1*np.sin(3*x)
    dy = .8*np.sin(x)+.3*np.cos(3*x)
    w = np.exp(z/2)*np.sin(2*x+z)
    wx = 2*np.exp(z/2)*np.cos(2*x+z)
    wz = .5*w+np.exp(z/2)*np.cos(2*x+z)
    for s, ds in ((0*x, 0*x), (-2*np.cos(x), f), (y, dy), (np.tanh(y), dy/np.cosh(y)**2)):
        phi = np.exp(2*s)/(1+(np.exp(s)-1)*z)**4
        dphi = (2-4*np.exp(s)*z/(1+(np.exp(s)-1)*z))*phi
        near("TT28 density", np.sum(mass*phi, axis=1), np.sum(mass, axis=1))
        lhs = np.sum(mass*phi*W*(wx-f*z*(1-z)*wz))
        rhs = np.sum(mass*w*(phi*delta+(f-ds)*W*dphi))
        near("TT27 direction", lhs, rhs)
        if s is y:
            assert abs(lhs-np.sum(mass*w*phi*delta)) > .001
    print("TT27,28,33  moving-center density and a nonzero directional charge")


def sym_function(A, f):
    x, U = np.linalg.eigh(A)
    return (U*f(x))@U.T


def finite_sweep():
    # A real Gaussian linear sector. Precision M has range one; colours
    # are visited once. Divergence of a constant vector is (M W) . x.
    n = 24
    idx = np.arange(n)
    M = 2*np.eye(n)+np.diag(RNG.uniform(.2, .7, n))
    M -= np.eye(n, k=1)+np.eye(n, k=-1)
    rt = sym_function(M, np.sqrt)
    it = np.linalg.inv(rt)
    cov = np.linalg.inv(M)
    S = np.eye(n)
    U = np.eye(n)
    for c in (1, 2, 3, 0):
        P = np.diag((idx % 4 == c).astype(float))
        C = sym_function(rt@P@rt, lambda t: np.exp(-t))
        S = S@(rt@C@it)
        U = (it@C@rt)@U
    # The L2 adjoint of a matrix acting on linear coefficients uses cov.
    Sstar = M@S.T@cov
    near("TT39", M@U, Sstar@M)
    assert np.max(abs(S@M-M@U)) > 1e-4
    P = np.diag((abs(idx-12) <= 2).astype(float))
    h = RNG.normal(size=n)
    for t in (.1, 1., 19., 751.):
        v = np.linalg.solve(np.eye(n)+t*M@P, S@h)
        W0 = np.sqrt(t)*P@v
        W = U@W0
        Q = (S@h)@cov@(S@h-v)
        near("TT45 dual", Q, np.sqrt(t)*h@W)
        near("TT45 cost", Q, W0@W0+t*W0@M@W0)
        near("TT39 support", W[abs(idx-12) > 6], 0.)
    print("TT38–45  four-colour adjoint order, finite support, two charges")


def phases_and_scales():
    for L in (128, 256, 512, 1024, 2048):
        s = int(np.sqrt(L))
        q = int(np.ceil(4*L/s))
        assert 2*q+1 <= L
        d = np.arange(1, L//2+1)
        char = np.exp(2j*np.pi*d[:, None]*np.arange(-q, q+1)/L).mean(axis=1)
        assert np.max(abs(char[d >= s])) < .13
        assert np.max(abs(char)*2*(2*q+1)*d/L) <= 1+1e-12
    n = 15
    f, u = RNG.normal(size=(2, n))
    T = RNG.normal(size=(n, n))
    M = T+T.T
    A = 1.1*M+.02*np.outer(f, f)
    for l in range(n):
        p = np.exp(2j*pi*l*np.arange(n)/n)
        w = p*u
        z = np.vdot(w, A@w).real-u@A@u
        residual = -.55*np.sum(M*np.outer(u, u)*abs(p[:, None]-p)**2)
        near("TT57 rank-one", z, residual+.02*(abs(f@w)**2-(f@u)**2))
    for r, a in product(range(1, 22), repeat=2):
        # beta=r^4, t=a^4. All exponents are exact rationals here.
        b, l = F(1, r), F(1, a*a)
        e = b**4+b*b*(l+b*b)+l*(F(1, a)+b)
        assert b*b*e <= 6*(b**6+l**2)
        assert b*b*(b**4+b*l) <= 2*(b**6+l**2)
        for N in (1, 7, 21):
            m = a**4
            L = a*a
            assert m*(1+L*L*(b**6+F(1, m))/N) == m+F(L*L, N)*(1+m*b**6)
            assert (m*b**6+L*L*b**6)/N <= 2*m*b**6/N
    print("TT23,36,56–62  low-phase averaging, signed rank correction, clock exponents")


def controls():
    v1, v3 = [1/tanh(j*pi/32) for j in (1, 3)]
    affinity = 4*v1*v3/(v1+v3)**2
    assert .759 < affinity < .760 and .437 < affinity**3 < .439
    E = lambda N: 2*asinh(sin(pi/N))
    assert abs(2**18*E(2**18)-2*pi) < 1e-8
    assert 1024*E(2**24) < .001
    assert F(2)-40*F(1, 20) == 0
    K = lambda t: 1+3*exp(-t/2)
    assert K(1)*K(3) > K(2)**2
    assert F(1, 2**24) < F(1, 1000000)
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    print("controls  compact U(1), Maxwell modes, formal BZ polynomial, thermal geometry")


def alignment():
    # Non-divisible periodic grids, parent containment and the coupling
    # of interpolated weights across adjacent lattice sites.
    L = 8*4099
    def weights(s, x):
        n = L//s
        j = x*n//L
        a, b = (j*L)//n, ((j+1)*L)//n
        return {a: (b-x)/(b-a), b: (x-a)/(b-a)}
    for s in (4, 8, 16, 32, 64, 128):
        n = L//s
        grid = np.arange(n+1)*L//n
        assert set(np.diff(grid)) <= {s, s+1}
        for x in range(-2*s, 5*s):
            p, q = weights(s, x), weights(s, x+1)
            near("TT81 partition", sum(p.values()), 1.)
            mismatch = 1-sum(min(z, q.get(y, 0.)) for y, z in p.items())
            assert 0 <= mismatch+1e-13 and mismatch <= 1/s+1e-13
            for a in p:
                for b in weights(2*s, x):
                    assert abs(a-b)+4*s <= 8*s
    # One-dimensional section of the last-scale Lipschitz truncation,
    # using commuting unit quaternions and a genuine defective edge.
    n = 127
    x = np.arange(n)
    h = .0005
    p = np.exp(1j*(x*h/3))
    dist = np.abs(x[:, None]-x)
    g = np.exp(1j*.0018*(np.arange(len(p)) >= 50))
    d = abs(np.diff(g))
    mass = np.r_[0., d*d]+np.r_[d*d, 0.]
    good = np.ones(len(p), dtype=bool)
    for rad in range(len(p)):
        ball = (dist <= rad)
        good &= (ball@mass <= h*h*ball.sum(axis=1))
    assert good.any() and not good.all()
    w = g/p
    v = sum(c*np.min(z[None, good]+3*h*dist[:, good], axis=1)
            for z, c in ((w.real, 1.), (w.imag, 1j)))
    assert min(abs(v)) > .5
    new = p*v/abs(v)
    near("TT84 good", new[good], g[good])
    assert max(abs(np.diff(new))) < 10*h
    print("TT81,84,87,89  shifted grids, endpoint coupling, normalized extension, local Green bound")


def inventory():
    tags = [int(i) for p in HERE.glob("*.md") for i in re.findall(r"\\tag\{TT([0-9]+)\}", p.read_text())]
    assert sorted(tags) == list(range(1, 92)), tags
    for p in HERE.glob("*.md"):
        for ref in re.findall(r"\]\(([^)# ]+)(?:#[^)]*)?\)", p.read_text()):
            if "://" not in ref:
                assert (p.parent/ref).is_file(), (p.name, ref)
    print("TT1–91  unique equation labels and local references")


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
    inventory()
    matrix_cutoff()
    periodic()
    su2()
    local_frame()
    moving_center()
    finite_sweep()
    phases_and_scales()
    alignment()
    controls()
    print("largest scaled numerical residual %.3g (%s)" %
          (max(ERRORS.values()), max(ERRORS, key=ERRORS.get)))
    if args.lean:
        lean()
