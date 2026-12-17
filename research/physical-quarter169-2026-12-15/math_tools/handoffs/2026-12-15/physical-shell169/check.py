"""Offline, deterministic, read-only finite checks for SH1–36."""
from argparse import ArgumentParser
from itertools import product, combinations
from math import pi, sin, asinh, sqrt, log, exp, tanh
import os
from pathlib import Path
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(169)
worst = {}


def close(name, actual, expected, tol=2e-10):
    x = np.asarray(actual)
    y = np.asarray(expected)
    err = float(np.max(np.abs(x-y)) / max(1., float(np.max(np.abs(y)))))
    if not err <= tol:
        raise AssertionError((name, err, x, y))
    worst[name] = max(worst.get(name, 0.), err)


def geometry():
    """SC2 colors and SH10/SH33 private edges on an actual 8^4 torus."""
    L = 8
    def step(x, i, n=1):
        return tuple((v + n*(j == i)) % L for j, v in enumerate(x))

    def color(e):
        x, i = e
        a, b = i >> 1, i & 1
        c = 2*b + (a ^ b)
        for j in range(4):
            if x[j] & 1:
                c ^= i ^ j
        return c

    adj = {}
    faces = 0
    for x in product(range(L), repeat=4):
        for i, j in combinations(range(4), 2):
            p = ((x, i), (x, j), (step(x, i), j), (step(x, j), i))
            assert {color(e) for e in p} == {0, 1, 2, 3}
            for e in p:
                adj.setdefault(e, set()).update(f for f in p if f != e)
            faces += 1
    assert faces == 6*L**4 and len(adj) == 4*L**4
    for (x, i), nb in adj.items():
        assert len(nb) == 18
        private = {(step(x, j, s), i) for j in range(4) if i != j for s in (-1, 1)}
        assert private <= nb and all(not adj[z] & private for z in private)
        assert len(private) == 6
    anchors = {(x, 0) for x in product(range(0, L, 4), repeat=4)}
    satellites = {(step(x, 1), 0) for x, _ in anchors}
    for group, other in ((anchors, satellites), (satellites, anchors)):
        for e in group:
            assert not adj[e] & group and len(adj[e] & other) == 1
    print("SC2 and two private-edge layouts:", len(adj), "edges,", faces, "faces")


def unit(x):
    return x/np.linalg.norm(x)


def mul(q, p):
    return np.r_[q[0]*p[0] - q[1:] @ p[1:],
                 q[0]*p[1:] + p[0]*q[1:] + np.cross(q[1:], p[1:])]


def frame(q):
    return np.array([mul(a, q) for a in np.eye(4)[1:]]).T


def brackets():
    """SH7–9 from directional derivatives, including a singular mixed block."""
    eye = np.eye(3)
    for n in range(72):
        x, y, p, q = (unit(RNG.standard_normal(4)) for _ in range(4))
        O = np.stack([mul(mul(p, a), q) for a in np.eye(4)], axis=1)
        if n % 3:
            O[:, 1:] *= -1
        if n % 4 == 0:
            y = O.T @ frame(x)[:, 0]
        B = -frame(x).T @ O @ frame(y)
        sv = np.linalg.svd(B, compute_uv=False)
        close("SH8 singular values", sv[:2], np.ones(2))
        if n % 4 == 0:
            assert sv[-1] < 1e-12
        # Derivative of g in a direction supported on a different edge.
        H = np.zeros((9, 9))
        H[:3, 3:6] = B
        H[3:6, :3] = B.T
        g = RNG.standard_normal(9)
        def X(i, j, a=g):
            v = np.zeros_like(a)
            v[i] += a[j]
            v[j] -= a[i]
            return v

        def comm(i, j, k, l):
            return X(k, l, H @ X(i, j)) - X(i, j, H @ X(k, l))

        cols = []
        for i in range(3):
            for k, l in combinations(range(3, 6), 2):
                close("SH7 brackets", comm(i, 6, k, l),
                      H[i, l]*X(k, 6)-H[i, k]*X(l, 6))
                cols.append(H[i, l]*eye[k-3]-H[i, k]*eye[l-3])
            for v in range(3, 6):
                close("SH9 sign", comm(i, 6, v, 7), H[i, v]*X(6, 7))
        C = np.stack(cols)
        G = C.T @ C
        close("SH8 Gram", G, np.trace(B.T @ B)*np.eye(3) - B.T @ B)
        assert np.linalg.eigvalsh(G)[0] > .9999999999
        close("SH8 left inverse", np.linalg.solve(G, C.T) @ C, eye)
        # Verify exactly the energy compensation in two independent sets of
        # force coordinates. These algebraic checks do not sample a gauge law.
        a, b, w, d, f = RNG.normal(size=(5, 13))
        r, s = a / (a @ a), b / (b @ b)
        formal = np.outer(w, s) * (np.outer(d, b)-np.outer(a, f))
        close("SH15 reservoir", formal.sum(), w @ d - (a @ w)*(s @ f))
        formal = np.outer(r, s) * (np.outer(d, b)-np.outer(a, f))
        close("SH17 transfer", formal.sum(), r @ d-s @ f)


def cost():
    """SH2 Fourier inverse, SH18 row norm and zero-mode tests."""
    for L in (8, 12, 16):
        shape = (L,)*4
        k = 2*pi*np.arange(L)/L
        omega = sum((2-2*np.cos(k)).reshape([L if t == j else 1 for t in range(4)])
                    for j in range(4))
        a = RNG.normal(size=shape) + .2
        fa = np.fft.fftn(a, norm="ortho")
        for m in (1, 7*L**2, L**4):
            B = np.fft.ifftn(fa / (omega+1/m), norm="ortho").real
            r = B/m
            F = [B-np.roll(B, -1, axis=j) for j in range(4)]
            div = sum(G-np.roll(G, 1, axis=j) for j, G in enumerate(F))
            close("SH2 divergence", div+r, a)
            energy = sum(np.sum(G**2) for G in F) + m*np.sum(r**2)
            close("SH2 cost", energy, (np.abs(fa)**2/(omega+1/m)).sum())
            alt = [f+RNG.normal(size=shape) for f in F]
            alt_r = a-sum(G-np.roll(G, 1, axis=j) for j, G in enumerate(alt))
            assert energy <= sum(np.sum(G**2) for G in alt)+m*np.sum(alt_r**2)
            close("SH2 zero frequency", abs(fa.flat[0])**2*m, a.mean()**2*L**4*m)
            assert np.mean(omega/(omega+1/m)**2) < 1
            green = np.fft.ifftn(1/(omega+1/m)).real
            assert np.min(green) > -1e-12
            close("SH39 Green mass", green.sum(), m)
            for p in (1., 1.25, 1.75):
                exponent = np.inf if p == 1 else p/(p-1)
                assert np.linalg.norm(green.ravel(), ord=exponent) <= 10*(1+m/L**(4/p))
            signed = a-a.mean()
            spec = np.abs(np.fft.fftn(signed))**2
            corr = np.fft.ifftn(spec).real
            pooled = np.sum(spec/(omega+1/m))/L**4
            close("SH39 pooled covariance", np.sum(green*corr), pooled)
            assert pooled <= np.sum(green*np.maximum(0, corr))+1e-9
        # Localized delta and exactly constant fields exercise both ends.
        for b in (np.ones(shape), np.eye(L**2).reshape(shape), a):
            weight = sum((np.minimum(np.arange(L), L-np.arange(L))**2).reshape(
                [L if t == j else 1 for t in range(4)]) for j in range(4))
            num = (np.abs(np.fft.fftn(b, norm="ortho"))**2 /
                   np.maximum(omega, 1/L**2)).sum()
            assert num <= 10*np.sum((1+weight)*b*b)


def spectrum():
    """Projection products and SH6 with actual signed pair reports."""
    p = np.array([.18, .2, .19, .21, .22])
    M = len(p)
    states = list(product(range(M), repeat=2))
    wt = np.array([p[i]*p[j] for i, j in states])
    I = np.eye(M*M)
    def project(key):
        proj = np.zeros_like(I)
        keys = np.array([key(i, j) for i, j in states])
        for k in set(keys):
            column = np.sqrt(wt)*(keys == k)
            proj += np.outer(column, column)/(column @ column)
        return proj

    # Finite reversible model. These auxiliary projections preserve
    # the sum of the two labels and have extra fixed directions.
    Q = project(lambda i, j: 16*(i+j)+abs(i-j))
    H = project(lambda i, j: 16*(i+j)+i//2)
    P = project(lambda i, j: 16*(i+j)+(i+1)//3)
    B = Q @ H @ Q
    T = B @ P @ B
    G = 3*I-Q-H-P
    assert np.linalg.norm(Q @ H-H @ Q) > .01
    assert np.linalg.norm(T @ G-G @ T) > .01
    for m in (1, 3, 97):
        A = I - np.linalg.matrix_power(T, m)
        Gm = I - np.linalg.inv(I + m*G)
        assert np.linalg.eigvalsh(A*1000-Gm)[0] > -2e-10
        assert np.linalg.eigvalsh(Gm*1000-A)[0] > -2e-10

    # A different product with nonzero negative exchange tickets.
    P = project(lambda i, j: i+j)
    for eps in (.01, .25, .9):
        T = (1-eps)*I + eps*P
        for m in (1, 7, 100):
            U = np.linalg.matrix_power(T, m)
            K = (U/np.sqrt(wt[:, None]))*np.sqrt(wt)
            Gdot, signs, no_swap = [], [], []
            for j, k in combinations(range(M), 2):
                b = np.array([int((a, b) == (j, k))-int((a, b) == (k, j))
                              for a, b in states])
                f = b*np.sqrt(wt/(2*p[j]*p[k]))
                Gdot.append(f @ U @ f)
                index, rev = states.index((j, k)), states.index((k, j))
                signs.append(K[index, index] - K[index, rev])
                no_swap.append(K[index, index])
            close("SH6 exchange", Gdot, signs)
            close("SH6 signed mean", np.mean(signs), (1-eps)**m)
            assert np.mean(no_swap) > np.mean(signs) + .00001
    for i, j, k, l in product(range(M), repeat=4):
        e = np.eye(M)
        h = e[i]-e[j]-e[k]+e[l]
        B = np.outer(e[i], e[j])-np.outer(e[k], e[l])
        norm2 = np.linalg.norm(np.triu(B-B.T, 1))**2
        assert h @ h <= 8*norm2+1e-12
    # A Rayleigh quotient of 1/m need not give constant loss at time m.
    m = 10000
    loss = 1/m+(1-1/m)*(1-(1-m**-3)**m)
    assert 0 < loss < 2/m


def scalar_clock():
    for m in (1, 2, 4, 32, 10**5, 10**10):
        lam = np.r_[0., np.logspace(-14, 3, 1001)]
        y = m * lam
        p = -np.expm1(-y)
        q = (y/(1+y))*np.exp(-lam)
        assert np.all(q <= p + 2e-15)
        assert np.all(q + 2e-15 >= .5*(p + np.expm1(-lam)))
        assert np.all(q + 2e-15 >= y/(1+y)**2 * np.exp(-lam))
        assert np.all(q + 2e-15 >= (y/(1+y))**2 * np.exp(-2*lam))


def qexp(v):
    r = np.linalg.norm(v)
    return np.r_[np.cos(r), np.sinc(r/pi)*v]


def local_covariance():
    """Finite quadrature for the SH31 law inside the SH33 witness."""
    targets = np.eye(6)-np.ones((6, 6))/6
    contrast = np.vstack((targets, np.ones((1, 6))/3))
    close("SH33 six columns", np.linalg.eigvalsh(contrast.T @ contrast),
          [2/3, 1, 1, 1, 1, 1])
    eig = []
    for beta in (8, 16, 64, 512, 4096):
        R, S = [np.array([qexp((v+np.array([1., 0., 0.]))/sqrt(beta))
                          for v in targets[:, offset:offset+3]]) for offset in (0, 3)]
        h, k = [np.linalg.norm(x.sum(axis=0)) for x in (R, S)]
        n, m = R.sum(axis=0)/h, S.sum(axis=0)/k
        total = beta*(h+k-R[:, 0].sum()-S[:, 0].sum())
        assert h > 4 and k > 4 and 4 <= total <= 8
        # A discrete quadrature in z and an exact two-design for each angle.
        theta = pi*np.arange(1, 65)/65
        z = total*(1+np.cos(theta))/2
        t = 1-z/(beta*h)
        u = 1-(total-z)/(beta*k)
        p = np.sin(theta)**2 * np.sqrt((1+t)*(1+u))
        p /= p.sum()
        g, j = R @ n, S @ m
        cov = beta**2/3*((p @ (1-t*t))*(R @ R.T-np.outer(g, g)) +
                         (p @ (1-u*u))*(S @ S.T-np.outer(j, j)))
        var = p @ (z-p @ z)**2
        cov += var*np.outer(g/h+j/k, g/h+j/k)
        def points(a, v):
            ang = np.vstack((frame(v).T, -frame(v).T))
            return a[:, None, None]*v + np.sqrt(1-a*a)[:, None, None]*ang
        X = points(t, n) @ R.T
        Y = points(u, m) @ S.T
        energy = beta*(X[:, :, None, :]-Y[:, None, :, :])
        r = energy.reshape(-1, 6)
        weights = np.repeat(p/36, 36)
        centered = r-weights @ r
        direct = (centered.T*weights) @ centered
        close("SH32 radial sign", direct, cov, 2e-8)
        eig.append(np.linalg.eigvalsh(cov)[0])
        # Wrong sign leaves the paired total sum fixed.
        e = np.ones(6)
        assert var*(e @ (g/h-j/k))**2 < 1e-20
        assert var*(e @ (g/h+j/k))**2 > 1.
    print("SH33 local witness, minimum eigenvalues:", " ".join("%.5f" % x for x in eig))
    assert min(eig) > .1


def kernel():
    """Finite analogue of SH35 with mixtures of centered uniform sums."""
    q = np.ones(5)/5
    for _ in range(18):
        q = np.convolve(q, np.ones(5)/5)
    a = len(q)//2
    close("SH35 reflection", q[:a], q[-1:-1-a:-1])
    assert np.min(np.diff(q[:a+1])) > -1e-15
    shifts = (-10, 0, 14)
    K = np.array([np.roll(np.pad(q, 30), s) for s in shifts])
    p = np.array([.2, .5, .3])
    mean = p @ K
    joint = (K.T*p) @ K
    c = q[a+2]/q[a]
    center = len(mean)//2
    for i in range(2, len(mean)-2):
        right = sum(p[j]*K[j, i] for j, s in enumerate(shifts) if center+s >= i)
        sense = 1 if 2*right >= mean[i] else -1
        for d in (1, 2):
            assert joint[i, i+sense*d] + 1e-15 >= c*mean[i]**2/4


def controls():
    for N in (128, 1024, 8192):
        square = 2*N*asinh(sin(pi/N))
        long_axis = 2*N*asinh(sin(pi/(64*N)))
        assert abs(square-2*pi) < 24/N**2
        assert abs(long_axis-2*pi/64) < 24/N**2
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    a = 4*v1*v3/(v1+v3)**2
    assert .759 < a < .760 and .437 < a**3 < .439
    close("UV pair", 2*4*sin(pi/4)**2, 4)
    for n in (1, 64):
        N = 256
        angles = (2*pi*n/N)*np.arange(N)
        modes = np.stack((np.cos(angles), np.sin(angles)))*sqrt(2/N)
        lam = 4*sin(pi*n/N)**2
        trace = lam*np.sum(modes**2, axis=0)
        close("centered Gaussian diagonal trace", trace, np.full(N, 2*lam/N))
        close("orthogonal Fourier modes", modes @ modes.T, np.eye(2))
    L, beta = 1024, 16
    def C(t):
        return (1-1/L**2)*exp(-t/beta)+exp(-t/L**2)/L**2
    assert log(C(0)/C(1)) > .0624 and log(C(512)/C(513)) < 1e-6
    assert 2-40*(1/20) == 0
    K = lambda t: 1+3*exp(-t/2)
    assert K(1)*K(3) > K(2)**2
    assert 1/2**20 < 1e-6  # fixed physical Zc and a growing u_n


def lean():
    root = HERE.parents[3]/"VerifiedCore"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("an existing read-only Mathlib cache is needed")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", "Audit.lean"], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0 finite algebra passed")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O to enable all checks")
    geometry()
    brackets()
    cost()
    spectrum()
    scalar_clock()
    local_covariance()
    kernel()
    controls()
    print("finite numerical checks passed, max scaled residual %.3g" % max(worst.values()))
    if opts.lean:
        lean()
