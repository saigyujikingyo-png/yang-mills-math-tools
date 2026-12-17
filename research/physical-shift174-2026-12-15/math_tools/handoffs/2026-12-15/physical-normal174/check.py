"""Independent deterministic finite checks for NR1–96. No Markov chain or file output."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from itertools import combinations, permutations, product
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(17420261217)
J2 = np.array([[0, 0, -1, 1], [0, 0, 1, -1],
               [1, -1, 0, 0], [-1, 1, 0, 0]], dtype=int)


def ma(x):
    return float(np.max(np.abs(x), initial=0))


def step(x, i):
    return x[:i] + (x[i]+1,) + x[i+1:]


def mul(a, b):
    x, y = a[..., :1], b[..., :1]
    u, v = a[..., 1:], b[..., 1:]
    return np.concatenate([x*y - np.sum(u*v, axis=-1, keepdims=True),
                           x*v + y*u + np.cross(u, v)], axis=-1)


def inv(a):
    return a * np.array([1., -1., -1., -1.])


def eQ(a):
    norm = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.concatenate([np.cos(norm), a*np.sinc(norm/np.pi)], axis=-1)


def logQ(a):
    v = a[..., 1:]
    v0 = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.arctan2(v0, a[..., :1])
    return v/np.sinc(ang/np.pi)


def apply(M, v):
    return (M @ v.reshape(len(v), -1)).reshape((M.shape[0],) + v.shape[1:])


def mix(M, v):
    """Identity on the two sums. Complex M on normalized replica differences."""
    diff = ((v[:, 0]-v[:, 1]) + 1j*(v[:, 2]-v[:, 3]))/2
    y = apply(M, diff)
    a, b = (v[:, 0]+v[:, 1])/2, (v[:, 2]+v[:, 3])/2
    return np.stack((a+y.real, a-y.real, b+y.imag, b-y.imag), axis=1)


def expm(M):
    k = 0
    while np.linalg.norm(M, np.inf) > 0.25:
        M = M/2
        k += 1
    eye = np.eye(len(M))
    ans = eye.copy()
    for n in range(18, 0, -1):
        ans = eye+M @ ans/n
    for _ in range(k):
        ans = ans @ ans
    return ans


class Box:
    def __init__(self, shape):
        verts = list(product(*(range(x+1) for x in shape)))
        self.shape = shape
        k = len(shape)
        def inside(x):
            return all(0 < a < b for a, b in zip(x, shape))
        self.vertices = verts
        self.vid = {x: j for j, x in enumerate(verts)}
        self.points = [x for x in verts if inside(x)]
        self.V = np.array([self.vid[x] for x in self.points])
        self.edges = [(x, i) for x in verts for i in range(k) if x[i] < shape[i]]
        self.orig = np.array([self.vid[x] for x, _ in self.edges])
        self.dest = np.array([self.vid[step(x, i)] for x, i in self.edges])
        self.grad = np.zeros((len(self.edges), len(verts)), dtype=int)
        self.grad[np.arange(len(self.edges)), self.orig] = -1
        self.grad[np.arange(len(self.edges)), self.dest] = 1
        eid = {edge: j for j, edge in enumerate(self.edges)}
        self.eid = eid
        self.I = np.flatnonzero(np.any(self.grad[:, self.V], axis=1))
        self.W = np.setdiff1d(np.arange(len(self.edges)), self.I)
        self.delta = self.grad[:, self.V].T
        self.b0 = self.delta[:, self.I]
        self.Lap = self.b0 @ self.b0.T
        face_list = [(x, i, j) for x in verts for i, j in combinations(range(k), 2)
                     if x[i] < shape[i] and x[j] < shape[j]]
        corners = np.array([[eid[x, i], eid[step(x, i), j], eid[step(x, j), i], eid[x, j]]
                            for x, i, j in face_list])
        self.sign = np.array([1, 1, -1, -1], dtype=int)
        D = np.zeros((len(corners), len(self.edges)), dtype=int)
        D[np.arange(len(corners))[:, None], corners] = self.sign
        mask = np.any(D[:, self.I], axis=1)
        self.faces = [p for p, keep in zip(face_list, mask) if keep]
        self.fv = np.array([self.vid[x] for x, i, j in self.faces])
        self.idx, self.D = corners[mask], D[mask]
        self.b2 = self.D[:, self.I]
        self.T = self.b0.T @ self.b0 + self.b2.T @ self.b2
        self.K = np.linalg.solve(self.T, self.b2.T)
        self.P = self.b2 @ self.K
        assert not np.any(self.b0 @ self.b2.T)
        assert ma(self.b0 @ self.K) < 2e-14
        assert ma(self.P @ self.P-self.P) < 3e-14

    def curvature(self, z):
        # Face order is computed from the actual incidence, without a BCH approximation.
        q = eQ(z[self.idx] * self.sign[None, :, None, None])
        p = mul(mul(q[:, 0], q[:, 1]), mul(q[:, 2], q[:, 3]))
        assert ma(np.sum(p*p, axis=-1)-1) < 8e-15
        f = p[..., 1:]*np.sqrt(2/(1+p[..., :1]))
        assert ma(np.sum(f*f, axis=-1)/2-(1-p[..., 0])) < 4e-15
        return f

    def gamma(self, z):
        return self.curvature(z)-apply(self.D, z)

    def cubic(self, z):
        u = z[self.idx] * self.sign[None, :, None, None]
        return sum(np.cross(u[:, i], u[:, j]) for i, j in combinations(range(4), 2))

    def matrices(self, angle, mu):
        """Angle is an unscaled real vector at vertices. Matrices act on complex differences."""
        D, D0, I = self.D, self.delta, self.I
        t, t2, t0 = (angle[k] for k in [self.orig, self.fv, self.V])
        c2 = D*(t[None, :]-t2[:, None])
        c0 = D0*(t[None, :]-t0[:, None])
        G = np.linalg.inv(self.T+mu**2*np.eye(len(I)))
        L0 = np.diag(t)
        L0[I] -= G @ (self.b2.T @ c2 + self.b0.T @ c0)
        U = np.diag(np.exp(1j*t))
        # Dense exponentiation on the nontrivial columns. The rest are diagonal.
        cols = np.union1d(I, np.flatnonzero(np.any(self.D != 0, axis=0)))
        A = U.copy()
        A[np.ix_(cols, cols)] = expm(1j*L0[np.ix_(cols, cols)])
        AI = A[np.ix_(I, I)]
        assert abs(abs(np.linalg.det(AI))-1) < 5e-12
        assert ma(A[self.W]-U[self.W]) < 4e-13
        for B, W, c in [(D, t2, c2), (D0, t0, c0)]:
            b = B[:, I]
            Q = np.eye(len(B))-b @ G @ b.T
            assert ma(B@L0-W[:, None]*B-Q@c) < 1e-13
            assert ma((Q @ B)[:, I]-mu**2*b@G) < 1e-13
            assert ma((Q @ B)[:, self.W]-Q @ B[:, self.W]) < 1e-13
            # Independently differentiate the two real energies on the complex plane.
            x = RNG.normal(size=len(t)) + 1j*RNG.normal(size=len(t))
            y = 1j*(L0 @ x)
            dot0 = (np.vdot(B @ x, B @ y)).real
            dot1 = (np.vdot(Q @ B @ x, 1j*c @ x)).real
            assert abs(dot0-dot1) < 2e-10
            dd0 = (np.vdot(B@y, B@y) + np.vdot(B@x, B@(1j*L0@y))).real
            DD = (Q @ B @ L0-W[:, None]*(Q@B))
            DC = (c @ L0-W[:, None]*c)
            dd1 = (np.vdot(1j*DD@x, 1j*c@x)-np.vdot(Q@B@x, DC@x)).real
            assert abs(dd0-dd1) < 2e-10
        R2 = np.diag(np.exp(1j*t2))
        E = D@A-R2@D
        EI, Kmu, R = E[:, I], G @ self.b2.T, R2.conj().T
        Sstar = R @ (np.eye(len(D))-EI @ Kmu @ R)
        rhs = R @ (E-EI @ Kmu @ D-EI @ Kmu @ R @ E)
        assert ma(Sstar @ D @ A-D-rhs) < 2e-12
        W = np.setdiff1d(np.arange(len(t)), I)
        # The longitudinal piece is a genuine gradient with zero wall values.
        x = RNG.normal(size=len(t))
        v = np.linalg.solve(self.Lap+mu**2*np.eye(len(self.Lap)), self.delta@x)
        src = x[I]-Kmu @ D @ x
        assert ma(src-(mu**2*G @ x[I]+self.b0.T @ v-Kmu @ D[:, W] @ x[W])) < 1e-12
        return A, Sstar.conj().T, U, R2

    def transport(self, z, A, S):
        a = mix(A, z)
        old = mix(S, self.gamma(z))
        y = a.copy()
        for _ in range(9):
            y[self.I] = a[self.I]-apply(self.K, self.gamma(y)-old)
        err = y[self.I]-a[self.I]+apply(self.K, self.gamma(y)-old)
        assert ma(err) < 3e-14
        return y


def flow_tests():
    sizes = [(2,)*4, (2, 2, 3, 2), (2, 2, 2, 4), (2, 3, 2, 3)]
    maxima = np.zeros(5)
    count = 0
    for shape in sizes:
        q = Box(shape)
        for index, mu in enumerate((0., 0.15, 0.5, 1.7)):
            angle = RNG.uniform(-.8, .8, len(q.vertices))
            A, S, R, R2 = q.matrices(angle, mu)
            z = .0007*RNG.normal(size=(len(q.edges), 4, 3))
            y = q.transport(z, A, S)
            w = mix(A, z)
            b = q.gamma(y)-mix(S, q.gamma(z))
            H = apply(np.eye(len(q.faces))-q.P, apply(q.D, w))
            Dy = apply(q.D, w)
            Dz = apply(q.D, z)
            s = mix(S, q.gamma(z))
            v = s+apply(np.eye(len(q.faces))-q.P, b)
            f, fy = q.curvature(z), q.curvature(y)
            assert ma(fy-Dy-v) < 3e-14
            assert ma(y[q.W]-mix(R, z)[q.W]) < 3e-14
            assert ma(apply(q.delta, y-w)) < 3e-14
            p = np.sum(fy*fy-f*f)/2
            term = np.sum((mix(S.conj().T, Dy)-Dz)*q.gamma(z))
            ans = np.sum(Dy*Dy-Dz*Dz)/2+term+np.sum(H*b)+np.sum(v*v-q.gamma(z)**2)/2
            assert abs(p-ans) < 2e-15
            maxima = np.maximum(maxima, [ma(fy-Dy-v), abs(p-ans),
                ma(S.conj().T @ S-np.eye(len(S))), abs(term), abs(np.sum(H*b))])
            # Invert from the full nonlinear output, without replaying the fixed point forward.
            Ainv = np.linalg.inv(A)
            z1 = mix(Ainv, y)
            for _ in range(9):
                c = y.copy()
                c[q.I] += apply(q.K, q.gamma(y)-mix(S, q.gamma(z1)))
                z1 = mix(Ainv, c)
            assert ma(z1-z) < 2e-13
            count += 1
        for a in (0., np.pi):
            A, S, R, R2 = q.matrices(np.full(len(q.vertices), a), .4)
            assert ma(A-R) < 5e-13 and ma(S-R2) < 5e-13
            y = q.transport(z, A, S)
            assert ma(y-(z if a == 0 else z[:, [1, 0, 3, 2]])) < 1e-13
    assert all(maxima[2:] > [1e-4, 1e-13, 1e-13])
    print("NR1–26     ", count, "flows + 8 endpoints, residuals and nonzero terms",
          *(f"{v:.5g}" for v in maxima))


def diff(f, x, h=3e-7):
    directions = np.eye(x.size).reshape((-1,) + x.shape)
    return np.column_stack([((f(x+h*u)-f(x-h*u))/(2*h)).ravel() for u in directions])


def jacobian_test():
    box = Box((2,)*4)
    z = .001*RNG.normal(size=(len(box.edges), 4, 3))
    I = box.I
    x = z[I]
    A, S, _, _ = box.matrices(RNG.uniform(-.45, .45, len(box.vertices)), .3)
    def whole(field, interior):
        out = field.copy()
        out[I] = interior
        return out
    def trans(x):
        return box.transport(whole(z, x), A, S)[I]
    y = box.transport(z, A, S)
    def direct_s(x):
        return apply(box.K, mix(S, box.gamma(whole(z, x))))
    def direct(x):
        return apply(box.K, box.gamma(whole(y, x)))
    M = diff(trans, x)
    U = diff(lambda w: mix(A[np.ix_(I, I)], w), x)
    Y, Z = diff(direct, y[I]), diff(direct_s, x)
    defect = ma((np.eye(x.size)+Y) @ M-U-Z)
    assert defect < 4e-9
    det = lambda t: np.linalg.slogdet(t)[1]
    measured = det(M)
    predicted = det(U+Z)-det(np.eye(x.size)+Y)
    assert abs(measured-predicted) < 2e-8 and abs(det(U)) < 2e-8
    def density(z):
        return 2*np.log(np.sinc(np.linalg.norm(z, axis=-1)/np.pi)).sum()
    print(f"NR27–30     {x.size} real columns, differential {defect:.4g}, "
          f"logJac {measured:.6g}, Haar change {density(y)-density(z):.6g}")


def obstruction():
    """Exact integer witnesses for zero and nonzero wall, mu=0 right derivative."""
    q = Box((2,)*4)
    I = q.I
    # Four pairs of normal edges. T^{-1}=(14 I-T)/48 for each pair.
    Tinv = 14*np.eye(len(I), dtype=int)-q.T
    assert np.array_equal(Tinv @ q.T, 48*np.eye(len(I), dtype=int))
    K48 = Tinv @ q.b2.T
    Q48 = 48*np.eye(len(q.faces), dtype=int)-q.b2 @ K48
    assert not np.any(Q48 @ q.b2)
    assert np.any(Q48 @ q.D[:, q.W])
    z = np.zeros((len(q.edges), 4, 3), dtype=int)
    for j, (x, i) in enumerate(q.edges):
        if i == 0 and x == (0, 0, 1, 1):
            z[j, 0, 0] = 1
        if i == 1 and x == (1, 0, 1, 1):
            z[j, 0, 1] = 1
        if i == 0 and x == (0, 1, 1, 1):
            z[j, 0, 2] = -1
    wall = F(int(np.sum(apply(Q48 @ q.D, z)*q.cubic(z))), 48)
    assert wall == F(17, 24)
    found = None
    # Deterministically enumerate a sparse transverse source with three face columns.
    for ii, jj, kk in combinations(range(len(q.faces)), 3):
        z[:] = 0
        z[I, 0, 0] = q.b2[ii]
        z[I, 0, 1] = q.b2[jj]
        z[I, 2, 2] = q.b2[kk]
        assert not np.any(apply(q.delta, z))
        assert not np.any(48*z[I]-apply(K48 @ q.D, z))
        # Angle field x -> x_0, signed generator J2/2.
        phi = np.array([x[0] for x in q.vertices])
        C = q.D*(phi[q.orig][None, :]-phi[q.fv][:, None])
        jet96 = np.einsum("ij,bjv->biv", J2, apply(Q48 @ C, z))
        cost = F(int(np.sum(jet96*q.cubic(z))), 96)
        if cost:
            found = (ii, jj, kk), cost
            break
    assert found == ((0,1,6), F(1))
    # Keep the transverse source fixed and approach zero mass. This is a finite box check.
    gains = []
    x = z.reshape(len(z), -1)
    for mu in (1., 1/2, 1/4, 1/8, 1/16, 1/32):
        G = np.linalg.inv(q.T+mu**2*np.eye(len(I)))
        K = G @ q.b2.T
        Q = np.eye(len(q.faces))-q.b2 @ K
        r = x.copy().astype(float)
        r[I] -= K @ (q.D @ x)
        assert ma(r[I]-mu**2*G@x[I]) < 2e-14
        def cubic_form(x):
            jet = (Q @ C @ x).reshape(len(q.faces), 4, 3)
            return np.sum(np.einsum("ij,bjv->biv", J2, jet)*q.cubic(z))/2
        bare, dual = cubic_form(x), cubic_form(r)
        assert abs(bare-1) < 2e-14
        assert abs(dual-mu**2*(7+mu**2)/((7+mu**2)**2-1)) < 2e-14
        gains.append(dual)
    assert all(0.20 <= gains[i+1]/gains[i] <= 0.31 for i in range(len(gains)-1))
    print("NR14        finite transverse dual jets", *(f"{v:.5g}" for v in gains))
    print("NR13–16     exact wall", str(wall), "bare face defect", found,
          "dual derivative 0 on this transverse source")


def gauge_tests():
    count, worst = 0, np.zeros(4)
    for shape in ((2, 3), (5, 6), (2, 3, 4), (5, 4, 3), (2, 3, 2, 3), (3,)*4):
        b = Box(shape)
        R = b.grad[:, b.V]
        V = b.V
        d = np.linalg.solve(b.Lap, b.delta)
        proj = R @ d
        assert ma(proj @ proj-proj) < 1e-13
        for _ in range(5):
            base = eQ(RNG.normal(size=(len(b.edges), 3))*.02)
            a = eQ(RNG.normal(size=(len(b.vertices), 3))*.05)
            y = mul(mul(a[b.orig], base), inv(a[b.dest]))
            v = np.concatenate((np.zeros((len(y), 1)), base[:, 1:]), axis=1)
            z = np.concatenate((np.zeros((len(y), 1)), logQ(y)), axis=1)
            aa = a-np.array([1., 0., 0., 0.])
            err = b.grad @ aa-(v-z)
            H = aa.copy()
            H[V] = 0
            H[V] -= d @ (b.grad @ H)
            rhs = H.copy()
            rhs[V] += d @ (v-z+err)
            rhs2 = v-proj@v+proj@z-b.grad @ H+err-proj@err
            x = RNG.normal(size=H[V].shape)
            diff0 = np.sum((b.grad @ H + R @ x)**2)-np.sum((b.grad @ H)**2)
            leftover = np.sum((R @ x)**2)
            u, w = np.linalg.norm(base-[1., 0., 0., 0.], axis=1), np.linalg.norm(z, axis=1)
            scale = u*u+w*w+u*np.linalg.norm(aa[b.orig], axis=1)+w*np.linalg.norm(aa[b.dest], axis=1)
            vals = [ma(rhs-aa), ma(rhs2[b.I]-z[b.I]), abs(diff0-leftover),
                    np.max(np.linalg.norm(err, axis=1)/scale)]
            worst = np.maximum(worst, vals)
            count += 1
    assert np.all(worst < [1e-12, 1e-12, 1e-10, 2.])
    print("NR64–77    ", count, "relative gauges, maximal errors and error ratio",
          *(f"{x:.5g}" for x in worst))


def trial_and_average():
    """Independent finite covariance bound and one-dimensional average commutators."""
    rng = np.random.default_rng(174131)
    ratios = []
    for k in (3, 4):
        for n in (3, 4):
            shape = (n,)*k
            size = n**k
            # A covariance with no translation invariance, and a local contraction.
            L = rng.normal(size=(size, size+13))/np.sqrt(size)
            C = L @ L.T
            norm = np.linalg.norm(C)
            vals = rng.uniform(-1, 1, size)
            for length in range(1, n+1):
                A = np.ones((1, 1))
                U = (np.arange(n)[:, None]-np.arange(n)[None, :]) % n
                for _ in shape:
                    A = np.kron(A, (U < length)/length)
                A = A*vals[None, :]
                assert np.linalg.norm(A)**2 <= size/length**k + 5e-13
                Q = A.T @ A
                val = np.sum(C*Q)
                bound = norm*np.sqrt(size/length**k)
                assert val <= bound + 1e-11
                ratios.append(val/bound)
    count = 0
    for n in range(5, 55):
        x = rng.normal(size=n)
        phi = rng.normal(size=n+2)
        for length in range(1, n+1):
            # Zero extension on both sides, with every output of the moving average.
            y = np.convolve(x, np.ones(length)/length)
            assert np.linalg.norm(y) <= np.linalg.norm(x)+1e-13
            assert np.linalg.norm(np.diff(y)) <= 2*np.linalg.norm(x)/length+1e-13
            h = np.convolve(phi, np.ones(length)/length)
            err = h[length-1:len(phi)]-phi[:len(phi)-length+1]
            assert np.linalg.norm(err) <= length*np.linalg.norm(np.diff(phi))+1e-13
            count += 1
    print("NR31–44    ", len(ratios), "3D/4D covariance contractions, largest ratio",
          f"{max(ratios):.5g}, {count} zero-extended averages")


def grid_test():
    cases = 0
    worst = 0
    for width in range(1, 41):
        for m in range(4, 25):
            length = (3*m*width+1)//2
            corners = np.arange(1, m)*length//m
            shifts = np.arange(-(width//8), width//8+1)
            pts = corners[None, :]+shifts[:, None]
            gaps = np.diff(pts, axis=1, prepend=0, append=length)
            assert gaps.min() >= width and gaps.max() <= 2*width
            labels = np.arange(length+1)[None, :, None]
            dist = np.min(np.abs(labels-pts[:, None, :]), axis=-1)
            freq = (dist == 0).mean(axis=0)
            assert np.max(freq)*width <= 8
            avg = np.mean(width/(1+dist), axis=0)
            worst = max(worst, np.max(avg)/(1+np.log(2*width)))
            assert worst < 6
            cases += 1
    print(f"NR45–63     {cases} integer grids, weighted-shift ratio {worst:.5g}")


def divergence_jacobian():
    """Read delta log(g U g^-1) from true products. Delta includes three colors."""
    rng = np.random.default_rng(174048)
    worst, ncases = np.zeros(3), 0
    for shape in ((3, 4), (5, 5), (3, 3, 3), (2, 3, 2, 3)):
        b = Box(shape)
        z = .015*rng.normal(size=(len(b.edges), 3))
        x = np.zeros((len(b.V), 3))
        Delta = np.kron(b.Lap, np.eye(3))
        for scale in (1., .5, .25):
            def star(f, sign):
                g = np.zeros((len(b.vertices), 3))
                g[b.V] = f
                g = eQ(g)
                y = mul(mul(g[b.orig], eQ(scale*sign*z)), inv(g[b.dest]))
                return -b.delta @ logQ(y)
            M = diff(lambda w: star(w, 1), x, h=1e-6)
            N = diff(lambda w: star(w, -1), x, h=1e-6)
            O = diff(lambda w: star(w, 0), x, h=1e-6)
            assert ma(O-Delta)<5e-10
            det0 = np.linalg.slogdet(Delta)[1]
            pos, ld = np.linalg.slogdet(M)
            assert pos==1 and np.linalg.det(N)>0
            odd = np.trace(np.linalg.solve(Delta,M-N))
            assert abs(odd) < 5e-9
            ratio = abs(ld-det0)/np.sum((scale*z[b.I])**2)
            assert ratio<4
            ncases+=1
            worst = np.maximum(worst,[ma(O-Delta), abs(odd), ratio])
    print("NR48       ", ncases, "divergence Jacobians, flat/odd errors, quadratic ratio",
          *(f"{x:.5g}" for x in worst))


def trace_modes():
    """Include true low frequencies much longer than the tiny boxes in trace_test()."""
    ncases = 0
    max_width = 0
    worst = 0.
    for power in range(3, 11):
        r = 2**power
        shape = np.array([r, 3*r//2, 2*r])
        vals = (1, 2, r//2, r-1)
        modes = np.array(list(product(vals, repeat=3)))
        eig = 4*np.sum(np.sin(np.pi*modes/(2*shape))**2, axis=1)
        # Stable hyperbolic recurrence including r=1024.
        angle = 2*np.arcsinh(np.sqrt(eig)/2)
        for m in (r, 2*r):
            j = np.arange(m+1)[:,None]
            top = np.minimum(m, np.maximum(1.,np.ceil(1/np.sqrt(eig))))
            tent = np.maximum(0.,1-j/top)
            best = np.exp(-j*angle)*np.expm1(-2*(m-j)*angle)/np.expm1(-2*m*angle)
            energy = lambda a: eig*np.sum(a*a,axis=0)+np.sum(np.diff(a,axis=0)**2,axis=0)
            e1, e2 = energy(tent), energy(best)
            assert np.all(e1+1e-11>=e2)
            assert np.all(e1<6*np.sqrt(eig))
            assert ma(e2-(1+eig-best[1])) < 2e-12
            assert ma(e1-1/top-eig*(top+1)*(2*top+1)/(6*top)) < 2e-12
            max_width = max(max_width, int(top.max()))
            worst = max(worst,float(np.max(e1/e2)))
            ncases+=len(modes)
    assert max_width >= 200
    print(f"NR76        {ncases} mode tests through side 2048, "
          f"max tent width {max_width}, largest tent/harmonic {worst:.5g}")


def inverse_probabilities():
    """Two replicas on a noncommutative finite group. Fix vertex 0, mix at 2."""
    group = list(permutations(range(3)))
    el = np.array(group)
    mul = np.array([[group.index(tuple(p[q])) for q in el] for p in el])
    invs = np.argmax(mul == 0, axis=1)
    assert np.any(mul != mul.T)
    weight = np.array([15, 1, 4, 7, 7, 4], dtype=np.int64)

    def framed(edges, g):
        return mul[mul[g, edges], invs[np.roll(g, -1, axis=-2)]]

    single = np.array([[0, *p] for p in product(range(6), repeat=2)])
    edges = np.array(list(product(range(6), repeat=3)))
    # Last axis of framed() is the replica index. Partition sums with fixed old vertex.
    Z = weight[framed(edges[:, None, :, None], single[None, :, :, None])[..., 0]]
    Z = Z.prod(axis=-1).sum(axis=1).reshape((6,)*3)
    free = np.array(list(product(range(6), repeat=4))).reshape(-1, 2, 2)
    frames = np.column_stack((np.zeros((len(free), 2), dtype=int),
                              free.reshape((len(free), -1)))).reshape(-1, 3, 2)
    fixed = frames.copy()
    fixed[:, 1] = [1, 4]
    rhs = frames.copy()
    rhs[:, 1] = mul[mul[frames[:, 1, ::-1], invs[fixed[:, 1, ::-1]]], fixed[:, 1]]
    assert len(np.unique(rhs.reshape(len(rhs), -1), axis=0)) == len(rhs)

    def parts(y, g, u):
        a = framed(y, g)
        a[:, :2] = a[:, :2, ::-1]
        v = framed(a, invs[g])
        return weight[framed(v, u)].prod(axis=(1, 2)), Z[v[:, 0], v[:, 1], v[:, 2]].prod(axis=1)

    rng = np.random.default_rng(174220)
    out = []
    for _ in range(16):
        y = rng.integers(0, 6, (3, 2))
        p, q = parts(y, frames, frames)
        u, v = parts(y, fixed, rhs)
        assert np.array_equal(p, u) and np.array_equal(q, v)
        a, b = parts(y, fixed, frames)
        assert ma((p/q-a/b).reshape(36, 36).sum(axis=0)) < 1e-14
        out.append(np.sum(p/q))
    assert max(out)>1.001
    print(f"NR87–88     {16*len(frames)} S3 identities, mixed mass range "
          f"[{min(out):.7g}, {max(out):.7g}]")


def exact_scales():
    # Work in exponents, in thousandths. No floating-point log estimates.
    r,d,h,lo,hi,t,p,sigma,patch,cut = map(F, (473,464,182,72,127,360,1050,54,554,670))
    packed = [1000+2*sigma-2*patch, 1000+2*sigma+2*patch-3000,
              2000+3*patch-3000-cut, 2000-4*patch, 4*patch+cut-3000+2*sigma,
              2*sigma-3*lo/2, 2*sigma+(500-p)/2]
    assert packed == [0, -784, -8, -216, -6, 0, -167]
    assert 4*patch+cut-3000 == -114
    assert p-2*r-2*t == -616
    walls = max(-p, -2*r-t, 4*t-2*r-2000, 2*r-2000)
    assert walls == -1050
    trial = max(2*(t-r), -2*sigma, -r, -1000)
    trace = max(trial, t-r, -r/2, 2*(lo+2*sigma-r))
    assert trace == -108
    low_sq = max(trace, 2*(lo-hi), 2*(hi-h), (hi-r)/2, 2*h-r,
                 2*(h-d), -2*hi)
    assert low_sq == -108
    bad_sq = (4*r-2000)/2
    assert bad_sq == -54
    good_err_sq = r-500-sigma
    good_err_pair = r-500-sigma/2
    assert (good_err_sq,good_err_pair) == (-81,-54)
    gain = max(low_sq/2, good_err_pair, bad_sq)
    assert max(low_sq, bad_sq, good_err_sq) == gain
    area = [r-2*d+gain, r-d-500+gain/2, 2*h-d-500, r-1000,
            max(-1000,-2*d), -r-2*t, d-500-r, d+walls, p-2*r-2*t]
    assert area == [-509,-518,-600,-527,-928,-1193,-509,-586,-616]
    assert r-2*d+gain/2 == -482  # Cauchy on the two pooled lists is too weak.
    # Under this low exponent, the wall, bulk and failed-box constraints force E<=509.
    for rr, dd in product(range(400, 501), range(400, 501)):
        score = min(2*dd-rr+54, 2*dd-rr+1000-2*rr, 500+rr-dd)
        assert score <= 509
    print("NR78–86     exact area exponents /1000", *map(int, area),
          "pooled bound -482, optimum in this budget 509")


def trace_test():
    """Solve the actual Dirichlet extension on every normal slice and compare with the tent."""
    rng = np.random.default_rng(174064)
    cases = 0
    worst = np.zeros(3)
    for shape in ((2, 3, 3), (3, 4, 5), (5, 4, 5), (6, 6, 7)):
        b = Box(shape)
        val, vec = np.linalg.eigh(b.Lap.astype(float))
        assert np.all(val > 0)
        x = rng.normal(size=len(val))
        modes = vec.T @ x
        trace = np.sum(modes**2*np.sqrt(val))
        for depth in (min(shape), max(shape), 2*min(shape)):
            widths = np.minimum(depth, np.maximum(1, np.ceil(1/np.sqrt(val))))
            tent = np.maximum(0., 1-np.arange(depth+1)[:, None]/widths)
            # Exact decaying modes for the interior tridiagonal path.
            angle = np.arccosh(1+val/2)
            opt = np.sinh(np.arange(depth,-1,-1)[:, None]*angle)/np.sinh(depth*angle)
            for mult in (tent, opt):
                slab = (mult*modes) @ vec.T
                assert ma(slab[0]-x) < 3e-13 and ma(slab[-1]) < 1e-13
                cost = np.sum(np.diff(slab,axis=0)**2)+np.sum((slab @ b.b0)**2)
                modal = np.sum((val*np.sum(mult*mult,axis=0)+
                                np.sum(np.diff(mult,axis=0)**2,axis=0))*modes**2)
                assert abs(cost-modal) < 3e-10
                if mult is tent:
                    top = cost
                else:
                    assert ma(slab[1:-1] @ b.Lap + 2*slab[1:-1]-slab[2:]-slab[:-2]) < 2e-12
                    assert cost <= top+2e-11 and top <= 6*trace
                    worst = np.maximum(worst,[top/trace, top/cost, abs(cost-modal)])
                cases += 1
    print(f"NR76        {cases} normal extensions, max tent/trace {worst[0]:.5g}, "
          f"tent/harmonic {worst[1]:.5g}, modal defect {worst[2]:.5g}")


def compensation_and_physics():
    count = 0
    for i, j, k in product(range(-6, 7), range(-6, 7), range(-4, 5)):
        p, x, a = F(i, 8), F(j, 8), F(k, 10)
        y = x+a*p
        s = a*p*y-a*a*p*p/2
        q = p-s
        assert p+x*x/2 == q+y*y/2
        assert s == a*(q+s)*y-a*a*(q+s)**2/2
        assert 1-a*x-a*a*p+a*a*p == 1-(a*y-a*a*p) > F(1,2)
        count += 1
    n = 32768
    ratios = [1, 2, 4, 8, 16, 32, 64]
    energy = [2*n*np.arcsinh(np.sin(np.pi/(n*j))) for j in ratios]
    for j, y in zip(ratios, energy):
        assert abs(y-2*np.pi/j)<1e-7
    assert energy[0] > 6 and energy[-1] < .1
    k = np.pi/2
    phase = np.arange(32)*k
    assert ma(np.cos(phase)**2+np.sin(phase)**2-1)<1e-14
    assert abs(8*np.sin(k/2)**2-4)<1e-14
    assert 2-40*F(1,20)==0
    print("NR89–96    ", count, "exact compensations, UV 4, Maxwell YE", np.round(energy, 6))


def audit():
    tags = []
    links = 0
    for p in ROOT.glob("*.md"):
        s = p.read_text()
        tags.extend(map(int, re.findall(r"\\tag\{NR(\d+)\}", s)))
        for name in re.findall(r"\]\(([^)]+)\)", s):
            assert (ROOT/name.split("#")[0]).is_file(), (p.name, name)
            links += 1
    assert sorted(tags) == list(range(1, 97)), sorted(tags)
    assert not re.search(r"\b(axiom|sorry|admit)\b", (ROOT/"Audit.lean").read_text())
    print(f"NR1–96      unique equation tags, {links} local links")


def lean():
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Read-only Mathlib cache missing for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str,libs)))
    result = subprocess.run(["elan", "run", release, "lean", "-j2",
                             "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            env=env, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    deps = re.findall(r"'Normal174\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((s, "") for s in re.findall(
        r"'Normal174\.(\w+)' does not depend on any axioms", result.stdout))
    names = re.findall(r"^theorem (\w+)", (ROOT/"Audit.lean").read_text(), re.MULTILINE)
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext","Classical.choice","Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0 {len(names)} finite scalar lemmas, warnings as errors, axioms checked")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for check in (obstruction, flow_tests, jacobian_test, trial_and_average, grid_test,
                  divergence_jacobian, gauge_tests, trace_test, trace_modes, exact_scales, inverse_probabilities, compensation_and_physics,
                  audit):
        check()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
