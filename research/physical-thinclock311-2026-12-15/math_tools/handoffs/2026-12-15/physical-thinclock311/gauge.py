"""Finite checks for Gauge.md. Python 3 and NumPy. No file I/O."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction
from itertools import combinations, product
import numpy as np

rng = np.random.default_rng(364)
eye = np.eye(3)
basis = np.eye(4)[1:]
pairs = tuple(combinations(range(4), 2))


def check(ok, name):
    if not ok:
        raise AssertionError(name)


def close(x, y, name, tol=2.e-10):
    error = np.max(np.abs(np.asarray(x) - y))
    check(error < tol, (name, error))


def dot(x, y):
    return int(np.sum(x * y))


def cut(x, i, start=None, stop=None):
    index = [slice(None)] * x.ndim
    index[i] = slice(start, stop)
    return x[tuple(index)]


def shift(x, i):
    return np.roll(x, -1, axis=i)


def integer_forms(b, w):
    # The three first axes are circles. The last is a true open segment.
    def face(x, j):
        return cut(x, j, stop=-1) if j == 3 else x

    def inc(x, i):
        return shift(x, i) - x

    div = sum(v - np.roll(v, 1, axis=i) for i, v in enumerate(w))
    Hodge = dot(div, div)
    energy = 0
    for i, v in enumerate(w):
        for j in range(4):
            diff = inc(v, j)
            if j == 3 and i != 3:
                diff = cut(diff, j, stop=-1)
            # v(open top) = 0, the wrap difference for i=j=3 gives the lower end.
            energy += dot(diff, diff)
    direct = interior = wall = 0
    for i, j in pairs:
        curl = face(inc(w[j], i) - inc(w[i], j), j)
        Hodge += dot(curl, curl)
        L = 2 * face(np.cross(w[i], shift(w[j], i)) -
                     np.cross(w[j], shift(w[i], j)), j)
        direct += dot(face(inc(b[j], i) - inc(b[i], j), j), L)
        for s, t, sign in ((i, j, 1), (j, i, -1)):
            if s < 3:
                interior += sign * dot(face(b[t], j), np.roll(L, 1, s) - L)
            else:
                wall += sign * (dot(b[t].take(-1, axis=s), L.take(-1, axis=s))
                                - dot(b[t].take(0, axis=s), L.take(0, axis=s)))
                interior -= sign * dot(cut(b[t], s, 1, -1), np.diff(L, axis=s))
    check(Hodge == energy, "flat identity at true open ends")
    check(direct == interior + wall, "summation by parts")
    return np.array([Hodge, direct, interior, wall])


def repeat_checks():
    b, w = rng.integers(-5, 6, size=(2, 4, 1, 2, 3, 5, 3))
    b[3, :, :, :, -1] = w[3, :, :, :, -1] = 0
    base = integer_forms(b, w)
    check(base[-1] != 0, "dropping the end layer should fail")
    reps = (1, 2, 3, 2, 1, 1)
    lifted = integer_forms(np.tile(b, reps), np.tile(w, reps))
    check(np.array_equal(lifted, 12 * base), "cover multiplicity")
    print("integer Hodge, SBP, interior, wall", base.tolist(), "cover degree 12")


def qmul(a, b):
    real = a[..., :1] * b[..., :1] - (a[..., 1:] * b[..., 1:]).sum(-1, keepdims=True)
    imag = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([real, imag], axis=-1)


def qexp(a):
    t = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t), np.sinc(t/np.pi) * a], axis=-1)


def skew(a):
    return np.cross(a, eye).T


def adj(q):
    v = q[1:]
    return eye + 2 * (q[0]*skew(v) + np.outer(v, v) - (v@v)*eye)


def sl(i):
    return slice(3*i, 3*i+3)


class Grid:
    def __init__(self, sizes):
        self.points = {}
        self.edges = {}
        self.ends = []
        self.faces = []
        for x in product(*map(range, sizes)):
            self.points[x] = len(self.points)
            for i in range(4):
                if i == 3 and x[i] == sizes[i]-1:
                    continue
                y = list(x)
                y[i] = (y[i]+1) % sizes[i]
                self.edges[x, i] = len(self.ends)
                self.ends.append(tuple(y))
        for x in self.points:
            for i, j in pairs:
                if (x, j) in self.edges:
                    a, c = self.edges[x, i], self.edges[x, j]
                    self.faces.append((a, self.edges[self.ends[a], j],
                                       c, self.edges[self.ends[c], i]))
        self.e = len(self.edges)
        self.m = len(self.points)

    def D(self, X):
        D = np.zeros((3*self.e, 3*self.m))
        for (x, _), a in self.edges.items():
            D[sl(a), sl(self.points[x])] += eye
            D[sl(a), sl(self.points[self.ends[a]])] -= X[a]
        return D

    def operators(self, U):
        X = np.array([adj(q) for q in U])
        D = self.D(X)
        B = np.zeros((4*len(self.faces), 3*self.e))
        for k, (a, b, c, d) in enumerate(self.faces):
            row = slice(4*k, 4*k+4)
            for p, q, sign in ((a, b, 1), (c, d, -1)):
                B[row, sl(p)] += sign*qmul(basis, qmul(U[p], U[q])).T
                B[row, sl(q)] += sign*qmul(U[p], qmul(basis, U[q])).T
        A = np.zeros((3*self.e, 3*self.e))
        for (x, i), a in self.edges.items():
            if i == 3 and x[i] == 0:
                A[sl(a), sl(a)] += eye
            for j in range(4):
                if (x, j) not in self.edges:
                    continue
                b = self.edges[x, j]
                y = self.ends[b]
                if (y, i) not in self.edges:
                    A[sl(a), sl(a)] += eye   # upper Dirichlet term
                    continue
                c = self.edges[y, i]
                d = self.edges[self.ends[a], j]
                avg = (X[b] + X[a]@X[d]@X[c].T)/2
                A[sl(a), sl(a)] += eye
                A[sl(c), sl(c)] += eye
                A[sl(a), sl(c)] -= avg
                A[sl(c), sl(a)] -= avg.T
        return B, D, A, B.T@B + D@D.T

    def F(self, U):
        a, b, c, d = np.asarray(self.faces).T
        return qmul(U[a], U[b]) - qmul(U[c], U[d])


def exp_jets(U0, a):
    """U, dU, d^2U. Analytic small-argument Taylor for derivatives of sinc."""
    t2 = np.sum(a*a, axis=-1)
    check(t2.max() < 1.e-4, "jet range")
    s = np.sinc(np.sqrt(t2)/np.pi)
    d = -1/3 + t2*(1/30 + t2*(-1/840 + t2/45360))
    e = 1/15 + t2*(-1/210 + t2/7560)
    U = qmul(qexp(a), U0)
    du = np.empty((len(a), 3, 4))
    ddu = np.empty((len(a), 3, 3, 4))
    for i in range(3):
        du[:, i, 0] = -s*a[:, i]
        du[:, i, 1:] = s[:, None]*eye[i] + (d*a[:, i])[:, None]*a
        for j in range(3):
            x, y = a[:, i], a[:, j]
            ddu[:, i, j, 0] = -s*eye[i, j] - d*x*y
            ddu[:, i, j, 1:] = (d[:, None]*(x[:, None]*eye[j] + y[:, None]*eye[i]
                                             + eye[i, j]*a) + (e*x*y)[:, None]*a)
    du = qmul(du, U0[:, None, :])
    ddu = qmul(ddu, U0[:, None, None, :])
    W = qmul(du, U[:, None, :]*[1, -1, -1, -1])[:, :, 1:].transpose(0, 2, 1)
    return U, du, ddu, W


def non_gram(grid, U, du, ddu):
    F = grid.F(U)
    C = np.zeros((3*grid.e, 3*grid.e))
    a, b, c, d = np.array(grid.faces).T
    for x, y, sign in ((a, b, 1), (c, d, -1)):
        def pair(z):
            return sign*np.einsum("pijq,pq->pij", z, F)
        xx = pair(qmul(ddu[x], U[y, None, None, :]))
        yy = pair(qmul(U[x, None, None, :], ddu[y]))
        xy = pair(qmul(du[x, :, None, :], du[y, None, :, :]))
        for k, (i, j) in enumerate(zip(x, y)):
            C[sl(i), sl(i)] += xx[k]
            C[sl(j), sl(j)] += yy[k]
            C[sl(i), sl(j)] += xy[k]
            C[sl(j), sl(i)] += xy[k].T
    return C


def log_weight(grid, U0, a, P, H, hessian=False):
    U, _, _, W = exp_jets(U0, a)
    D = grid.D([adj(q) for q in U])
    V = np.linalg.solve(W, D.reshape(grid.e, 3, -1)).reshape(D.shape)
    N = H.T@V@P
    value = np.linalg.slogdet(N)[1] + np.linalg.slogdet(W)[1].sum()
    if not hessian:
        return value
    # W^{-1} D = (I-L+cL^2)_x - (I+L+cL^2) Ad(U0)_y, L = cross(a).
    J = P@np.linalg.solve(N, H.T)
    V1J = np.zeros((grid.e, 3, 3, grid.e, 3))
    result = np.zeros((3*grid.e, 3*grid.e))
    L = np.array([skew(e) for e in eye])
    for (x, _), i in grid.edges.items():
        p = a[i]
        s = p@p
        c = 1/3 + s*(1/45 + s*(2/945 + s/4725))
        c1 = 2*(1/45 + s*(4/945 + s*3/4725))
        c2 = 4*(4/945 + s*6/4725)
        A = skew(p)
        A2 = A@A
        S = A@L + L@A
        Vleft = J[sl(grid.points[x])]
        Vright = adj(U0[i])@J[sl(grid.points[grid.ends[i]])]
        diff = Vleft - Vright
        result[sl(i), sl(i)] = -2*(c*eye + c1*np.outer(p, p))
        for j in range(3):
            q = -L[j]@(Vleft+Vright) + (c1*p[j]*A2+c*S[j])@diff
            V1J[i, j] = q.reshape(3, grid.e, 3)
            for k in range(3):
                mat = ((c1*eye[j, k]+c2*p[j]*p[k])*A2 + c1*(p[j]*S[k]+p[k]*S[j])
                       + c*(L[j]@L[k]+L[k]@L[j]))
                result[3*i+j, 3*i+k] += np.trace(mat@diff[:, sl(i)])
    result -= np.einsum("eaifj,fbjei->eafb", V1J, V1J).reshape(result.shape)
    return result


def interval(C, D):
    """Extreme eigenvalues of C relative to D."""
    L = np.linalg.cholesky(D)
    N = np.linalg.solve(L, np.linalg.solve(L, C).T)
    close(N, N.T, "symmetric form", 5.e-9)
    return np.linalg.eigvalsh((N+N.T)/2)[[0, -1]]


def test_dense():
    r = 24
    beta = 1.e5
    grid = Grid((1, 2, 1, r))
    # The flat background is removed on the cover by a nonperiodic x-dependent frame.
    phase = np.array([0.24, -0.12, 0.18, 0.0])
    angles = np.array([phase[i] for x, i in grid.edges])
    flat = qexp(angles[:, None] * eye[0])
    Bf, Df, Af, Gf = grid.operators(flat)
    close(Gf, Af, "Hodge with nontrivial holonomies")
    close(Bf@Df, 0, "flat gauge derivative")
    ones = qexp(np.zeros_like(flat[:, 1:]))
    B1, D1, A1, G1 = grid.operators(ones)
    close(G1, A1, "flat open Hodge")
    for h in (D1.T@D1, A1):
        inverse = np.linalg.inv(h + np.eye(len(h))/r**2)
        check(np.max(np.diag(inverse)) >= 0.9999*r**2/grid.m, "flat zero mode")
    eta = rng.normal(size=(grid.e, 3))
    eta *= .0035 / np.linalg.norm(eta, axis=1).max()
    U0 = qmul(qexp(eta), flat)
    B0, D0, A0, G0 = grid.operators(U0)
    evals, P = np.linalg.eigh(D0.T@D0)
    high = evals >= 4/r**2
    P = P[:, high]
    H = (D0@P)/np.sqrt(evals[high])
    S = np.linalg.qr(H, mode="complete")[0][:, H.shape[1]:]
    values, V = np.linalg.eigh((B0@S).T@(B0@S))
    T = S@V[:, values >= 4/r**2]
    close(H.T@T, 0., "section")
    AT = B0@T
    gram = AT.T@AT
    CT = T@np.linalg.solve(gram, T.T)
    mass = np.eye(len(G0))/r**2
    RA = np.linalg.inv(A0 + mass)
    tr = np.sum(CT*CT) / np.sum(RA*RA)
    diag = np.max(np.diag(CT)/np.diag(RA))
    check(max(tr, diag) < 2, "inverse trace and diagonal for this case")
    ambient = rng.normal(size=3*grid.e)
    a = (ambient-H@(H.T@ambient)).reshape(-1, 3)
    a *= .00125 / np.linalg.norm(a, axis=1).max()
    U, du, ddu, W = exp_jets(U0, a)
    check(np.max(np.linalg.norm(grid.F(U), axis=1))*r**2 > 1, "large face scale")
    B, D, A, G = grid.operators(U)
    H9 = interval(G+mass, A+mass)
    BW = np.einsum("peq,eqj->pej", B.reshape(len(B), grid.e, 3), W).reshape(B.shape)
    C = non_gram(grid, U, du, ddu)
    non = interval(C, A+mass)
    S2 = BW.T@BW + C
    HS = interval(T.T@S2@T, gram)
    HW = log_weight(grid, U0, a, P, H, True)
    Hp = interval(T.T@(S2-HW/beta)@T, gram)
    check(max(abs(H9-1)) < .25 and max(abs(non)) < .25, "relative forms")
    check(max(abs(HS-1)) < .25 and max(abs(Hp-1)) < .25, "strong convexity")
    # Independent centered fourth-order finite differences in three directions.
    for _ in range(3):
        u = T@(T.T@rng.normal(size=3*grid.e))
        u /= np.linalg.norm(u)
        h = .005
        vals = []
        for t in (-2, -1, 0, 1, 2):
            a1 = a + t*h*u.reshape(-1, 3)
            F = grid.F(qmul(qexp(a1), U0))
            vals.append([np.sum(F*F)/2, log_weight(grid, U0, a1, P, H)])
        fd = np.array([-1, 16, -30, 16, -1])@vals/(12*h*h)
        close(fd[0], u@S2@u, "action Hessian finite difference", 1.e-8)
        close(fd[1], u@HW@u, "weight Hessian finite difference", 1.e-6)
    print("m, edges, high columns", grid.m, grid.e, T.shape[1],
          "r^2 max|F|", round(np.max(np.linalg.norm(grid.F(U), axis=1))*r**2, 6))
    print("H9", H9, "non-Gram", non, "S''", HS, "-log p Hessian", Hp)
    print("inverse ratios (max diagonal, squared trace)", round(diag, 7), round(tr, 7))
    print("ambient log-weight second derivatives checked in 3 high directions")


def exponents():
    for nu in (Fraction(1, 17), Fraction(1, 16), Fraction(7, 100)):
        eps = Fraction(1, 512)
        h = (1 + nu)/4 - eps
        e = Fraction(-1, 2)
        k = e + h - nu/2
        check(k+h == -2*eps and e+2*h > 0, "k*r vs e*r^2")
        check(2*h-1 == (nu-1)/2-2*eps < 0, "bulk inverse")
        check(3*h-3*nu-1 == -(1+9*nu)/4-3*eps < 0, "thin inverse")
    # PSD comparison does not imply a pointwise inverse-square estimate.
    R = np.diag([1, 100])
    C = np.array([[1., 10.], [10., 100.]])/2
    check(np.linalg.det(R-C) >= -1.e-12 and (C@C)[0, 0] == 25.25, "square pitfall")


if __name__ == "__main__":
    exponents()
    repeat_checks()
    test_dense()
