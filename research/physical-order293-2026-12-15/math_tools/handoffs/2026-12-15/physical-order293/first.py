"""Finite deterministic checks for Holonomy293.

The finite Q8 circle is a check of the transfer identity, not a sample or
approximation of the four-dimensional continuum theory. Only NumPy is used.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, cos, exp, factorial as fact, fsum, log, pi, prod, sin, sqrt

import numpy as np


def equal(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def squared(x):
    return float(np.vdot(x, x).real)


def op(x):
    return float(np.linalg.norm(x, 2))


def eye(d):
    return np.eye(d)


def skew(v):
    x, y, z = v
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def adjoint(q):
    a = skew(q[1:])
    return eye(3) + 2 * q[0] * a + 2 * a @ a


def qleft(q):
    a, x, y, z = q
    return np.array([[a, -x, -y, -z], [x, a, -z, y],
                     [y, z, a, -x], [z, -y, x, a]])


def qinv(q):
    return q * np.array([1, -1, -1, -1])


def qprod(*args):
    result = np.array([1, 0, 0, 0])
    for q in args:
        result = qleft(result) @ q
    return result


def qpair(q, r):
    return np.column_stack([qprod(q, u, qinv(r)) for u in np.eye(4, dtype=int)])


def unitq(rng):
    x = rng.normal(size=4)
    return x / np.linalg.norm(x)


def tensor(*arr):
    x = np.array(1.)
    for a in arr:
        x = np.kron(x, a)
    return x


def expsym(a, t=1.0):
    eig, v = np.linalg.eigh(a)
    return (v * np.exp(t * eig)) @ v.T.conj()


def genfund(j):
    # anti-Hermitian Lie matrices in the weight basis of Sym^j(C^2)
    l = np.arange(j, dtype=float)
    up = np.diag(np.sqrt((l + 1) * (j - l)), 1)
    return [1j * (up + up.T), up.T - up,
            1j * np.diag(j - 2 * np.arange(j + 1))]


def projectors():
    v = eye(3).ravel()
    flip = eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
    p0 = np.outer(v, v) / 3
    p1 = (eye(9) - flip) / 2
    return p0, p1, eye(9) - p0 - p1


def check_lie():
    for j in range(1, 18):
        equal(sum(x @ x for x in genfund(j)), -j * (j + 2) * eye(j + 1))
    for ell in range(1, 10):
        b = sum(np.kron(x, y) for x, y in zip(genfund(1), genfund(2 * ell - 1)))
        expected = [1 - 2 * ell] * (2 * ell + 1) + [1 + 2 * ell] * (2 * ell - 1)
        equal(np.linalg.eigvalsh(b), expected)
        if ell >= 2:
            b = sum(np.kron(x, y) for x, y in zip(genfund(2), genfund(2 * ell - 2)))
            expected = ([-4 * (ell - 1)] * (2 * ell + 1)
                        + [4] * (2 * ell - 1) + [4 * ell] * (2 * ell - 3))
            equal(np.linalg.eigvalsh(b), expected)
    p0, p1, p2 = projectors()
    b = sum(np.kron(2 * skew(x), 2 * skew(x)) for x in eye(3))
    equal(b, 8 * p0 + 4 * p1 - 4 * p2)
    print("P7 F7 H4 L1  Lie spectra verified through ell=9 and j=17")


def step_matrices(A, B, L, R):
    f = L.T @ A @ B.T @ L @ R
    g = R @ L.T @ B.T @ A @ L
    return (f + g) / 2, f


def check_circle():
    # Period-three transverse circle. Two transverse links on a tree are
    # fixed to 1, leaving one Q8 holonomy on each slice. z is the fixed
    # external longitudinal link, x and y are integrated given the record.
    q = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    pairs = np.array([[qpair(x, y) for y in q] for x in q])
    beta, N = 1.1, 18
    T = np.zeros((8, 8))
    mass = np.zeros((8, 8, 8))
    rows = {}
    Ls = {0: eye(4)[:, :1], 1: eye(4)[:, 1:]}
    for d, L in Ls.items():
        for a in "CB":
            rows[d, a] = np.zeros((8, 8, 8, L.shape[1], L.shape[1]))
    cond = np.zeros((8, 8, 8, 2, 4, 4))
    for i, j, k in product(range(8), repeat=3):
        z = q[k]
        zprime = qprod(q[i], z, qinv(q[j]))
        # Dot products are half-traces of plaquette holonomies.
        weights = np.exp(beta * ((q @ z)[:, None] + q @ q.T + (q @ zprime)[None, :]))
        mass[i, j, k] = weights.sum()
        weights /= weights.sum()
        C = np.einsum("ij,ijab->ab", weights, pairs)
        B = np.einsum("i,j,ijab->ab", weights.sum(1), weights.sum(0), pairs)
        cond[i, j, k] = (C, B)
        for d, L in Ls.items():
            R = adjoint(z) if d else eye(1)
            for a, A in (("C", C), ("B", B)):
                M, _ = step_matrices(A, B, L, R)
                Mrev, _ = step_matrices(A.T, B.T, L, R.T)
                equal(Mrev, M.T)
                assert op(M) < 1.0 + 1e-12
                rows[d, a][i, j, k] = M
    T = mass.sum(2)
    equal(T, T.T)
    # Normalize all step weights by one and the same constant.
    norm = np.linalg.eigvalsh(T)[-1]
    mass, T = mass / norm, T / norm
    Z = np.trace(np.linalg.matrix_power(T, N))
    lambdas, vectors = np.linalg.eigh(T)
    positive = np.abs(lambdas) > 1e-12
    ratios = {}
    for (d, a), data in rows.items():
        r = 2 * d + 1
        transfer = np.einsum("ijz,ijzab,ijzcd->iacjbd", mass, data, data)
        transfer = transfer.reshape(8 * r * r, 8 * r * r)
        equal(transfer.T, transfer)
        embed = np.kron(eye(8), eye(r).reshape(-1, 1) / sqrt(r))
        mu, vs = np.linalg.eigh(transfer)
        lam = lambdas[positive]
        weights = (vs.T @ embed @ vectors[:, positive]) ** 2 * lam[None, :] ** N / Z
        equal(weights.sum(), 1.0)
        x = mu[:, None] / lam[None, :]
        direct, spectral = [], []
        for k in range(N):
            power = np.linalg.matrix_power(transfer, k)
            tail = np.linalg.matrix_power(T, N - k)
            actual = np.trace(embed.T @ power @ embed @ tail) / Z
            moment = np.sum(weights * x ** k)
            direct.append(actual)
            spectral.append(moment)
            equal(actual, moment, 2e-11 * max(abs(actual), 1e-24))
        direct = np.array(direct)
        assert np.all(direct > 0)
        # Enumerate both actual ordered matrices at k=2 before squaring.
        num = 0.
        tail = np.linalg.matrix_power(T, N - 2)
        for u in range(8):
            AB = data[:, u, :, None, None] @ data[None, None, u, :, :]
            wt = (mass[:, u, :, None, None] * mass[None, None, u, :, :]
                  * tail.T[:, None, :, None])
            num += np.sum(wt * np.sum(AB ** 2, axis=(-1, -2)))
        equal(num / (r * Z), direct[2])
        logeven = np.log(direct[::2])
        assert np.min(np.diff(logeven, 2)) >= -5e-10
        assert np.all(logeven + 5e-10 >= 2 * np.arange(len(logeven)) * log(direct[1]))
        for j in range(len(logeven)):
            if 4 * (j + 1) < N:
                slope = logeven[j + 1] - logeven[j]
                assert slope <= (logeven[2*j + 2] - logeven[j+1]) / (j+1) + 5e-10
        ratios[d, a] = direct
    # q=2 with one projection AFTER the entire ordered segment. Index
    # order is first slice, middle slice, first anchor, last slice, last anchor.
    lumped = cond[:, :, :, None, None]  # first axis start, then middle and anchor
    joint = lumped @ cond[None, :, None, :, :]
    C, B = joint[..., 0, :, :], joint[..., 1, :, :]
    R = np.array([[adjoint(qprod(z, w)) for w in q] for z in q])
    R = R[None, None, :, None, :, :, :]
    L = Ls[1]
    tx = lambda x: np.swapaxes(x, -2, -1)
    M = (L.T @ C @ tx(B) @ L @ R + R @ L.T @ tx(B) @ C @ L) / 2
    wt = mass[:, :, :, None, None] * mass[None, :, None, :, :]
    segment = np.einsum("iuzjw,iuzjwab,iuzjwcd->iacjbd", wt, M, M).reshape(72, 72)
    equal(segment, segment.T)
    separate = rows[1, "C"][:, :, :, None, None] @ rows[1, "C"][None, :, None, :, :]
    projection_delta = np.max(np.abs(separate - M))
    assert projection_delta > 1e-8
    embed = np.kron(eye(8), eye(3).reshape(-1, 1) / sqrt(3))
    mu, vs = np.linalg.eigh(segment)
    lam = lambdas[positive]
    weights = (vs.T @ embed @ vectors[:, positive]) ** 2 * lam[None, :] ** N / Z
    x = mu[:, None] / lam[None, :]**2
    for k in range(N//2):
        actual = np.trace(embed.T @ np.linalg.matrix_power(segment,k) @ embed @
                          np.linalg.matrix_power(T, N-2*k)) / Z
        equal(actual, np.sum(weights * x**k), 1e-10*max(abs(actual),1e-24))
    print(f"L13  9 q=2 moments, intermediate projection changes matrix by {projection_delta:.6g}")
    # Ensure the unsymmetrized identity actually fails on generic data.
    rng = np.random.default_rng(29361)
    A, B = rng.normal(size=(2, 4, 4))
    R = adjoint(unitq(rng))
    C, Cleft = step_matrices(A, B, Ls[1], R)
    D, Dleft = step_matrices(A.T, B.T, Ls[1], R.T)
    equal(C, D.T)
    assert op(Cleft - Dleft.T) > .1
    print("L1 L11 L12  Q8 transverse period=3, N=18, 72 circle moments, direct k=2")
    for d in (0, 1):
        ratio = ratios[d, "C"] / ratios[d, "B"]
        print(f"    algebraic control only, d={d}, Q_C(2)/Q_B(2)={ratio[2]:.9g}")
    print(f"    one-sided reversal residual for generic matrices {op(Cleft-Dleft.T):.6g}")


def integrated_green(distances, order=230):
    # Integrate the first Fourier variable analytically, then use polar
    # coordinates in one eighth of the remaining square. No point at r=0.
    q, weights = np.polynomial.legendre.leggauss(order)
    angles = (q[:, None] + 1) * pi / 8
    radii = (q[None, :] + 1) * pi / (2 * np.cos(angles))
    k1, k2 = radii * np.cos(angles), radii * np.sin(angles)
    gamma = 2 * np.arcsinh(np.hypot(np.sin(k1/2), np.sin(k2/2)))
    coeff = (np.outer(weights, weights) * radii / (16 * np.cos(angles) * np.sinh(gamma)))
    return np.array([np.sum(np.exp(-r * gamma) * coeff) for r in distances])


def laplacian(radius):
    n = 2 * radius + 1
    off = np.diag(np.ones(n - 1), 1)
    A = off + off.T
    return (6 * eye(n**3) - tensor(A, eye(n), eye(n)) - tensor(eye(n), A, eye(n))
            - tensor(eye(n), eye(n), A))


def check_green():
    gs = []
    previous = None
    for r in range(4):
        a = laplacian(r)
        unit = np.zeros(a.shape[0])
        unit[len(unit) // 2] = 1.
        col = np.linalg.solve(a, unit)
        gs.append(col @ unit)
        if previous is not None:
            f = np.pad(previous.reshape([2*r - 1]*3), 1).ravel()
            residual = unit - a @ f
            equal(sum(residual), 1)
            assert residual.min() >= -1e-14
            equal(gs[-1] - gs[-2], residual @ np.linalg.solve(a, residual))
            assert gs[-1] - gs[-2] >= 1 / (12 * (24*r*r + 2))
        previous = col
    equal(gs[0], 1/6)
    print("X5  finite Dirichlet diagonals", " ".join(f"{u:.10f}" for u in gs))
    rs = list(range(97))
    g = integrated_green(rs)
    equal(g[:17], integrated_green(rs[:17], order=160))
    equal(g[0] - g[1], 1/6)
    equal(g[0], .252731009858663)
    r = np.arange(1, len(g))
    scaled = r**3 * (g[1:] - 1 / (4*pi*r))
    assert np.max(np.abs(scaled)) < .08
    cstar = np.euler_gamma / (4 * pi) + np.sum(g[1:] - 1 / (4 * pi * r))
    print(f"P12  G(0)={g[0]:.12f}  partial c*(96)={cstar:.10f}")
    for m in (4, 8, 16, 32):
        lag = np.arange(1, m)
        h = integrated_green(m * lag)
        summation = np.sum((m - lag) * h)
        error = summation - (log(m) + np.euler_gamma - 1) / (4 * pi)
        assert abs(error) < .2 / m
        toeplitz = np.r_[0., h][np.abs(np.subtract.outer(np.arange(m), np.arange(m)))]
        minimum = np.linalg.eigvalsh(toeplitz)[0]
        assert minimum > -log(2) / (2*pi*m) - .5/m**3
    print("M2 M3  parallel spacings 4,8,16,32 and Toeplitz bounds")
    return g



def characters(j, x):
    if j == 0:
        return np.ones_like(x), np.zeros_like(x)
    a, da = np.ones_like(x), np.zeros_like(x)
    b, db = 2*x, 2*np.ones_like(x)
    for _ in range(2, j+1):
        a, b, da, db = b, 2*x*b - a, db, 2*b + 2*x*db - da
    return b, db


def true_two_links(beta, ell, order):
    # Two neighboring active x-links in four dimensions. All other original
    # links are fixed to 1. Each active link has five fixed transverse
    # neighbors and one active neighbor. Integrate the angle between axes.
    theta = np.arange(1, order + 1) * pi / (order + 1)
    c, s = np.cos(theta), np.sin(theta)
    z = beta * np.outer(s, s)
    axial_average = -np.expm1(-2*z) / (2*z)
    langevin = 1 / np.tanh(z) - 1/z
    small = z < 1e-3
    langevin[small] = z[small] / 3 - z[small]**3 / 45
    weights = (np.outer(s, s)**2 * axial_average *
               np.exp(beta * (5*(c[:, None]+c[None, :]) + np.outer(c, c) - 11) + z))
    weights /= weights.sum()
    chi, deriv = characters(2*ell - 1, c)
    trace = 2 * np.outer(c, chi)
    bt = 2 * np.outer(s, s * deriv) * langevin
    independent = (weights.sum(1) @ c) * (weights.sum(0) @ chi) / (2*ell)
    plus = np.sum(weights * ((1+2*ell) * trace - bt)) / (4*ell*(2*ell+1))
    minus = np.sum(weights * (bt - (1-2*ell) * trace)) / (4*ell*(2*ell-1))
    return beta * np.log(np.array([plus, minus]) / independent)


def check_two_links():
    # G_D=(6I-Adj)^(-1), D two adjacent sites.
    h = np.linalg.inv([[6., -1.], [-1., 6.]])[0, 1]
    equal(h, 1/35)
    for ell in (1, 2, 4):
        expected = h * np.array([1 - 2*ell, 1 + 2*ell])
        errors = []
        for beta in (16., 64., 256.):
            answer = true_two_links(beta, ell, 380)
            equal(answer, true_two_links(beta, ell, 450), 2e-9)
            assert answer[0] < 0 < answer[1]
            errors.append(np.max(np.abs(answer - expected)))
        assert errors[2] < errors[1] < errors[0]
        assert errors[2] < .002
        print(f"L7  SU(2) two-site conditional integral ell={ell}, "
              f"beta=256, beta log(C/B)={answer[0]:.8f},{answer[1]:.8f}, "
              f"target={expected[0]:.8f},{expected[1]:.8f}")


def coefficient(a, b, k):
    return F(fact(a+b+2*k), fact(k)*fact(a+b+k)*fact(a+k)*fact(b+k))


def bessel(j, t):
    terms = [(t/2)**j / fact(j)]
    for k in range(1, 260):
        terms.append(terms[-1] * (t/2)**2 / (k*(j+k)))
    return fsum(terms)


def check_shared():
    for a, b in product(range(6), repeat=2):
        for k in range(17):
            expected = sum(F(1, fact(i)*fact(i+a)*fact(k-i)*fact(k-i+b))
                           for i in range(k+1))
            assert coefficient(a, b, k) == expected
    for k in range(40):
        ratio = coefficient(1, 5, k)/coefficient(3, 3, k)
        assert ratio == F((k+2)*(k+3), (k+4)*(k+5))
        assert 1 - ratio >= F(4, k+6)
    x = F(1, 6)
    assert x * (5 - x*x) / (1 - x*x)**2 == F(1074, 1225)
    # Probability distribution with exact uniform second and fourth moments.
    axes = np.vstack((eye(3), -eye(3), np.array(list(product((-1, 1), repeat=3))) / sqrt(3)))
    aw = np.array([2/30]*6 + [3/40]*8)
    equal(aw.sum(), 1)
    equal((axes.T * aw) @ axes, eye(3)/3)
    equal(np.dot(aw, axes[:, 0]**4), .2)
    p0, p1, p2 = projectors()
    theta = np.arange(1, 145) * pi / 145
    rotations = np.array([[adjoint(np.r_[cos(t), sin(t)*n]) for n in axes] for t in theta])
    for t in (.5, 3., 12., 80.):
        w = np.exp(t*(np.cos(theta)-1))*np.sin(theta)**2
        w /= w.sum()
        A = np.einsum("t,n,tnij->ij", w, aw, rotations)
        C = np.einsum("t,n,tnij,tnkl->ikjl", w, aw, rotations, rotations).reshape(9, 9)
        a2, a4 = (bessel(j, t)/bessel(1, t) for j in (3, 5))
        equal(A, a2 * eye(3))
        equal(C, p0 + a2*p1 + a4*p2)
        R = a4/a2**2
        equal(C @ p2, R * np.kron(A, A) @ p2)
        assert .3 <= R <= 1 - 4/(t+6)
        for ell in range(2, 12):
            assert bessel(2*ell + 1, t) / bessel(1, t) <= a2**ell * R**(ell-1) * (1+1e-12)
    print("C1-C6  612 exact Vandermonde coefficients, central SU(2) moments, S(1/6)")


def check_positive(g):
    # Exact polynomial sign witness for the first adjoint slot.
    k = 3
    integrated = F(4**(k-1)*fact(k), 1) / prod(F(2*k-1+2*i, 2) for i in range(k+1))
    average = F(4**k * fact(k)**2, fact(2*k+1))
    assert integrated == F(512, 1155) and average == F(16, 35)
    assert integrated - average == -F(16, 1155)
    # Independent Legendre polynomial check at the pole.
    from numpy.polynomial import Legendre, Polynomial
    polynomial = Polynomial([1., 0., -1.])**3
    p = polynomial.convert(kind=Legendre)
    equal(p(1.), 0.)
    equal(p.coef[0], float(average))
    equal(-sum((k-1)*c for k, c in enumerate(p.coef) if k), float(integrated-average))
    z = .999
    assert sum(z**max(k-1, 0)*c for k, c in enumerate(p.coef)) < 0
    # The odd-degree obstruction for a directed sphere.
    odd = (Polynomial([1., -1.])**3).convert(kind=Legendre)
    equal(-sum((k-.5)*c for k, c in enumerate(odd.coef) if k), -.2)
    # Test H5 and the Poisson multiplier via the defining integral.
    points, w = np.polynomial.legendre.leggauss(430)
    for s in (.025, .1, .25, 1.):
        z = exp(-2*s)
        poisson = ((1-z*z)/2 * ((1-2*z*points+z*z)**(-1.5) + (1+2*z*points+z*z)**(-1.5)))
        density = 1 + (poisson - 1) / sqrt(z)
        assert density.min() > .1*s
        equal(w @ density / 2, 1., 3e-10)
        for ell in range(2, 12, 2):
            equal(w @ (density * Legendre.basis(ell)(points))/2, exp(-(2*ell-1)*s), 3e-10)
    # Deterministic schedule interpolation for F1.
    b = 997
    for i in range(1, 29):
        j = next(j for j in range(i, len(g)) if g[j] <= g[i]/2)
        for ell in range(2, 32, 2):
            match = ell * g[i] / (2*(ell-1))
            count = round(b*(match-g[j])/(g[i]-g[j]))
            assert 0 <= count <= b
            assert abs(count*g[i]+(b-count)*g[j]-b*match) <= g[i]/2
    print("F1 H5 H6  positive Poisson multipliers, exact degree-six obstruction -16/1155")



def check_stair_and_many(g):
    rng = np.random.default_rng(293)
    p0, p1, p2 = projectors()
    J = 8*p0 + 4*p1 - 4*p2
    U = [np.kron(adjoint(unitq(rng)), adjoint(unitq(rng))) for _ in range(8)]
    e = [rng.normal(size=(9, 9)) * 1e-5 for _ in U]
    s = .7 * g[1:9]
    for r in range(1, len(U) + 1):
        actual = np.linalg.multi_dot([expsym(J, a) @ u + v
                                      for a, u, v in zip(s[:r], U[:r], e[:r])] + [eye(9)])
        suffix = eye(9)
        z = 0.
        for a in range(r-1, -1, -1):
            suffix = U[a] @ suffix
            z += s[a] * op(suffix.T @ J @ suffix - J)
        t = sum(s[:r])
        ideal = suffix @ expsym(J, t)
        assert op(actual-ideal) <= exp(8*t)*(np.expm1(sum(map(op, e[:r])))+z)
    # P10 with a noncommuting change of the common frame at each step.
    U = [tensor(R, R) for R in (adjoint(unitq(rng)) for _ in range(8))]
    common = np.linalg.multi_dot([expsym(J, a) @ u for a, u in zip(s, U)])
    independent = np.linalg.multi_dot(U)
    for proj, value in ((p0, 8), (p1, 4), (p2, -4)):
        equal(common @ proj, exp(value * sum(s)) * independent @ proj)
    for r in (2, 3, 4):
        def generator(i, alpha):
            factors = [eye(3)] * r
            factors[i] = 2 * skew(eye(3)[alpha])
            return tensor(*factors)
        def interaction(i, j):
            return sum(generator(i, a) @ generator(j, a) for a in range(3))
        pairs = [(i, j) for i in range(r) for j in range(i+1, r)]
        b = {ij: interaction(*ij) for ij in pairs}
        if r >= 3:
            assert op(b[0, 1] @ b[1, 2] - b[1, 2] @ b[0, 1]) > .1
        a = sum(g[(j-i)*r] * b[i, j] for i, j in pairs)
        total = sum(g[(j-i)*r] for i, j in pairs)
        v = tensor(*([np.array([1, 1j, 0])] * r)).real
        v /= np.linalg.norm(v)
        equal(a @ v, -4 * total * v)
        equal(squared(expsym(a) @ v), exp(-8*total))
        if r % 2 == 0:
            v = tensor(*([eye(3).ravel()/sqrt(3)] * (r//2)))
            mean = v @ a @ v
            equal(mean, 8*(r//2)*g[r])
            assert squared(expsym(a) @ v) >= exp(2*mean) - 2e-12
        t = np.zeros((r, r))
        for i, j in pairs:
            t[i, j] = t[j, i] = g[(j-i)*r]
        assert np.max(np.linalg.eigvalsh(a)) <= -4*r*np.min(np.linalg.eigvalsh(t)) + 1e-12
    print("P10 M4 M7  ordered transport, noncommuting pair operators, neutral dimers")


def point_path(vertices):
    edges = []
    for p, q in zip(vertices, vertices[1:]):
        delta = [x-y for x, y in zip(q, p)]
        assert sum(x != 0 for x in delta) == 1
        axis = next(i for i, x in enumerate(delta) if x)
        sign = 1 if delta[axis] > 0 else -1
        w = list(p)
        while tuple(w) != q:
            low = tuple(w)
            w[axis] += sign
            if sign < 0:
                low = tuple(w)
            edges.append(((low, axis), sign))
    return edges


def check_loops():
    rng = np.random.default_rng(29391)
    link = {}
    def path(vertices):
        hol = np.array([1, 0, 0, 0])
        for key, sign in point_path(vertices):
            if key not in link:
                link[key] = unitq(rng)
            hol = qprod(hol, link[key] if sign > 0 else qinv(link[key]))
        return hol
    def square(d):
        return path([(0,0), (d,0), (d,d), (0,d), (0,0)])
    for d in (1, 2, 3, 5, 13, 31):
        vertices = [(d,0), (2*d,0), (2*d,d), (2*d,2*d), (d,2*d),
                    (0,2*d), (0,d), (d,d), (d,0)]
        assert len(point_path(vertices)) == 8*d
        x = path([(0,0), (d,0)])
        w = path(vertices)
        difference = qprod(square(2*d), qinv(square(d)))
        equal(qprod(x, w, qinv(x)), difference)
        # Wrongly keeping the annulus in its own frame changes the result.
        assert np.linalg.norm(w - difference) > 1e-5
    # Nested graph words and the Gram signs of adjacent differences.
    previous = 0
    xx = yy = dd = np.array([1., 0., 0., 0.])
    coeff = []
    for i, b in enumerate((2, 4, 8, 16, 32, 64)):
        x = path([(previous,0), (b,0)])
        y = path([(0,previous), (0,b)])
        rt = path([(b,0), (b,b), (0,b)])
        d = qprod(xx, x, qinv(y), qinv(xx))
        xx, yy = qprod(xx, x), qprod(yy, y)
        c = qprod(xx, rt, qinv(xx))
        dd = qprod(d, dd)
        equal(qprod(c, dd), square(b))
        a = np.zeros(12)
        a[i] = sqrt(2*b)
        a[6+i] = sqrt(2*(b-previous))
        if i:
            a[i-1] = -sqrt(2*previous)
            equal(a @ coeff[-1] / (np.linalg.norm(a)*np.linalg.norm(coeff[-1])), -1/(2*sqrt(2)))
        equal(a @ a, 4*b)
        coeff.append(a)
        previous = b
    for _ in range(80):
        q, r = unitq(rng), unitq(rng)
        u, v = q[1:]/np.linalg.norm(q[1:]), r[1:]/np.linalg.norm(r[1:])
        commutator = qprod(q, r, qinv(q), qinv(r))
        sa, sb = squared(q[1:]), squared(r[1:])
        A = adjoint(q)
        equal(eye(3)-(2*eye(3)-A-A.T)/(4*sa), np.outer(u,u))
        equal(1-3*squared(eye(4)[0]-commutator)/(8*sa*sb), (3*(u@v)**2 - 1)/2)
    print("A5 A6 S1 N4 N5  six exact words, frame control and adjacent correlation sign")


def entropy(w, f):
    return np.sum(w * f * np.log(f))


def check_probabilities():
    rng = np.random.default_rng(29350)
    m, d = 5, 3
    n = 3**m
    states = np.array(list(product(range(3), repeat=m)))
    r = 1 + rng.uniform(-.1, .1, (m, 3))
    r /= r.mean(axis=1, keepdims=True)
    weights = np.prod(r[np.arange(m), states], axis=1) / n
    equal(weights.sum(), 1.)
    c, C = r.min(axis=1), r.max(axis=1)
    coords = np.array([-1., 0., 1.])[states]
    f = np.prod(coords, axis=1)
    conditional = weights @ f
    assert conditional**2 <= prod(1-c) * (weights @ f**2)
    p = 1 + .7*f
    convex = lambda x: x*np.log(x)-x+1
    assert convex(weights @ p) <= prod(1-c/C) * (weights @ convex(p))
    v = sum(np.prod(np.delete(coords, (i,j), axis=1), axis=1)
            for i in range(m) for j in range(i+1, m))
    prob = sum(prod((1-c[j]) if t else c[j] for j, t in enumerate(b))
               for b in product(range(2), repeat=m) if sum(b) >= d)
    assert (weights @ v)**2 <= prob * (weights @ v**2)
    # A triangular deterministic reorientation serves as a finite model
    # of the common-root transport. Reverse the conditioning by Bayes.
    densities = []
    lam = np.array([.3, .45, .25])
    for j in range(3):
        rolled = states.copy()
        rolled[:, 0] = (states[:, 0] + j) % 3
        rolled[:, 1:] = (states[:, 1:] - j - states[:, :-1]) % 3
        densities.append(np.prod(r[np.arange(m), rolled], axis=1))
    law = np.array(densities)
    equal(law.mean(axis=1), np.ones(3))
    eps = lam @ np.max(np.abs(law-1), axis=1)
    assert eps < 1
    q = 2*eps/(1+eps)
    marginal = lam @ law / n
    posterior = law.T * lam / (n * marginal[:, None])
    common = law.min(axis=1)*lam
    common /= common.sum()
    assert np.min(posterior-(1-q)*common) > -1e-12
    double = posterior @ law / n
    assert np.min(double / marginal[None, :]) >= (1-q)**2-1e-12
    equal(marginal @ double, marginal)
    normed = np.sqrt(lam[:, None]) * law / (n * np.sqrt(marginal))
    assert np.linalg.svd(normed, compute_uv=False)[1]**2 <= q
    p = np.exp(rng.standard_normal(n))
    p /= marginal @ p
    assert entropy(lam, law @ p / n) <= q*entropy(marginal, p)
    for theta in np.linspace(.001, pi-.001, 51):
        count = ceil(4 / abs(sin(theta)))
        for ell in (1, 2, 3, 8, 31, 125):
            r = np.arange(-ell, ell+1)
            x = r * theta
            d = np.ones(2*ell+1)
            nz = np.abs(np.sin(x)) > 1e-10
            d[nz] = np.sin(count*x[nz])/(count*np.sin(x[nz]))
            assert np.count_nonzero(abs(d) <= .5 + 1e-12) >= ell
            assert np.mean(d**2) <= .75 + 1e-12
    print("A3 A4 S14-S16 T1  finite mixture, posterior, entropy, 306 winding tests")



def check_powers():
    # Exact powers of n in the worst error terms of L6-L13.
    beta, j, h, block = 12, F(1,4), F(3,4), 4
    delta = F(1,16) + F(1 - beta,2)
    eta = -F(3,4)
    assert delta == F(-87,16)
    assert beta - 1 + 2*delta == F(1,8)
    assert beta + 3*j + 2 + 3*delta == F(-25,16)
    assert beta + h + 3*j + 2 + 3*delta < eta
    assert 2*j + block + delta == F(-15,16) < eta
    assert 2*j + eta < 0
    assert 2*j + block - beta < 0
    # The short segment that fails positivity uses a directed Poisson
    # multiplier if the shift is too large. The valid half shift has slack.
    assert ((1+sqrt(.6))*(1+.6)/(1+.6**2)**1.5) > 1
    print("L6-L13  exact error powers and increasing block length budget")


def main():
    check_lie()
    check_two_links()
    check_circle()
    check_powers()
    g = check_green()
    check_stair_and_many(g)
    check_positive(g)
    check_shared()
    check_loops()
    check_probabilities()
    print("PASS  finite algebra and quadrature checks only")





def check_aligned():
    rng = np.random.default_rng(29374)
    for _ in range(20):
        X, Y = np.array([[unitq(rng) for _ in range(23)] for _ in range(2)])
        p = rng.uniform(size=len(X))
        p /= p.sum()
        mx, my = p @ X, p @ Y
        rx, ry = np.linalg.norm(mx), np.linalg.norm(my)
        u, v = mx/rx, my/ry
        C = sum(w*qpair(x, y) for w, x, y in zip(p, X, Y))
        B = qpair(mx, my)

        def apply(A, x, y):
            P, Q = qprod(x, qinv(y)), qprod(qinv(y), x)
            return .5*(qpair(eye(4)[0], P) @ A + A @ qpair(eye(4)[0], Q))

        equal(apply(B, u, v), rx*ry*qpair(u, u))
        for A in (B, C):
            equal(apply(A.T, qinv(u), qinv(v)), apply(A, u, v).T)
            equal(apply(A, mx, my), rx*ry*apply(A, u, v))
            assert op(apply(A, u, v)) <= 1 + 1e-12
    assert F(-3,4) + F(1,16) < F(-5,8)
    print("D1-D6  mean alignment, reflection and independent-copy polynomial")


def check_order():
    generators = [2*skew(v) for v in np.eye(3, dtype=np.int64)]
    B = sum(np.kron(g, g) for g in generators)
    B12 = np.kron(B, np.eye(3, dtype=np.int64))
    B23 = np.kron(np.eye(3, dtype=np.int64), B)
    W = B12 @ B23 - B23 @ B12
    I = np.eye(27, dtype=np.int64)
    shift = I.reshape(3,3,3,27).transpose(2,0,1,3).reshape(27,27)
    P3 = 2*I-shift-shift.T
    assert np.array_equal(W.T @ W, 256*P3)
    assert np.array_equal(W, -W.T)
    assert np.array_equal(P3 @ P3, 3*P3)
    assert np.array_equal(P3 @ W, 3*W)
    assert np.trace(P3) == 48
    assert np.sum(W*W) == 12288
    for i, j, k in product(range(3), repeat=3):
        a, b, c = 9*i+3*j+k, 9*j+3*k+i, 9*k+3*i+j
        assert np.array_equal(W @ W @ I[:,a], -256*(2*I[:,a]-I[:,b]-I[:,c]))
    P, J = P3/3, W/(16*sqrt(3))
    equal(J @ J, -P)
    equality = []
    for z in (1e-2, 1e-3, 1e-4):
        F, G = expsym(B12, z), expsym(B23, .8*z)
        U = F @ G
        a = np.trace(P @ U)/16
        b = np.trace(J.T @ U)/16
        equal((a*P+b*J).T @ (a*P+b*J), (a*a+b*b)*P)
        coeff = b*b / ((a*a+b*b)*z**4*.8**2)
        equality.append(abs(coeff-192))
    assert equality[2] < equality[1] < equality[0]
    assert equality[-1] < .1
    da = np.diag(np.arange(27))
    db = np.diag(np.arange(27)[::-1])
    assert not np.any(da @ db - db @ da)
    eps = np.array([round(np.linalg.det(eye(3)[[i,j,k]]))
                    for i,j,k in product(range(3),repeat=3)])
    assert not np.any(W @ eps)
    print(f"O1-O5  27 exact integer columns, rank=16, HS^2=12288, "
          f"order loss coefficient at s=1e-4 is {coeff:.7f}")


def check_flow():
    from numpy.polynomial import Legendre
    # Substitute x = 1-2y^2 at the two integrable endpoints of the form.
    points, weights = np.polynomial.legendre.leggauss(36)
    y = .5 * (points + 1)
    for ell in range(2, 22, 2):
        rate = np.sum(weights * (1 - Legendre.basis(ell)(1-2*y*y))/(y*y)) - 2
        equal(rate, 4*ell-2, 1e-8)
    for J in (8, 16, 32, 64, 128):
        t = log(J) / J
        alpha = np.zeros(J+1)
        for ell in range(2, J+1, 2):
            alpha[ell] = (2*ell+1) * exp(-(4*ell-2)*t)
        alpha[0] = 1.
        x = np.linspace(-1, 1, 1001)
        truncated = Legendre(alpha)(x)
        assert truncated.min() >= .2*t
        z = exp(-4*t)
        exact = 1 + exp(2*t)*((1-z*z)/2 * ((1-2*z*x+z*z)**(-1.5)
                                          + (1+2*z*x+z*z)**(-1.5)) - 1)
        assert np.max(abs(exact-truncated)) < .05*t
    print("R2-R5  finite positive cutoff and jump-form eigenvalues through ell=20")



def three_link_order(beta, order):
    """Exact angular reductions, numerical radial integration.

    Fix all other Wilson links to 1. The active transverse vertices are
    -1, 0, +1. Two leaves have five fixed neighbors each, the central site
    has four. Integrate one leaf completely and the relative angle of the
    other leaf analytically, including both first and second axial moments.
    """
    theta = np.arange(1, order + 1) * pi / (order + 1)
    c, s = np.cos(theta), np.sin(theta)
    cd, st = np.outer(c, c), np.outer(s, s)
    z = beta*st
    leaf = ((s[:, None]**2) * np.exp(beta*(5*c[:,None]+cd+st-6))
            * (-np.expm1(-2*z))/(2*z))
    full = leaf * (s**2 * np.exp(4*beta*(c-1)) * leaf.sum(axis=0))[None,:]
    full /= full.sum()
    first = 1/np.tanh(z) - 1/z
    small = z < .01
    first[small] = z[small]/3 - z[small]**3/45 + 2*z[small]**5/945
    second = 1 - 2*first/z
    common = 4*(cd**2 + st**2*second) - 1
    signed = 8*cd*st*first
    chi = 4*c**2-1
    joint = np.sum(full*np.outer(chi, chi))
    independent = (full.sum(axis=1) @ chi)*(full.sum(axis=0) @ chi)/9
    singlet = np.sum(full*(common+signed))/3
    skew_part = (joint - np.sum(full*(common-signed)))/6
    quadrupole = (joint-singlet-3*skew_part)/5
    p0, p1, p2 = projectors()
    C = singlet*p0 + skew_part*p1 + quadrupole*p2
    F = independent*C
    U = np.kron(F,eye(3)) @ np.kron(eye(3),F)
    B = 8*p0 + 4*p1 - 4*p2
    W = np.kron(B,eye(3)) @ np.kron(eye(3),B)
    W -= W.T.copy()
    J = W/(16*sqrt(3))
    P = -J @ J
    a, b = np.trace(P @ U)/16, np.trace(J.T @ U)/16
    h = np.linalg.inv([[6.,-1.,0.],[-1.,6.,-1.],[0.,-1.,6.]])[0,1]
    equal(h, 1/34)
    step = h/beta
    phase = b*b/((a*a+b*b)*step**4)
    raw = (squared((U-U.T) @ P)/4)/(squared(U @ P)*step**4)
    return np.array([phase, raw])


def check_three_links():
    errors = []
    for beta in (16., 64., 256.):
        values = three_link_order(beta, 380)
        equal(values, three_link_order(beta, 470), 5e-7)
        errors.append(np.max(abs(values-192)))
        print(f"O1-O4  SU(2) three-link conditional integral beta={int(beta)}, "
              f"scaled phase loss={values[0]:.7f}, raw mixed-sector loss={values[1]:.7f}")
    assert errors[2] < errors[1] < errors[0]
    assert errors[-1] < 1.



def check_center():
    # A seam through many contractible loops and one winding word.
    rng = np.random.default_rng(293123)
    N = 9
    links = np.array([unitq(rng) for _ in range(N*N*2)]).reshape(N,N,2,4)
    flip = links.copy()
    flip[4,:,0] *= -1
    def word(field, vertices):
        q = eye(4)[0]
        for ((x, y), axis), sign in point_path(vertices):
            g = field[x % N, y % N, axis]
            q = qprod(q, g if sign == 1 else qinv(g))
        return q
    for x, y, r in product(range(N), range(N), (1,2,4)):
        loop = [(x,y), (x+r,y), (x+r,y+1), (x,y+1), (x,y)]
        equal(word(links,loop), word(flip,loop))
        p, q = [(x,y), (x+r,y)], [(x,y),(x,y+1),(x+r,y+1),(x+r,y)]
        equal(qpair(word(links,p),word(links,q)), qpair(word(flip,p),word(flip,q)))
    for y in range(N):
        winding = [(0,y),(N,y)]
        equal(word(links,winding), -word(flip,winding))
    print("B1  243 translated rectangles and paired open words, 9 winding signs")


if __name__ == "__main__":
    check_order()
    check_three_links()
    check_aligned()
    check_flow()
    check_center()
    main()

