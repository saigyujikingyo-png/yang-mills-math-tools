#!/usr/bin/env python3
"""Offline checks of the finite identities in physical-matrixwell105. No files written."""
from fractions import Fraction as F
from itertools import combinations, permutations, product

import numpy as np


PAIRS = tuple(combinations(range(4), 2))
CHANNELS = tuple(product(permutations(range(4)), product((1, -1), repeat=4)))
PERM, SIGN = (np.array(a, dtype=int) for a in zip(*CHANNELS))
ROW = np.arange(len(CHANNELS))
ELECTRIC = [r for r, (i, j) in enumerate(PAIRS) if j == 3]
MAGNETIC = [r for r, (i, j) in enumerate(PAIRS) if j != 3]
DIRECT = F(3, 4)
# Real row data satisfying a I + L(0)*L(0) = I exactly.
# A step is (axis, direction). Some terms of a row use *other* face axes.
SLOTS = tuple((
    (F(3, 8), (), (i, j)),
    (F(1, 8), ((i, 1),), (i, j)),
    (F(1, 4), (((j + 1) % 4, -1),), PAIRS[(r + 1) % 6]),
    (F(-1, 4), (), PAIRS[(r + 1) % 6]),
) for r, (i, j) in enumerate(PAIRS))


def exact_scaling_and_orbits():
    assert len(CHANNELS) == 384
    zero = [[sum((c for c, path, face in slots if face == target), F(0))
             for target in PAIRS] for slots in SLOTS]
    for i, j in product(range(6), repeat=2):
        assert (DIRECT * (i == j) + sum(a[i] * a[j] for a in zero)) == (i == j)

    for n, root in product((1, 7, 219), (1, 23, 10**5)):
        beta, S = root**3, 1024 * n**3
        dt = F(1, root * n)
        assert beta * S * dt**2 == 1024 / dt
        assert beta * S * dt**4 == 1024 * dt
        assert F(3 * (S - 1), 2) + F(3, 2) == F(3 * S, 2)
        assert F(3, 2) - F(1, 2) + F(1, 2) == F(3, 2)

    # F = C2 x S3 is nonabelian. It occurs for SU(2) x S3.
    group = tuple(product(range(2), permutations(range(3))))
    number = {g: i for i, g in enumerate(group)}
    mul = [[number[(a ^ b, tuple(s[t[i]] for i in range(3)))]
            for b, t in group] for a, s in group]
    g = range(len(group))
    inv = [next(j for j in g if mul[i][j] == 0) for i in g]
    commute = lambda x, y: mul[x][y] == mul[y][x]
    triples = [p for p in product(g, repeat=3)
               if all(commute(i, j) for i, j in combinations(p, 2))]
    classes = {min(tuple(mul[mul[a][i]][inv[a]] for i in p) for a in g)
               for p in triples}
    nf = sum(all(commute(a, i) for i in p) for p in triples for a in g)
    assert len(classes) == 168 and nf == 2016
    assert len(group) * len(classes) == nf
    assert len(triples) != len(classes)
    assert 2**4 // 2 == 8 and 1**4 // 1 == 1
    print(f"Exact metric, scaling and Burnside: {len(triples)} triples, "
          f"{len(classes)} classes, {nf} commuting quadruples")


def slot_symbol(p):
    """(H2) with signed lower-corner shifts, evaluated for all channels."""
    p = np.asarray(p)
    L = np.zeros((len(CHANNELS), 6, 6), dtype=complex)
    pair_number = np.zeros((4, 4), dtype=int)
    for col, (i, j) in enumerate(PAIRS):
        pair_number[i, j] = pair_number[j, i] = col
    for r, slots in enumerate(SLOTS):
        for coeff, path, (i, j) in slots:
            u, v, si, sj = PERM[:, i], PERM[:, j], SIGN[:, i], SIGN[:, j]
            orient = si * sj * np.sign(v - u)
            phase = -(si < 0).astype(float) * p[u] - (sj < 0) * p[v]
            for axis, sign in path:
                phase += sign * SIGN[:, axis] * p[PERM[:, axis]]
            L[ROW, r, pair_number[u, v]] += float(coeff) * orient * np.exp(1j * phase)
    return float(DIRECT) * np.eye(6) + np.mean(L.conj().transpose(0, 2, 1) @ L, axis=0)


def determinant_checks():
    np.testing.assert_allclose(slot_symbol(np.zeros(4)), np.eye(6), atol=1e-14)
    for angles in ([0.23, -0.85, 1.1, 0.73], [-0.1, 0.4, -0.21, 2.7],
                   [0.1, -0.08, 0.11, 0.05]):
        p = np.asarray(angles)
        M = slot_symbol(p)
        assert np.linalg.eigvalsh(M).min() >= float(DIRECT) - 1e-13
        P = np.expm1(1j * p)
        D = np.vdot(P, P).real
        Ds = np.vdot(P[:3], P[:3]).real
        wedge = np.zeros((6, 4), dtype=complex)
        for r, (i, j) in enumerate(PAIRS):
            wedge[r, j], wedge[r, i] = P[i], -P[j]
        gram = wedge.conj().T @ M @ wedge
        augmented = gram + np.outer(P, P.conj())
        temporal = np.eye(4)[:, :3]
        spatial = np.linalg.qr(np.r_[P[:3], 0][:, None], mode="complete")[0][:, 1:]
        for Q, factor in ((temporal, abs(P[3])**2), (spatial, Ds)):
            lhs = np.linalg.det(Q.conj().T @ gram @ Q)
            rhs = factor * np.linalg.det(augmented) / D**2
            np.testing.assert_allclose(lhs, rhs, rtol=5e-13, atol=1e-16)
    print("Both three-column Gram determinant identities passed")


def electric(v):
    M = slot_symbol((0, 0, 0, v))
    m, b = M[ELECTRIC[0], ELECTRIC[0]].real, M[MAGNETIC[0], MAGNETIC[0]].real
    expected = np.diag([m if i in ELECTRIC else b for i in range(6)])
    np.testing.assert_allclose(M, expected, atol=1e-14)
    return m


def multiply(a, b):
    av, bv = a[..., 1:], b[..., 1:]
    return np.concatenate((a[..., :1] * b[..., :1] - np.sum(av * bv, axis=-1, keepdims=True),
                           a[..., :1] * bv + b[..., :1] * av + np.cross(av, bv)), axis=-1)


def conjugate(q):
    return q * np.array([1, -1, -1, -1])


def su2_energy(x):
    """Evaluate actual SU(2) chords and transported projected curvature, not (H2)."""
    T = len(x)
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    e = np.concatenate((np.cos(r), x * np.sinc(r / np.pi)), axis=-1)
    identity = np.array([1., 0, 0, 0])
    U = np.concatenate((e, np.broadcast_to(identity, (T, 1, 4))), axis=1)

    def travel(path, offset):
        position = offset.copy()
        h = np.broadcast_to(identity, (len(CHANNELS), T, 4))
        for axis, direction in path:
            mu, sign = PERM[:, axis], SIGN[:, axis] * direction
            step = sign * (mu == 3)
            index = (np.arange(T)[None, :] + (position + np.minimum(step, 0))[:, None]) % T
            v = U[index, mu[:, None]]
            h = multiply(h, np.where(sign[:, None, None] == 1, v, conjugate(v)))
            position += step
        return h, position

    total = np.zeros(len(CHANNELS))
    zeros = np.zeros(len(CHANNELS), dtype=int)
    for slots in SLOTS:
        row = np.zeros((len(CHANNELS), T, 3))
        for j, (c, path, (a, b)) in enumerate(slots):
            walk, offset = travel(path, zeros)
            square, end = travel(((a, 1), (b, 1), (a, -1), (b, -1)), offset)
            assert np.array_equal(end, offset)
            transported = multiply(multiply(walk, square), conjugate(walk))
            row += float(c) * transported[..., 1:]
            if j == 0:
                total += float(DIRECT) * np.sum((square - identity)**2, axis=(1, 2))
        total += np.sum(row**2, axis=(1, 2))
    return total


def nonlinear_channel_check():
    T = 7
    t = np.arange(T * 9, dtype=float).reshape(T, 3, 3)
    x = np.sin(0.43 * t + 0.32) + 0.45 * np.cos(0.71 * t)
    e = np.roll(x, -1, axis=0) - x
    ms = np.array([electric(2 * np.pi * j / T) for j in range(T)])
    quadratic = np.sum(ms[:, None, None] * abs(np.fft.fft(e, axis=0, norm="ortho"))**2)
    residuals, odd = [], []
    for a in (0.02, 0.01, 0.005):
        pos, neg = su2_energy(a * x), su2_energy(-a * x)
        np.testing.assert_allclose(pos.mean(), neg.mean(), rtol=3e-14)
        residuals.append(abs(pos.mean() - a**2 * quadratic))
        odd.append(np.max(np.abs(pos - neg)))
    ratios = np.array(residuals[:-1]) / residuals[1:]
    odd_ratios = np.array(odd[:-1]) / odd[1:]
    assert np.max(abs(ratios - 16)) < 0.1
    assert np.max(abs(odd_ratios - 8)) < 0.1
    assert odd[0] > 1e-8
    print(f"SU(2) signed row: quartic ratios {ratios}, single-channel cubic ratios {odd_ratios}")


def temporal_check():
    # At zero spatial frequency this example is a degree-one polynomial m.
    m0, mpi = electric(0.), electric(np.pi)
    mean, amplitude = (m0 + mpi) / 2, (m0 - mpi) / 2
    m = lambda x: mean + amplitude * np.cos(x)
    for x in (0.21, 0.71, -1.3, 2.5):
        np.testing.assert_allclose(m(x), electric(x), atol=1e-13)
    T, angle = 19, 1.37
    O = np.array([[np.cos(angle), -np.sin(angle), 0],
                  [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
    U = np.roll(np.eye(3 * T), -3, axis=0)
    U[-3:, :3] = O
    D = U - np.eye(len(U))
    M = mean * np.eye(3 * T) + amplitude * (U + U.T) / 2
    evals, basis = np.linalg.eigh(M)
    q = np.sin(np.arange(3 * T) * 1.137)
    w = basis @ (np.sqrt(evals) * (basis.T @ q))
    np.testing.assert_allclose((D @ q) @ M @ (D @ q), np.linalg.norm(D @ w)**2, rtol=1e-12)
    temporal_modes = (2 * np.pi * np.arange(T)[:, None] + np.array([-angle, 0, angle])) / T
    np.testing.assert_allclose(np.log(evals).sum(), np.log(m(temporal_modes)).sum(), atol=3e-14)
    integral = np.log((mean + np.sqrt(mean**2 - amplitude**2)) / 2)
    assert abs(integral) > 1e-4
    np.testing.assert_allclose(np.log(evals).sum(), 3 * T * integral, atol=3e-14)
    print(f"Twisted kinetic change and log determinant passed, mean log(m) = {integral:.9g}")


def vacuum_check():
    lengths = np.array([4, 8, 32])
    modes = np.array(list(product(*(range(-L // 2, L // 2) for L in lengths))))
    p = 2 * np.pi * modes / lengths

    def vacuum(phi):
        omega = 2 * np.arcsinh(np.linalg.norm(np.sin((p + phi / lengths) / 2), axis=1))
        return np.sum(omega)

    v0 = vacuum(np.zeros(3))
    phi = np.array([0.2, -0.7, 0.9])
    ratios = [(vacuum(a * phi) - v0) / np.linalg.norm(a * phi / lengths)
              for a in (1., 0.1, 0.01, 0.001)]
    assert min(ratios) > 0 and abs(ratios[-1] - 1) < 0.002
    assert vacuum(np.array([np.pi, np.pi, 0])) > v0
    print(f"Spatial vacuum cusp / lowest shifted wave number: {np.round(ratios, 7)}")


def bridge_and_trace_checks():
    # In the commuting valley, ad(Y)^*ad(Y) has rank two for SU(2).
    for block in (2, 5, 17):
        L = F(7)
        dt = 1 / (block * L)
        V = F(1024)
        tr = sum(F(j) * dt / V * (V * dt / 2) * 8 * L**2
                 for j in range(1, block + 1))
        assert tr >= 2
    # Exact finite heat trace with eight distinct sectors of the ground state.
    # Factors exp(-t E0) cancel in the doubling ratio.
    def heat(k):
        return 8 + 2 * F(1, 2)**k + 5 * F(1, 3)**k

    def shifted(k):
        return F(1, 7)**k * heat(k)

    for k in (1, 2, 4, 8, 16):
        r = shifted(2*k) / shifted(k)**2
        assert r == heat(2*k) / heat(k)**2
        assert 1 <= heat(k) <= 1 / r
    print("Block determinant lower bound and vacuum-free doubling ratio passed")

    # (C3) loses a square root even when both diagonal blocks are identical.
    a = F(1, 10**6)
    for k in (2, 8, 16):
        eta = 1 + (1-2*a)**(2*k) - 2*(1-a)**(2*k)
        loss = 1 - (1-2*a)**k
        assert F(1, 2) < loss**2 / eta < 2
        assert 10**4 * eta < loss
    print("Two-state countercheck for the square-root loss in the marked trace passed")

    # Exact restricted trace reconstruction for a nonsymmetric kernel.
    A = np.array([[2, 3, 1], [1, 1, 4]], dtype=object)
    B = np.array([[1, 4], [1, 2], [3, 1]], dtype=object)
    t = (2, 3, 5)
    G = np.array([[(B @ A)[i, j] * F(t[i], t[j]) for j in range(3)]
                  for i in range(3)], dtype=object)
    assert G[0, 2] != G[2, 0]
    for Z in ([0, 2], [1, 2], [0, 1, 2]):
        for k in (2, 3, 6):
            lhs = np.trace(np.linalg.matrix_power(A[:, Z] @ B[Z], k))
            rhs = np.trace(np.linalg.matrix_power(G[np.ix_(Z, Z)], k))
            assert lhs == rhs
    print("Restricted marked trace and diagonal cancellation passed")


def hot_check():
    # Differentiate the rank-one normal coordinates independently.
    def rotate(v):
        r = np.linalg.norm(v)
        k = np.zeros((3, 3))
        k[1:, 0], k[0, 1:] = v, -v
        return np.eye(3) + np.sinc(r / np.pi)*k + 0.5*np.sinc(r / (2*np.pi))**2*(k @ k)

    def coordinate(x):
        A = np.zeros((3, 3))
        A[0, 0] = x[0]
        A[1:, 1:] = x[5:].reshape(2, 2) / x[0]
        return (rotate(x[1:3]) @ A @ rotate(x[3:5]).T).ravel()

    R = 4.3
    Y = np.array([[0.87, -1.1], [0.26, 1.47]])
    base = np.r_[R, np.zeros(4), Y.ravel()]
    h = 1e-5
    jac = np.column_stack([(coordinate(base + h*v)-coordinate(base - h*v))/(2*h)
                           for v in np.eye(9)])
    predicted = np.linalg.det(np.eye(2) - Y.T @ Y / R**4)
    np.testing.assert_allclose(abs(np.linalg.det(jac)), predicted, rtol=2e-9)

    # The inner cutoff uses all four columns. The actual boundary selects three.
    t = np.pi * (np.arange(32768) + 0.5) / 32768
    correction = -2 * np.mean(np.sin(t)**2 * np.log(np.sin(t)))
    np.testing.assert_allclose(correction, np.log(2)-0.5, atol=2e-12, rtol=0)

    # Compare the twisted two-color oscillator determinant on finite time lattices.
    angle, q = 0.74, 1.37
    o = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    errors = []
    for N in (18, 36, 72):
        U = np.roll(np.eye(2*N), -2, axis=0)
        U[-2:, :2] = o
        D = U - np.eye(2*N)
        val = np.linalg.det(D.T @ D + (q/N)**2 * np.eye(2*N))**-1
        omega = 2 * np.arcsinh(q/(2*N))
        np.testing.assert_allclose(val, (2*(np.cosh(N*omega)-np.cos(angle)))**-2,
                                   atol=1e-12, rtol=1e-11)
        errors.append(abs(val - (2*(np.cosh(q)-np.cos(angle)))**-2))
    assert min(np.array(errors[:-1]) / errors[1:]) > 3.9

    theta = 2*np.pi*(np.arange(4096)+0.5)/4096
    for q in (0.2, 1.0, 3.0):
        val = ((2*np.pi)**2 * (2*np.pi*q*q)**2 / q
               * np.mean((2*(np.cosh(q)-np.cos(theta)))**-2))
        np.testing.assert_allclose(val, 4*np.pi**4*q**3*np.cosh(q)/np.sinh(q)**3,
                                   atol=1e-11, rtol=1e-12)
    xi = 1e-4
    finite = xi**2/(2*np.sinh(xi)**2) + xi/np.tanh(xi) - np.log(2*np.sinh(xi)) + np.log(xi)
    np.testing.assert_allclose(correction + finite, 1., atol=2e-12, rtol=0)
    for lam in (F(1, 2), F(2), F(7)):
        c_pi2 = 11 * lam**2 / 12
        assert lam**2 / (1024 * c_pi2) == F(12, 11 * 1024)
    np.testing.assert_allclose(4*np.pi**4/(2*np.pi)**4.5, 1/(4*np.sqrt(2*np.pi)))
    print(f"Rank-one Jacobian, oscillator determinant and matching: "
          f"{correction:.10f} + {finite:.10f} = {correction + finite:.10f}")


if __name__ == "__main__":
    exact_scaling_and_orbits()
    determinant_checks()
    nonlinear_channel_check()
    temporal_check()
    vacuum_check()
    bridge_and_trace_checks()
    hot_check()
