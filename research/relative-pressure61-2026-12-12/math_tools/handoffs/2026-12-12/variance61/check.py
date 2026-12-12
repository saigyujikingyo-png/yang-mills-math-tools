#!/usr/bin/env python3
"""Finite checks for the Wilson pressure and relative heat trace notes. No writes."""
import itertools
import math
import os
from pathlib import Path
import re

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from numpy.linalg import norm, slogdet
from scipy.linalg import block_diag, qr, solve
from scipy.special import logsumexp, roots_legendre
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(610712)
PAIRS = tuple(itertools.combinations(range(4), 2))


def close(a, b, tol=1e-9):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    assert err <= tol, (err, tol)


def notes():
    first = 1
    for name, end in zip(
        "HODGE CHART FIBRE JACOBIAN ANISO LOWER PRESSURE EXCESS MOMENT LIFT HARDY NEUTRAL".split(),
        [9, 14, 22, 27, 37, 40, 48, 53, 57, 63, 71, 76],
    ):
        source = (HERE / (name + ".md")).read_text()
        tags = [int(s) for s in re.findall(r"\\tag\{(\d+)\}", source)]
        assert tags == list(range(first, end + 1)), (name, tags)
        first = end + 1
    for doc in HERE.glob("*.md"):
        source = doc.read_text()
        for link in re.findall(r"\]\(([^)\s]+\.md(?:#[^)\s]+)?|check\.py)\)", source):
            if not link.startswith(("http://", "https://")):
                assert (HERE / link.split("#")[0]).is_file(), (doc, link)
        for beg, end in [(r"\[", r"\]"), (r"\(", r"\)")]:
            assert source.count(beg) == source.count(end), (doc, beg)
    print("Equation tags 1–76 and local links verified")


def grid(shape):
    n = math.prod(shape)
    at = np.arange(n).reshape(shape)
    return np.stack([np.roll(at, -1, i).ravel() for i in range(4)])


def symbol(shape):
    lam = 0.0
    for size in shape:
        v = 4 * np.sin(np.arange(size) * np.pi / size) ** 2
        lam = np.add.outer(lam, v)
    return lam.reshape(-1)


def quat_exp(y):
    length = norm(y, axis=-1, keepdims=True)
    return np.concatenate((np.cos(length), y * np.sinc(length / np.pi)), axis=-1)


def mul(a, b):
    a0, u = a[..., :1], a[..., 1:]
    b0, v = b[..., :1], b[..., 1:]
    return np.concatenate((a0 * b0 - np.sum(u * v, axis=-1, keepdims=True),
                           a0 * v + b0 * u + np.cross(u, v)), axis=-1)


def inv(q):
    return q * np.array([1, -1, -1, -1])


def curv(y, shift):
    u = quat_exp(y.reshape(4, -1, 3))
    plaquettes = []
    for i, j in PAIRS:
        p = mul(mul(u[i], u[j, shift[i]]), inv(mul(u[j], u[i, shift[j]])))
        assert np.min(p[:, 0]) > 0
        angle = np.arctan2(norm(p[:, 1:], axis=1), p[:, 0])
        plaquettes.append(p[:, 1:] / np.sinc(angle[:, None] / np.pi))
    return np.stack(plaquettes)


def adj(y):
    return Rotation.from_rotvec(2 * y.reshape(-1, 3)).as_matrix()


def algebra(y):
    return 2 * np.cross(y.reshape(-1, 1, 3), np.eye(3)).transpose(0, 2, 1)


def left_j(y):
    """(d exp_y) exp(-y) on su(2), with [u,v] = 2 u cross v."""
    a = algebra(y)
    r = 2 * norm(y.reshape(-1, 3), axis=1)
    aa = 0.5 * np.sinc(r / (2 * np.pi)) ** 2
    bb = np.full_like(r, 1 / 6)
    mask = r > 1e-4
    bb[mask] = (1 - np.sin(r[mask]) / r[mask]) / r[mask] ** 2
    return np.eye(3) + aa[:, None, None] * a + bb[:, None, None] * (a @ a)


def operators(y, shift):
    n = shift.shape[1]
    d = 3 * n
    eye = np.eye(d)
    y = y.reshape(4, n, 3)
    f = curv(y, shift)
    t = [block_diag(*adj(y[i])) @ np.kron(np.eye(n)[shift[i]], np.eye(3))
         for i in range(4)]
    gauge = np.vstack([eye - ti for ti in t])
    curl = np.zeros((6 * d, 4 * d))
    for a, (i, j) in enumerate(PAIRS):
        p = block_diag(*adj(f[a]))
        row = slice(a * d, (a + 1) * d)
        left = eye - p @ t[j]
        right = t[i] - p
        close(left @ t[i], (t[i] @ t[j]) @ (t[j].T - eye))
        close(right @ t[j], (t[i] @ t[j]) @ (eye - t[i].T))
        curl[row, i*d:(i+1)*d] = left
        curl[row, j*d:(j+1)*d] = right
    deriv = block_diag(*np.linalg.inv(left_j(f))) @ curl
    frame = block_diag(*t)
    gauge_curv = np.vstack([-block_diag(*algebra(row)) for row in f])
    close(deriv @ gauge, gauge_curv)
    hodge = frame.T @ (curl.T @ curl + gauge @ gauge.T) @ frame
    delta = gauge.T @ gauge
    for i in range(4):
        close(hodge[i*d:(i+1)*d, i*d:(i+1)*d], delta)
    return gauge, curl, deriv, f


def gauge_operator(y, shift):
    n = shift.shape[1]
    y = y.reshape(4, n, 3)
    return np.vstack([np.eye(3*n) - block_diag(*adj(y[i])) @
                      np.kron(np.eye(n)[shift[i]], np.eye(3)) for i in range(4)])


def wilson_algebra():
    shape = (3, 3, 3, 3)
    n, g = math.prod(shape), 3
    shift = grid(shape)
    a0, c0, d0, _ = operators(np.zeros((4, n, g)), shift)
    close(c0, d0)
    anchor = a0[:, g:]
    orth = qr(anchor, mode="full")[0]
    transverse = orth[:, (n-1)*g:]
    assert transverse.shape[1] == (3*n + 1) * g
    harm = np.kron(np.eye(4), np.kron(np.ones((n, 1))/math.sqrt(n), np.eye(g)))
    assert harm.shape[1] == 4*g
    close(anchor.T @ harm, 0)
    close(c0 @ harm, 0)
    spectral = np.log(symbol(shape)[1:]).sum()
    log_g = slogdet(anchor.T @ anchor)[1]
    close(log_g, g * (spectral - math.log(n)))
    ct = c0 @ transverse
    h = ct.T @ ct + (transverse.T @ harm) @ (harm.T @ transverse)
    log_h = slogdet(h)[1]
    close(log_h, 3 * g * spectral)
    close(0.5 * (log_g - log_h), -g * spectral - 0.5 * g * math.log(n))
    y0 = transverse @ RNG.normal(size=transverse.shape[1])
    y0 *= 0.04 / norm(y0)
    close(a0.T @ y0, 0)
    def log_j(y):
        mat = np.column_stack([gauge_operator(y, shift)[:, g:],
                               block_diag(*left_j(y)) @ transverse])
        return slogdet(mat)[1] - 0.5 * log_g
    close(log_j(0 * y0), 0)
    excess = log_j(y0)
    ratio = excess / log_j(y0 / 2)
    assert abs(excess) < 4 * norm(y0)**2 and abs(ratio - 4) < 0.01
    print(f"Root gauge N={n}, dim E={transverse.shape[1]}, "
          f"log jacobian correction={excess:.8g}, doubling ratio={ratio:.7f}")

    # A local transverse slice with arbitrary expansion point. The rotation
    # formulas are exact without the special critical-point choice.
    q = qr(np.column_stack([anchor, harm]), mode="full")[0]
    e1 = q[:, (n-1)*g + harm.shape[1]:]
    w = qr(np.kron(np.ones((n, 1)), np.eye(g)), mode="full")[0][:, g:]
    assert e1.shape[1] == 3 * g * (n-1)
    y_star = y0
    a_star = gauge_operator(y_star, shift)
    gs = a_star @ w
    xs = block_diag(*left_j(y_star)) @ e1
    tau = solve(gs.T @ gs, gs.T @ xs, assume_a="pos")
    close(gs.T @ (xs - gs @ tau), 0)
    eta = RNG.normal(size=e1.shape[1])
    eta *= 0.4 / norm(eta)
    y = y_star + e1 @ eta
    a, c, deriv, f = operators(y, shift)
    v = RNG.normal(size=e1.shape[1])
    v /= norm(v)
    x = block_diag(*left_j(y)) @ e1
    gp = a @ w
    lu = np.linalg.inv(gp.T @ gp)
    pinvx = lu @ gp.T @ x
    close(pinvx - tau,
          lu @ gp.T @ (x - xs - (gp - gs) @ tau)
          + lu @ (gp - gs).T @ (xs - gs @ tau))
    chi = w @ (tau @ eta)
    rotate = np.kron(np.eye(6), block_diag(*adj(-chi)))
    rot_deriv = rotate @ deriv @ (x - a @ block_diag(*left_j(chi)) @ w @ tau)
    def rf(point):
        ff = curv(y_star + e1 @ point, shift)
        return (adj(-w @ (tau @ point))[None, ...] @ ff[..., None]).ravel()
    step = 5e-6
    fd = (rf(eta + step*v) - rf(eta - step*v)) / (2 * step)
    close(fd, rot_deriv @ v, 8e-10)
    assert norm(deriv @ x @ v) >= norm(c @ x @ v) - 1e-10
    # The projected column operation in (23).
    Q, _ = qr(rot_deriv, mode="economic")
    K = np.linalg.inv(Q.T @ rot_deriv)
    close(Q.T @ rot_deriv @ K, np.eye(K.shape[0]))
    low = block_diag(*left_j(y)) @ harm
    original = np.column_stack((gp, low, x))
    replaced = np.column_stack((gp, low, (x-gp @ pinvx) @ K))
    close(slogdet(replaced)[1], slogdet(original)[1] + slogdet(K)[1])
    print(f"SU(2) right-endpoint Hodge and projected Gram verified, "
          f"rotation finite-difference error={norm(fd-rot_deriv@v):.3g}")



def quadrature(periods):
    # Work on the positive octant; split the three nested sums by one axis.
    nodes, weights = roots_legendre(110)
    p = (nodes + 1) * np.pi / 2
    w = weights / 2
    s = np.sin(p/2)**2
    a = np.add.outer(s, s)
    omega_sum = 0.0
    j = {n: 0.0 for n in periods}
    for axis_val, axis_weight in zip(s, w):
        omega = 2 * np.arcsinh(np.sqrt(axis_val + a))
        weight = axis_weight * np.outer(w, w)
        omega_sum += float(np.sum(weight * omega))
        for n in periods:
            j[n] += float(np.sum(weight * (-np.log(-np.expm1(-n * omega)))))
    return omega_sum, j


def scalar_tests():
    cases = [(m, n) for m in (4, 8, 16, 24, 32) for n in (3, m)]
    omega_sum, j = quadrature(sorted({n for m, n in cases} | {64, 96}))
    residuals = []
    for m, n in cases:
        shape = (m, m, m, n)
        volume = math.prod(shape)
        values = symbol(shape)
        i_n = omega_sum - 2 * j[n] / n
        remainder = np.log(values[1:]).sum() - volume * i_n - 2*math.log(m)
        residuals.append(remainder)
        b = max(1, m/n)
        invs = 1/(values + m**-2)
        assert invs.mean() < 1
        assert (invs**2).mean() < math.log(2*m) + b
        assert (invs**4).mean() <= 2 * b * m**4
        # Independent nonconstant Fourier row for (39) and the exact cofactor.
        assert np.mean(values[1:]**-1) < 1
    assert max(map(abs, residuals)) < 5, residuals
    limit = np.pi**2 / 90
    for n in (32, 64, 96):
        assert abs(n**3 * j[n] - limit) < 1 / n**2
    for n in (3, 9, 29):
        om = np.array([0.03, 0.1, 0.75, 1.1])
        lhs = np.log(2*np.cosh(om[:, None])-2*np.cos(2*np.pi*np.arange(n)/n)).sum(axis=1)
        close(lhs, n*om + 2*np.log(-np.expm1(-n*om)))
    print(f"Scalar det log remainders [{min(residuals):.6f}, {max(residuals):.6f}], "
          f"96^3 J_96={96**3*j[96]:.9f} against {limit:.9f}")


def gaussian_axis():
    mass = 0.17
    def raw(shape):
        return -0.5 * np.log(symbol(shape) + mass**2).sum()
    def heat(n, transverse):
        omega = 2*np.arcsinh(np.sqrt(symbol(transverse)+mass**2)/2)
        return -np.log(-np.expm1(-n*omega)).sum()
    def entropy(t, transverse):
        return 2*raw([t] + transverse)-raw([2*t] + transverse)
    for n in [3, 5, 7]:
        m, M, Y, Z, X = 4, 8, 11, 13, 15
        base = entropy(m, [n, M, M])
        y = entropy(m, [n, Y, M])
        yz = entropy(m, [n, Y, Z])
        assert 0 <= y <= (Y/m - 1) * base
        assert 0 <= yz <= (Z/m - 1) * y
        covolume = Y * Z
        left = (raw([M, n, Y, Z])/M - raw([X, n, Y, Z])/X)/covolume
        right = (heat(M, [n, Y, Z])/M - heat(X, [n, Y, Z])/X)/covolume
        close(left, right)
        assert 0 < left <= yz/(M * covolume)
    print("Massive Gaussian periodic axis swaps and both extension bounds verified")


def three_circles():
    energy = np.r_[0, 0.001, 0.04, RNG.uniform(0.01, 1.5, size=12)]
    # Uniform repeated spectra and shifts test affine cancellation.
    s = lambda t: float(logsumexp(-t * energy))
    f = lambda t: s(t) + math.log(127) - 2.5*t
    n, length = 3, 48
    h = s(n)-s(length)
    previous = 0
    for k in [1, 2, 5, 11, 200, 701]:
        j = length + k*(length-n)
        xi = (k*f(n) + f(j) - (k+1)*f(length))/k
        close(h - xi, (s(length)-s(j))/k)
        assert previous <= xi <= h
        alpha = k/(k+1)
        renyi = logsumexp(alpha * (-n*energy-s(n)) +
                          (1-alpha)*(-j*energy-s(j))) / (alpha-1)
        close(k*xi, renyi, 1e-8)
        previous = xi
    second = lambda t: 2*f(t) - 3*f(2*t) + f(4*t)
    a = lambda t: s(t)-s(2*t)
    close(a(n), sum(2**(-j-1)*second((2**j)*n) for j in range(9)) + a(512*n)/512)
    close(h, sum((1-2**(-j-1))*second((2**j)*n) for j in range(4)) +
          (1-1/16)*a(length))
    print(f"Affine cancellation, Rényi and dyadic identities verified, H={h:.8f}")


def subset_info(d, k, lengths):
    # Pair overlaps j suffice.  Relative to the product uniform law, the
    # matrix kernel M_d B^a is known exactly for every integer a>=1.
    m = math.comb(d, k)
    lam = (d-k)/(d-1)
    n = sum(lengths)
    z = (k+1)**n + (d-1)*lam**n
    logz = math.log(z)
    overlaps = np.arange(k+1)
    prior = np.array([math.comb(k, j)*math.comb(d-k, k-j)/m for j in overlaps])
    def kernel(t):
        return (lam**(t-1)*d/k)*overlaps + ((k+1)**t-k*lam**(t-1))
    def pair(t):
        p = prior*kernel(t)*kernel(n-t)/z
        close(p.sum(), 1)
        return p
    def pair_rel(t):
        return pair(t) @ (np.log(kernel(t)) + np.log(kernel(n-t)) - logz)
    # H(XZ) + H(YZ) - H(Z) - H(XYZ).
    triple_rel = sum(float(pair(t) @ np.log(kernel(t))) for t in lengths) - logz
    return triple_rel - pair_rel(lengths[1]) - pair_rel(lengths[2])


def subset_tests():
    k, d = 2, 7
    states = list(itertools.combinations(range(d), k))
    m = len(states)
    inc = np.array([[j in x for j in range(d)] for x in states], dtype=float)
    mat = (d/k * (inc @ inc.T) + 1)/m
    close(np.linalg.eigvalsh(mat), [0]*(m-d)+[(d-k)/(d-1)]*(d-1)+[k+1])
    lengths = (2, 3, 4)
    x, y, z = [np.linalg.matrix_power(mat, t) for t in lengths]
    triple = np.einsum("ij,jk,ki->ijk", x, y, z)
    triple /= triple.sum()
    h = lambda p: -np.sum(p * np.log(p))
    direct = h(triple.sum(axis=0))+h(triple.sum(axis=1))-h(triple.sum(axis=(0,1)))-h(triple)
    close(direct, subset_info(d, k, lengths))
    for n in (6, 12, 20):
        d = (k+1)**(8*n)
        lam = (d-k)/(d-1)
        s = lambda t: np.logaddexp(0.0, math.log(d-1)+t*math.log(lam/(k+1)))
        excess = s(n//2)-s(n)
        close(excess, n/2 * math.log((k+1)/lam))
        assert max(abs(2*s(t)-3*s(2*t)+s(4*t)) for t in range(1, n+1)) < 1e-9
        cmi = subset_info(d, k, (1, n//2, n-n//2-1))
        close(cmi, math.log(k))
    print(f"k-subset cyclic example, CMI={cmi:.9f}, half-length excess={excess:.6f}")



def compressed_excess():
    # A diagonal example with one common lower multiplier and an extra cutoff.
    dim = 1200
    M, n, length, eta, v = 6, 21, 60, 2e-4, 1.8
    energy_a = np.r_[0., RNG.exponential(0.9, dim - 1)]
    log_a = -energy_a
    log_b = log_a + np.log1p(-eta * RNG.random(dim))
    s = lambda d, t: float(logsumexp((d - np.max(d))*t))
    d_eta = -math.log1p(-eta)
    threshold = (s(log_b, M)+v)/(n-M)
    log_star = log_b[log_b >= np.max(log_b)-threshold]
    assert math.log(len(log_star)) <= 2*s(log_a, M)+2*M*d_eta+v
    neglog = -math.log1p(-math.exp(-v))
    excess = lambda d: s(d, n)-s(d, length)
    assert abs(excess(log_a)-excess(log_star)) <= length*d_eta+neglog
    for k in (1, 7, 1000):
        J = length+k*(length-n)
        def xi(d):
            return (k*s(d, n)+s(d, J)-(k+1)*s(d, length))/k
        assert abs(xi(log_a)-xi(log_b)) <= (1+1/k)*length*d_eta
        assert abs(xi(log_b)-xi(log_star)) <= (1+1/k)*neglog
        assert abs(excess(log_a)-xi(log_star)) <= s(log_a, M)/k+(1+1/k)*(length*d_eta+neglog)
    print(f"Shared compression error budgets verified, {len(log_star)}/{dim} states retained")


def group_ball():
    # Noncommutative finite toy group tests (55)–(56) and convolution order.
    group = list(itertools.permutations(range(3)))
    size = len(group)
    product = np.array([[group.index(tuple(a[i] for i in b)) for b in group]
                        for a in group])
    inverse = np.array([np.where(row == 0)[0][0] for row in product])
    shifts = product[inverse]
    conjugate = np.stack([product[product[x], inverse[x]] for x in range(size)])
    f = np.array([int(any(x[i] == i for i in range(3))) for x in group])
    def convolution(u, v):
        return (u[:, None]*v[shifts]).mean(axis=0)
    h = convolution(f, f)
    for x in range(size):
        a = f - f[shifts[x]]
        lhs = convolution(a, a[inverse])
        rhs = 2*h - h[shifts[x]] - h[shifts[inverse[x]]]
        close(lhs, rhs)
        averaged = rhs[conjugate].mean(axis=0)
        assert np.linalg.eigvalsh(averaged[shifts]).min() > -1e-11
    print("S3 translated-ball convolution and positive central order verified")


def period_frame():
    shape = (3, 5, 6, 7)  # short coordinate comes first
    root = (-1, 2, 0, -3)
    links = quat_exp(RNG.normal(0, 0.09, size=(4, *shape, 3)))
    def edge(point, i):
        return links[(i, *(z % size for z, size in zip(point, shape)))]
    def frame(target):
        source = list(root)
        result = np.array([1., 0., 0., 0.])
        for i, dest in enumerate(target):
            while source[i] < dest:
                result = mul(result, edge(source, i))
                source[i] += 1
            while source[i] > dest:
                source[i] -= 1
                result = mul(result, inv(edge(source, i)))
        return result
    def period(x):
        xp = (x[0]+shape[0], *x[1:])
        return mul(frame(xp), inv(frame(x)))
    expected = period(root)
    for point in RNG.integers(-7, 8, size=(36, 4)):
        close(period(point), expected)
        for shift in [1, 2]:
            shifted = point.copy()
            shifted[0] += shift * shape[0]
            pred = frame(point)
            for _ in range(shift):
                pred = mul(expected, pred)
            close(frame(shifted), pred)
    print("SU(2) lifted frame short-axis monodromy is independent of the base point")


def greens():
    # Direct scalar tests of Hardy and the 2->infinity resolvent rows.
    for m in (4, 5, 6):
        shape = (m, m, m)
        n = math.prod(shape)
        eye = np.eye(n)
        grad = []
        for i in range(3):
            shift = np.roll(np.arange(n).reshape(shape), -1, i).ravel()
            grad.append(eye-eye[shift])
        lap = np.vstack(grad).T @ np.vstack(grad)
        coords = np.indices(shape).reshape(3, -1)
        dist = np.minimum(coords, m-coords).max(axis=0)
        weight = 1/(1+dist)
        resolvent = np.linalg.inv(lap+eye/m**2)
        hardy = np.linalg.eigvalsh(resolvent*np.outer(weight, weight))[-1]
        assert 0 < hardy < 8
    for m in (4, 8, 16, 24):
        for n in (3, m):
            shape = (m, m, m, n)
            spectral = 1/(symbol(shape)+m**-2)
            kernel = np.fft.ifftn(spectral.reshape(shape)).real
            close(kernel.sum(), m**2, 1e-8)
            coords = np.indices((m, m, m))
            dist = np.minimum(coords, m-coords).max(axis=0)
            ratio = np.max(kernel * (1+dist[..., None])**2) * n/m
            assert np.min(kernel) > 0 and ratio < 5
    print("Scalar weighted Hardy and thin-period massive Green rows verified")


if __name__ == "__main__":
    notes()
    wilson_algebra()
    scalar_tests()
    gaussian_axis()
    three_circles()
    subset_tests()
    compressed_excess()
    group_ball()
    period_frame()
    greens()
    print("All finite checks passed. No assertion is a proof of a uniform pressure or mass-gap bound.")

