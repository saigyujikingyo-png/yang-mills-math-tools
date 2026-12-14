"""R109 independent finite-circle checks. Run with -I -B and NumPy."""
from fractions import Fraction as Q
from math import asin, cosh, exp, floor, log, pi, sqrt
from pathlib import Path
import runpy
import numpy as np


def near(a, b, tol=2.e-10):
    assert np.max(np.abs(np.asanyarray(a) - np.asanyarray(b))) < tol


def transfer_tests():
    """Arbitrary two-cell half-swap. Haar constants cancel in orthonormal coordinates."""
    rng = np.random.default_rng(109)
    count = 0
    worst = 0.
    for n in [4, 6, 8]:
        p = np.arange(n) ^ 1
        g = np.eye(n)[p]
        odd = (np.eye(n) - g) / 2.
        basis = np.sqrt(2.) * odd[:, ::2]
        for _ in range(10):
            W = np.exp(rng.normal(size=(n, n)))
            J = W @ W.T
            T = J + g @ J @ g + 1.5 * np.eye(n)
            T = T / np.linalg.eigvalsh(T)[-1]
            eig = np.linalg.eigvalsh(T)
            eo, U = np.linalg.eigh(basis.T @ T @ basis)
            assert eo[0] > 0.
            for d in [1, 2]:
                l = 8 * d
                power = lambda t: np.linalg.matrix_power(T, t)
                K = lambda t: np.trace(power(t))
                kl = K(l)
                H = power(2 * d)
                D = np.diag(power(l))
                prob = D / kl
                A = power(4 * d) / sqrt(kl)
                omega = np.sqrt(np.outer(prob, prob))
                kernel = A / omega
                C = A**2
                L = (A @ A) / omega
                near(C.sum(axis=1), prob)
                near(np.diag(L), 1.)
                X = kl**2 / K(2 * l)
                kappa = kl / K(2 * l)
                y = kappa * eig**l
                q = np.sum(y * (1 - y)**2)
                near(q, X * (kl * K(3 * l) / K(2 * l)**2 - 1))
                near(np.sum((omega * L)**2), 1 / X)
                loss = np.sum(C * (1 - L))
                assert loss > -1e-12
                R = 2 / pi * np.arcsin(np.clip(L, 0., 1.))
                np.fill_diagonal(R, 1.)
                assert np.linalg.eigvalsh(R)[0] > -1e-10
                assert np.sum((R * omega)**2) <= 1 / X + 1e-10
                assert np.sum(C * (1 - R)) <= sqrt(max(0., loss)) + 1e-10
                for j in (1, d, 2 * d, 4 * d, 7 * d):
                    s = j / l
                    P = kappa**s * power(j)
                    near(np.sum((A - P / sqrt(X))**2), np.sum((np.sqrt(y) - y**s)**2) / X)
                    rhs = (2 * (kappa**s - np.sum(y**(1 + s)) / X)
                           + 3 / X * (q + np.sum((np.sqrt(y) - y**s)**2)))
                    assert loss <= rhs + 1e-10
                for col in range(n // 2):
                    psi = basis @ U[:, col]
                    assert np.max(abs(g @ psi + psi)) < 1e-12
                    f = np.sign(psi)
                    J = (power(d) * f) @ power(d)
                    F = J / H
                    assert np.max(abs(F)) <= 1. + 1e-12
                    np.testing.assert_allclose(g @ F @ g, -F, atol=1e-12)
                    raw = f @ C @ f
                    actual = np.einsum("ab,bc,cd,da,ab,cd->", H, H, H, H, F, F) / kl
                    near(raw, actual)
                    e2 = np.sum(power(6 * d) * H * F**2) / kl
                    q0 = 2 * eo[col]**l / kl
                    M = 2 * np.trace(odd @ H)
                    alpha = kl / K(4 * d)
                    err = np.linalg.norm(power(6 * d) - alpha * H)
                    near(err**2, K(12 * d) - kl**2 / K(4 * d))
                    v = (alpha * M + err * sqrt(max(0., M))) / kl
                    assert -2e-12 <= q0 <= actual + 2e-12 <= e2 + 4e-12 <= v + 6e-12
                    if col == n // 2 - 1:
                        shear = np.trace(g @ power(l)) / kl
                        Lminus = np.trace(odd @ power(l // 2)) / sqrt(kl)
                        assert 1. - shear <= sqrt(2. * max(actual, 0.)) * Lminus + 2.e-10
                    # Omitting the density ratio in B7 is generally not an equality.
                    worst = max(worst, abs(e2 - np.sum(J**2) / kl))
                    count += 1
    assert worst > 1.e-6
    print("odd spectral signs", count, "wrong-density discrepancy", round(worst, 7))


def spin_projection(n, z, frozen):
    """Conditional mean in a periodic Ising chain. Columns are coefficients of E[spin_i]."""
    support = np.sort(np.asarray(tuple(frozen), dtype=int))
    assert support.size
    M = np.eye(n)
    for index, left in enumerate(support):
        right = int(support[(index + 1) % len(support)])
        length = (right - left) % n or n
        for a in range(1, length):
            b = length - a
            i = (left + a) % n
            M[i, i] = 0.
            M[left, i] += (z**a - z**(a + 2*b)) / (1 - z**(2 * length))
            M[right, i] += (z**b - z**(b + 2*a)) / (1 - z**(2 * length))
    return M


def overlapping_chain(l, w, tau):
    """Single-spin subspace is invariant for all contiguous conditional resamplings."""
    nsites = set(range(l))
    z = exp(-tau / l)
    dist = np.subtract.outer(np.arange(l), np.arange(l)) % l
    cov = (z**dist + z**(l - dist)) / (1. + z**l)
    d = l // 8
    m = d // w
    grid = [q * d + j * w for q in range(8) for j in range(m)]
    I = np.eye(l)
    sections = [set(grid[i::2]) for i in (m % 2, (m + 1) % 2)]
    E, O = (spin_projection(l, z, sec) for sec in sections)
    B = E @ O @ E
    H = np.zeros_like(I)
    parts = [np.zeros_like(I), np.zeros_like(I)]
    for i in range(l):
        block = {(i + j) % l for j in range(w)}
        which = 0 if block.isdisjoint(sections[0]) else 1
        assert block.isdisjoint(sections[which])
        V = (I - spin_projection(l, z, nsites - block)) / w
        H += V
        parts[which] += V
        for index, sec in enumerate(sections):
            if i not in sec:
                parts[index] += (I - spin_projection(l, z, nsites - {i})) / (2 * l)
    HE, HO = parts
    near(H.T @ cov, cov @ H)
    near(HE @ E, 0.)
    near(HO @ O, 0.)
    near(E @ E, E)
    near(E.T @ cov, cov @ E)
    near(O.T @ cov, cov @ O)
    b = 4.
    resolvent = np.linalg.inv(I + HO / b)
    v1 = spin_projection(l, z, [d, l - d])[:, 0]
    v2 = np.roll(v1, 4 * d)
    near(E @ v1, v1)
    near(E @ v2, v2)
    q = v2 @ cov @ v1
    near(q, 1. / cosh(tau / 2))
    first = v1
    for j in range(m + 1):
        near(v2 @ cov @ first, q)
        first = B @ first
    defect = abs(v2 @ cov @ first - q)
    assert defect > 1.e-10
    v = v1 @ cov @ v1
    count = 0
    for vec in [v1, np.sin(np.arange(l) * .37), np.cos(np.arange(l) * .19)]:
        vec = E @ vec
        a = resolvent @ vec
        p = vec @ cov @ (I - B) @ vec
        assert (vec - a) @ cov @ (vec - a) <= p + 1e-9
        assert a @ cov @ H @ a <= b * p / 2 + 1e-9
        count += 1
    L = log(8 * v / q)
    n = floor(m * m / L)
    if 2 * n + 1 >= 16 * (v / q)**2:
        h = resolvent @ np.linalg.matrix_power(B, n) @ v1
        score = v2 @ cov @ h
        assert score >= q / 4
        h2 = h @ cov @ h
        assert q*q/(16*v) <= h2 <= v
        assert np.sum(abs(h)) <= 1. + 1e-10
        energy = h @ cov @ H @ h
        assert energy <= b * v / (2 * (2 * n + 1))
        transform = np.linalg.cholesky(cov).T
        selfadjoint = transform @ H @ np.linalg.inv(transform)
        near(selfadjoint, selfadjoint.T)
        values, basis = np.linalg.eigh(selfadjoint)
        cut = 64 * b * L * (v / q)**2 / (m * m)
        low = basis[:, values <= cut].T @ transform @ v2
        assert low @ low >= q*q / (64 * v)
        # B25, retaining the unrounded projection of each endpoint separately.
        for cutoff in (0.1, 1., 8., 64., 1024.):
            proj = basis[:, values <= cutoff / (m * m)].T @ transform
            power = np.linalg.matrix_power(B, n)
            upper = 0.
            error = 1. / sqrt(2 * n + 1) + sqrt(b * m * m / (2 * (2*n+1) * cutoff))
            for idx in (0, 4 * d):
                spin = E @ I[:, idx]
                val = proj @ spin
                weight = val @ val
                upper = max(upper, weight)
                flow = power @ spin
                assert flow @ cov @ flow <= weight + 2 * error + 1.e-9
            actual = (E @ I[:, 0]) @ cov @ (E @ I[:, 4 * d])
            assert actual <= upper + 2 * error + 4 * exp(-m*m/(2*n)) + 1.e-9
        count += 1
    h = resolvent @ np.linalg.matrix_power(B, m*m) @ (v1 / sqrt(v))
    diff = v1 / sqrt(v) - h
    assert (diff @ cov @ diff + m*m/b * h @ cov @ H @ h) < 100 * (1 - q / v)
    return count, defect


def circle_tests():
    stats = [overlapping_chain(l, w, t)
             for l, w in [(16, 1), (16, 2), (24, 2), (64, 1), (96, 2), (192, 3)]
             for t in [.37, 1.4, 3.]]
    assert sum(n == 4 for n, _ in stats) >= 3
    print("overlapping Ising circles", len(stats), "B4", sum(n == 4 for n, _ in stats),
          "max m+1 discrepancy", round(max(z for _, z in stats), 7))
    count = 0
    for m in [1, 2, 3, 5, 8, 17, 71, 200]:
        for th in np.linspace(1.e-6, pi / 2, 2000):
            x = np.cos(th)**2
            p = (np.sin((m + 1) * th) / ((m + 1) * np.sin(th)))**2
            assert 1 - p + 1.e-12 >= 4 / (3 * pi**2) * min(1, m*m*(1 - x))
            count += 1
    assert 2/pi*asin(1/cosh(pi/32)) > .93
    print("Fejer points", count)


def flat_family():
    # R=I+J on N position labels, tensored with the average on a two-state fiber.
    for n in [10, 100, 1000, 10000, 10**6]:
        t = Q(1, 2)
        K = 1 + (n - 1) * t**2
        K2 = 1 + (n - 1) * t**4
        K3 = 1 + (n - 1) * t**6
        X = K * K / K2
        q = X * (K * K3 / K2**2 - 1)
        off = (1 - t*t) / K
        loss = (n - 1) * (1-t)**2 / (n*K) * (1 - off)
        assert abs(X - n) < 10 and 0 < q < 37 and loss < Q(1, n)
        # The first term of B13 at s=1/2 tends to 2, whereas loss tends to zero.
        kappa = K / K2
        upper = 2 * sqrt(float(kappa)) * (1 - (1 + (n - 1) * t**3) / K)
        if n >= 1000:
            assert upper > 1.95
    print("fixed auxiliary time", f"{upper:.7f}", "actual loss", f"{float(loss):.9g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    runpy.run_path(str(Path(__file__).with_name("prices.py")), run_name="__main__")
    transfer_tests()
    circle_tests()
    flat_family()
    print("all R109 checks passed")
