"""Reproduce the finite checks for the variance63 notes. Only NumPy is needed."""
from __future__ import annotations

import itertools
import math
import os
import re
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(630142)


def close(left, right, atol=1e-9, rtol=1e-10):
    np.testing.assert_allclose(left, right, atol=atol, rtol=rtol)


def le(left, right, tol=2e-8):
    assert left <= right + tol * (1 + abs(right)), (left, right)


def angle_bound(z):
    # arcosh(exp(z/2)), evaluated without large exponentials
    assert z >= -1e-7, z
    z = max(z, 0.0)
    return z / 2 + math.log1p(math.sqrt(-math.expm1(-z)))


def check_docs():
    base = Path(__file__).resolve().parent
    tags = []
    for p in base.glob("*.md"):
        s = p.read_text()
        tags.extend(map(int, re.findall(r"\\tag\{(\d+)\}", s)))
        for href in re.findall(r"\]\(([^() ]+)\)", s):
            if "/" not in href:
                assert (base / href).is_file(), (p, href)
        for start, end in [(r"\[", r"\]"), (r"\(", r"\)"), (r"\begin{split}", r"\end{split}")]:
            assert s.count(start) == s.count(end), (p, start)
    assert sorted(tags) == list(range(111, 165)), sorted(tags)


def check_transfer():
    # Independent positive factors on all subsets of axes, repeated for every
    # transverse cell. F is exactly permutation invariant. ell is the
    # coefficient of the linear term along the chosen transfer direction.
    for _ in range(90):
        r = int(rng.integers(3, 13))
        d = int(rng.integers(1, 10))
        s = r + d
        lengths = tuple(sorted(int(x) for x in rng.integers(s, s + 18, 3)))
        energy = [0] + [float(np.exp(rng.uniform(-1, 1))) / s**j for j in range(1, 5)]
        degeneracy = [0] + list(map(int, rng.integers(1, 5, 4)))
        common = float(rng.uniform(0.1, 1.0))
        bulk = float(rng.uniform(-0.09, 0.0))

        def term(j, z):
            return math.log1p(degeneracy[j] * math.exp(-energy[j] * z))

        def parts(xx):
            n = math.prod(xx)
            for j in range(len(xx) + 1):
                for subset in itertools.combinations(xx, j):
                    volume = math.prod(subset)
                    yield j, volume, n / volume

        def raw(xx):
            return common + math.prod(xx) * bulk + sum(
                transverse * term(j, area) for j, area, transverse in parts(xx) if j
            )

        def ell(xx):
            return raw(xx) - common

        def S(t, xx):
            return common + sum(
                transverse * term(j + 1, t * area) for j, area, transverse in parts(xx)
            )

        def H(t, xx):
            total = 0.0
            for j, area, transverse in parts(xx):
                z = energy[j + 1] * area
                p = 1 / (1 + math.exp(t * z) / degeneracy[j + 1]) if t * z < 700 else 0
                total += transverse * z**2 * p * (1 - p)
            return total

        def B(xx, k=r, l=s):
            return S(k, xx) - S(l, xx)

        def P(yy, k=r, l=s):
            return (l - k) * (ell((k,) + yy) - (k / l) * ell((l,) + yy))

        def W(xx, k=r, l=s):
            return B(xx, k, l) + sum(P(yy, k, l) for yy in itertools.combinations(xx, 2))

        def J(xx, center=s, gap=d):
            return S(center - gap, xx) + S(center + gap, xx) - 2 * S(center, xx)

        stub = (s, s, s)
        pp = P((s, s))
        close(raw((r,) + lengths), S(r, lengths) + r * ell(lengths))
        close(pp * s / d, S(r, stub) - S(s, (r, s, s)))
        le(0, pp)
        prod = math.prod((z - r) / d for z in lengths)
        bhat = prod * (B(stub) + sum((z - s) / (z - r) for z in lengths) * pp)
        le(B(lengths), bhat)
        le(W(lengths), prod * W(stub))
        le(J(lengths), min(bhat, J(stub) + 2 * (bhat - B(stub)) - (prod - 1) * pp))
        for xx in itertools.permutations(lengths):
            x, y, z = xx
            yy = (y, z)
            xstub = (s, y, z)
            t = (x - s) / d
            q = s + d
            qvar = d * (ell((r,) + yy) + ell((q,) + yy) - 2 * ell(xstub))
            le(0, qvar)
            le(qvar, P(yy))
            le(B(xx), (1 + t) * B(xstub) + t * P(yy))
            corr = 2 * B(xstub, s, x) - B((r,) + yy, s, x) - B((q,) + yy, s, x)
            close(J(xx), J(xstub) + t * qvar + corr)
            le(P(yy), (y - r) * (z - r) / d**2 * pp)
        for alpha in (2, 3):
            le(W((alpha * s,) * 3, alpha * r, alpha * s),
               alpha * ((alpha * s - r) / d)**3 * W(stub))
        for k in (1, 3):
            le(W((s + k,) * 3, r + k, s + k), (1 + k / d)**3 * W(stub))
        l = max(lengths) + 2
        hh = l - 1 - r
        scale = angle_bound(hh * bhat / d) / hh
        le(J(lengths, center=l - 1, gap=1), scale**2)
        le(H(l - 1, lengths), scale**2)
        b1, b2 = [s * (x - r) / (d * x) for x in lengths[:2]]
        excess = ell(stub) / s**3 - ell(lengths) / math.prod(lengths)
        le(0, excess)
        le(excess, pp / (s * d)**2 * (1 + b1 + b1 * b2))
    print("111-118,127    90 positive product pressures, 540 axial extensions")


def z2_transfer(w_plus, w_minus):
    # 2+1 dimensions, 2x2 space. Tree gauge on three spatial edges.
    edges = []
    for x in range(4):
        for j in (0, 1):
            edges.append((x, x ^ (1 << j)))
    fixed = {0, 1, 3}
    reps = np.ones((32, 8), dtype=int)
    reps[:, [i for i in range(8) if i not in fixed]] = list(itertools.product((-1, 1), repeat=5))
    sites = np.ones((8, 4), dtype=int)
    sites[:, 1:] = list(itertools.product((-1, 1), repeat=3))
    gauges = np.stack([sites[:, x] * sites[:, y] for x, y in edges], axis=1)
    plaquettes = np.stack([
        reps[:, 2*x] * reps[:, 2*(x ^ 1) + 1] * reps[:, 2*(x ^ 2)] * reps[:, 2*x + 1]
        for x in range(4)
    ], axis=1)
    field = np.where(plaquettes > 0, w_plus, w_minus).prod(axis=1)**0.5
    signs = reps[:, None, None] * reps[None, :, None] * gauges[None, None]
    electric = np.where(signs > 0, w_plus, w_minus).prod(axis=3).mean(axis=2)
    return electric * np.outer(field, field) / len(reps)


def distance_angle(a, b):
    u, v = a / np.linalg.norm(a), b / np.linalg.norm(b)
    return 2 * np.arcsin(np.linalg.norm(u - v) / 2)


def check_local():
    count = 0
    for beta in (0.3, 0.7, 1.1):
        z = math.exp(-2 * beta)
        T = z2_transfer(1, z)
        for m in (1, 2, 4, 7, 11):
            value = z * sum((2 * beta)**k / math.factorial(k) for k in range(m + 1))
            fee = -math.log(value)
            Tm = z2_transfer(value, z)
            wm = np.linalg.eigvalsh(Tm)
            le(0, wm[0])
            le(math.log(np.linalg.eigvalsh(T)[-1] / wm[-1]), 12 * fee)
            for n in (3, 4, 6):
                A, B = np.linalg.matrix_power(T, n), np.linalg.matrix_power(T, n - 1)
                a, b = np.linalg.matrix_power(Tm, n), np.linalg.matrix_power(Tm, n - 1)
                le(float((a / A).max()), 1)
                le(math.exp(-12 * n * fee), float((a / A).min()))
                le(abs(distance_angle(A, B) - distance_angle(a, b)), 6 * (2 * n - 1) * fee)
                count += 1
            theta = 2 * np.pi * np.arange(128) / 128
            var = beta * (1 + np.cos(theta))
            weight = z * sum(var**k / math.factorial(k) for k in range(m + 1))
            le(value, float(np.min(weight / np.exp(var - 2*beta))))
            coeffs = np.fft.fft(weight) / len(weight)
            le(0, float(coeffs.real.min()))
            close(coeffs[m + 1:-m], np.zeros_like(coeffs[m + 1:-m]))
    print(f"128-131        {count} finite Z2 angle comparisons and 15 U(1) Fourier truncations")


def mode_sum(L, n, k):
    j = np.arange(1 - (n + 1) // 2, n // 2 + 1)
    rho = math.sin(np.pi / L)**2
    return (L / n) * np.sum(rho * np.cos(2 * np.pi * j * k / n)
                            / (rho + np.sin(np.pi * j / n)**2))


def mode_dense(L, n):
    shape = (n, L, L, L)
    V = math.prod(shape)
    pairs = list(itertools.combinations(range(4), 2))
    shifts = [np.roll(np.arange(V).reshape(shape), -1, axis=j).reshape(-1) for j in range(4)]
    D = np.zeros((6 * V, 4 * V))
    rows = np.arange(V)
    for q, (i, j) in enumerate(pairs):
        a = q * V + rows
        D[a, i * V + rows] = 1
        D[a, j * V + shifts[i]] = 1
        D[a, i * V + shifts[j]] = -1
        D[a, j * V + rows] = -1
    b = np.zeros((n, 6, n, L, L, L))
    for t in range(n):
        b[t, pairs.index((1, 2)), t] = (2**0.5/L) * np.cos(2*np.pi*np.arange(L)/L)[:, None, None]
    b = b.reshape(n, 6 * V)
    proj = D @ np.linalg.lstsq(D, b.T, rcond=1e-11)[0]
    close(proj[:, 0] @ proj, np.array([mode_sum(L, n, k) for k in range(n)]), atol=1e-10)
    le(float((proj**2).mean(axis=1).max()), 2 * mode_sum(L, n, 0) / V)
    # A whole 2*pi sheet shifts just one harmonic label by two.
    coords = np.indices(shape).reshape(4, V)
    sheet = np.zeros((6, V))
    i, j = (0, 1)
    sheet[pairs.index((i, j))] = (2*np.pi/(shape[i]*shape[j])
        - 2*np.pi*((coords[i] == 0) & (coords[j] == 0)))
    coeff = np.linalg.lstsq(D, sheet.ravel(), rcond=1e-11)[0]
    close(D @ coeff, sheet.ravel(), atol=1e-10)


def check_central():
    # Every pair of boundary cubes has two common directions. Their electric
    # layers charge shared faces twice, exactly as needed for the tail bound.
    axes = set(range(4))
    cubes = []
    for normal, side in itertools.product(range(4), range(2)):
        directions = axes - {normal}
        faces = set()
        for fixed in directions:
            for v in (0, 1):
                faces.add(frozenset({(normal, side), (fixed, v)}))
        cubes.append((directions, faces))
    for (u, p), (w, q) in itertools.combinations(cubes, 2):
        i, j = sorted(u & w)[:2]
        def contains(face, axis):
            return axis not in {z[0] for z in face}
        for f in p | q:
            assert int(contains(f, i)) + int(contains(f, j)) >= int(f in p) + int(f in q)
        for z in (i, j):
            assert sum(int(contains(f, z)) for f in p | q) <= 8

    # Build the six plaquettes of one 3-cell, orientation included.
    edges = [(x, d) for x in range(8) for d in range(3) if x & (1 << d) == 0]
    oriented = []
    for d in range(3):
        i, j = sorted(set(range(3)) - {d})
        for side in (0, 1):
            x = side << d
            coords = ((x, i), (x ^ (1 << i), j), (x ^ (1 << j), i), (x, j))
            face = [(edges.index(y), sign) for y, sign in zip(coords, [1, 1, -1, -1])]
            if ((-1)**d) * (2*side-1) < 0:
                face = [(index, -sign) for index, sign in reversed(face)]
            oriented.append(face)
    D = np.zeros((6, 12))
    for j, face in enumerate(oriented):
        for e, sign in face:
            D[j, e] = sign
    close(D.sum(axis=0), np.zeros(12))
    d0 = 6*((2-np.sqrt(2))/4 + np.sqrt(2)*np.pi/48)
    assert d0 > 1
    t = np.linspace(0, np.pi, 5000)
    le(float(np.max((2-np.sqrt(2))/4 + np.sqrt(2)/4*(t-np.pi/4) - np.sin(t/2)**2)), 0)
    # The diagonal SU(2) subgroup admits one odd sign with eta=pi/6 on all faces.
    target = np.full(6, np.pi/6)
    target[0] -= np.pi
    u = D @ np.linalg.lstsq(D, target, rcond=None)[0]
    close(u, target)
    close(np.angle(np.cos(u)*np.exp(1j*u)), np.full(6, np.pi/6))
    close(np.sum(1-np.cos(u)**2), 1.5)

    # Real noncommuting H = SU(2), complex scalar U(1) factors.
    gen = np.random.default_rng(151162)
    size = 4096
    a = gen.normal(size=(size, 12, 4))
    a /= np.linalg.norm(a, axis=2, keepdims=True)
    S = np.zeros((size, 12, 2, 2), dtype=complex)
    S[:, :, 0, 0] = a[:, :, 0] + 1j*a[:, :, 1]
    S[:, :, 0, 1] = a[:, :, 2] + 1j*a[:, :, 3]
    S[:, :, 1, 0] = -np.conj(S[:, :, 0, 1])
    S[:, :, 1, 1] = np.conj(S[:, :, 0, 0])
    char = np.empty((size, 6))
    for j, face in enumerate(oriented):
        value = np.eye(2)
        for edge, sign in face:
            h = S[:, edge]
            value = value @ (h if sign > 0 else h.transpose(0, 2, 1).conj())
        char[:, j] = np.trace(value, axis1=1, axis2=2).real / 2
    z = gen.uniform(-np.pi, np.pi, (size, 12))
    eta = np.angle(char * np.exp(1j*(z @ D.T)))
    charge = eta.sum(axis=1)/np.pi
    close(charge, np.round(charge))
    close(np.prod(np.sign(char), axis=1), (-1.0)**np.round(charge))
    bad = np.abs(charge) > 0.5
    le(2*np.pi, float((np.arccos(abs(char)) + abs(eta)).sum(axis=1)[bad].min()))
    small = bad & (np.abs(eta).max(axis=1) < np.pi/2)
    assert small.any()
    le(d0, float((1-np.abs(char)*np.cos(eta)).sum(axis=1)[small].min()))
    print(f"151-162        28 boundary pairs, 4096 U(2) cubes, {small.sum()} nonclosed small-angle cubes")


def check_abelian():
    mode_dense(3, 3)
    mode_dense(4, 3)
    gap = math.pi * (math.cosh(math.pi / 2) - 1) / math.sinh(math.pi)
    le(8 * 40 * math.exp(-64**2 / 160), gap / 4)
    for L in (64, 128, 1024, 4096):
        for n in (L, L - 1):
            le(mode_sum(L, n, 0), 20)
            signal = mode_sum(L, n, math.ceil(n / 4)) - mode_sum(L, n, n // 2)
            le(abs(signal - gap), 6/L)
    for _ in range(100):
        y = rng.exponential(1, 20) * 10**rng.uniform(-3, 1)
        p = np.exp(-y)
        p /= p.sum()
        q = rng.normal(size=(20, 20))
        q = (q + q.T) / 2
        obs = (q / np.linalg.norm(q, ord=2))**2
        diff = (p**0.75) @ obs @ (p**0.25) - np.sqrt(p) @ obs @ np.sqrt(p)
        le(0, diff)
        le(diff**4, p @ (y - p @ y)**2)
    print(f"119-126        2 real cochain projections, 8 finite modes and 100 spectra, limit={gap:.9f}")


def check_derivative():
    nodes, weights = np.polynomial.legendre.leggauss(70)
    k = 22 * (nodes + 1)
    w = (22 / np.pi) * weights
    w3 = w[:, None, None] * w[None, :, None] * w[None, None, :]
    prev = math.inf
    for n in (16, 32, 64, 128):
        q = np.sin(k / (2 * n))**2
        omega = 2 * n * np.arcsinh(np.sqrt(q[:, None, None] + q[None, :, None] + q[None, None, :]))

        def vals(u):
            b = u * omega
            den = np.expm1(b)
            z = -np.log(-np.expm1(-b))
            first = -omega / den
            sec = omega**2 * (den + 1) / den**2
            return np.array([2 * np.sum(w3 * y) for y in (z, first, sec)])

        def combine(u):
            v = vals(u)
            r = 2 * v - np.array([1, 2, 4]) * vals(2 * u)
            return np.array([v, r])

        obs = combine(1)
        target = np.array([np.pi**2/45, np.pi**2/24])[:, None] * np.array([1, -3, 12])
        sec_diff = (combine(1 + 1/n) + combine(1 - 1/n) - 2*obs)[:, 0] * n**2
        err = max(abs(obs/target - 1).max(), abs(sec_diff / target[:, 2] - 1).max())
        assert err < prev, (n, err, prev)
        prev = err
    le(prev, 0.001)
    print(f"132-137        4 free dispersion quadratures, final max. relative error={prev:.3g}")


def nested_transfer(values):
    n = len(values)
    result = values[-1] * np.eye(n)
    for j in range(n - 1):
        P = np.eye(n)
        P[j:, j:] = 1 / (n - j)
        result += (values[j] - values[j + 1]) * P
    return result


def check_obstruction():
    ratios = []
    for k in (24, 48, 96, 176):
        L = 2.0**k
        beta = k
        b = math.log(beta)
        s, r = beta**2, 3
        d = s - r
        # Leading monochrome terms. The exact spanning-tree error is
        # super-polynomial along this sequence.
        z = b * (s/L)**4
        B = math.log1p(math.expm1(z * d/s) * beta / (math.exp(z) + beta))
        Bhat = B * ((L-r)/d)**3
        h = L - 1 - r
        true_C = math.log1p(math.tanh(b/(2*L))**2)
        upper = (angle_bound(h * Bhat / d) / h)**2
        ratios.append(true_C / upper)
        le(abs(4 * true_C * L**2 / b**2 - 1), 0.001)
        le(true_C / upper, 1)
    assert list(sorted(ratios)) == ratios
    for R in (1.0, 1.4):
        target = 2 * R**6 / (1 + R**4)**3
        for b in (24, 80, 240):
            y = np.arange(b*b + 1) / (b*b)
            count = np.floor(np.exp(b * (2 * y - y**2)))
            E = R**3 * b * y**2
            p = count * np.exp(-R * E)
            p /= p.sum()
            scaled = p @ (E - p @ E)**2 / b
            le(abs(scaled / target - 1), 5/b)
    values = np.sort(rng.uniform(0.1, 1, 13))[::-1]
    values[0] = 1.0
    T = nested_transfer(values)
    assert T.min() > 0
    close(T.sum(axis=1), np.ones(len(T)))
    close(np.linalg.eigvalsh(T)[::-1], values)
    print(f"138-141        two different color models, nested projections, sharpness ratios={np.round(ratios,4)}")


def check_grid():
    # Genuine 1+1 U(1) Wilson example with two complete observed time
    # slices. The holonomy is the single orbit coordinate. For a clock
    # cubature the time-link integral gives the same character constraint.
    beta, space, time = 1.3, 3, 7
    N = space * time
    k = 2 * space
    eta = 1e-11 / (6 * N)
    m = math.ceil((2*beta-math.log(eta))/math.log(2)) - 1
    v = -6*N*math.log1p(-eta)
    rho = 1 + 1/(256*(1+beta))
    logtheta = math.log(16) + 18*beta + math.log(rho+1) - 2 * math.log(rho-1)
    ell = math.ceil((logtheta+math.log(k/1e-10))/math.log(rho))
    theta = math.exp(logtheta - ell * math.log(rho))
    count = max(6*m, 2*ell) + 1

    def readout(size, cutoff):
        t = np.arange(size) * (2*np.pi / size)
        if cutoff is None:
            weight = np.exp(-beta*(1-np.cos(t)))
        else:
            x = beta*(1+np.cos(t))
            term = np.ones(size)
            weight = term.copy()
            for j in range(1, cutoff+1):
                term *= x/j
                weight += term
            weight *= math.exp(-2*beta)
        coeff = np.fft.fft(weight).real / size
        coeff /= coeff[0]
        def K(j):
            return np.fft.fft(coeff**(space*j)).real
        p, q = K(1)*K(time-1), K(3)*K(time-3)
        close(p.mean(), q.mean())
        r = (p + q) / 2
        Z = r.mean()
        angular = np.array([(((p-q)/2)**2 / r).mean()/Z, 2-2*np.sqrt(p*q).mean()/Z])
        p = K(2) ** 2
        q = K(3) ** 2
        p /= p.mean()
        q /= q.mean()
        relative = [np.mean(p**alp * q**(1-alp)) for alp in (0.001, 0.25, 0.5, 0.99)]
        relative += [np.mean(p*q/(p+t*q)) * t/(1+t)
                     for t in (1e-10, 0.03, 1, 1e2, 1e7)]
        return angular, np.array(relative)

    ref, baselines = readout(1 << 18, None)
    result, stats = readout(count, m)
    assert abs(np.log(stats/baselines)).max() <= v-k*math.log1p(-theta)
    error = np.abs(ref - result)
    bound = k * math.exp(v) * theta * np.array([1, 2]) + 4*math.expm1(v)
    assert np.all(error < bound) and np.all(bound < 1e-8), (error, bound)
    assert np.all(result > 0.001)
    print(f"146-150,164    U(1) holonomy cubature, m={m}, nodes={count}, D,H²={result}")


def rotation_rule(alpha, degree):
    nodes, weights = np.polynomial.legendre.leggauss(100)
    x = (nodes + 1) / 2
    u = ((1-x*x)/(1+x*x))**2
    du = 8*x*(1-x*x)/(1+x*x)**3
    base = weights/2 * alpha * (1-u)**(alpha-1) * du / (1+x*x)**degree
    monomials = np.vander(x, N=degree+1, increasing=True)
    Q = np.linalg.qr(monomials * np.sqrt(base[:, None]))[0]
    pts, vectors = np.linalg.eigh(Q.T @ (x[:, None] * Q))
    w = base.sum() * vectors[0]**2 * (1+pts*pts)**degree
    assert (w > 0).all() and (pts > 0).all() and (pts < 1).all()
    close(w.sum(), 1, atol=5e-12)
    return 2*np.arctan(pts), w


def su_rule(size, degree):
    if size == 1:
        return np.ones((1, 1, 1), dtype=complex), np.ones(1)
    lower, lower_w = su_rule(size-1, degree)
    count = 2*degree + 1
    phases = np.exp(2j*np.pi*np.arange(count)/count)
    rules = [rotation_rule(size-i-1, degree) for i in range(size-1)]
    factors = [range(count) for _ in range(size)] + [range(degree+1) for _ in rules]
    frames, weights = [], []
    for label in itertools.product(*factors):
        phase = phases[list(label[:size])]
        R = np.eye(size, dtype=complex)
        w = 1/count**size
        for i, (nodes, vals) in enumerate(rules):
            u = label[size+i]
            c, s = np.cos(nodes[u]), np.sin(nodes[u])
            G = np.eye(size)
            G[i:i+2, i:i+2] = [[c, -s], [s, c]]
            R = G @ R
            w *= vals[u]
        R = phase[:, None] * R
        R[:, -1] /= phase.prod()
        B = np.tile(R, (len(lower), 1, 1))
        B[:, :, 1:] = R[:, 1:] @ lower
        frames.append(B)
        weights.append(w * lower_w)
    return np.concatenate(frames), np.concatenate(weights)


def check_su():
    counts = []
    for size, degree in [(2, 6), (3, 2)]:
        nodes, w = su_rule(size, degree)
        assert len(nodes) == math.prod((2*degree+1)**j * (degree+1)**(j-1)
                                      for j in range(2, size+1))
        counts.append(len(nodes))
        close(w.sum(), 1)
        close(np.linalg.det(nodes), np.ones(len(nodes)))
        X = nodes.reshape(len(nodes), size**2)
        close(w @ X, np.zeros(size**2))
        close(X.conj().T @ (w[:, None] * X), np.eye(size**2)/size)
        if size == 3:
            close(X.T @ (w[:, None] * X), np.zeros((size**2, size**2)))
        for j in range(1, degree//2+1):
            close(w @ (np.abs(X)**(2*j)), np.ones(size**2)/math.comb(size-1+j, j))
    print(f"163            SU(2) degree 6 and SU(3) degree 2, nodes={counts}")


def root_error(a, b):
    # Stable form of (a+b)/2-sqrt(a*b)
    return (np.sqrt(a) - np.sqrt(b))**2 / 2


def check_glaeser_scalar():
    count = 0
    for a in (0.1, 1.0):
        for v, h in ((1, 1), (2, 1), (2, 2)):
            data = np.array(list(itertools.product(range(4), repeat=2*v+h+1)), dtype=float)
            lhs = 2 * root_error(data[:, v], data[:, v+h])
            delta = (data[:, v+h] - data[:, v]) / (h * a)
            M = np.max(np.abs(np.diff(data, n=2, axis=1)), axis=1)/a**2
            rhs = (h * a)**2 * np.maximum(M, np.abs(delta) / ((v + h/2)*a))
            le(float(np.max(lhs - rhs)), 0)
            count += len(data)
    z = np.geomspace(1e-10, 300, 10000)
    for j, constant in enumerate([0.5, 0.75, 4.5], start=1):
        le(float(np.max(0.5 * (z**j / np.sinh(z))**2)), constant)
    assert 0.5 + 2 * (2 * (1.25 + 6 * math.sqrt(27/8)))**0.5 < 11
    return count


def check_glaeser():
    count = check_glaeser_scalar()
    largest = 0
    for trial in range(80):
        a = rng.choice([0.015, 0.1, 1.0])
        w, v = map(int, rng.integers(1, 7, 2))
        h = int(rng.integers(1, v + 1))
        b = 2 * v + int(rng.integers(1, 6))
        c, R = b + h, 2*w + 2*b + h
        D = 2*w + h + 4*v
        energies = np.r_[0, np.sort(rng.uniform(0.003, 0.35, 7))]
        if trial % 2:
            T = nested_transfer(np.exp(-energies))
        else:
            U = rng.uniform(size=(8, 8))
            T = np.eye(8) + 0.02 * (U.T @ U)
            T /= np.linalg.eigvalsh(T)[-1]
            energies = -np.log(np.linalg.eigvalsh(T)[::-1])
        assert np.min(T) > 0

        def F(j):
            return np.log(np.sum(np.exp(-j * energies)))

        m = (F(R-D) - F(R+D)) / (2*D)
        eps = np.expm1((F(R-D)+F(R+D)-2*F(R))/2)
        Z = np.exp(m*R + F(R))
        kernels = {i: np.linalg.matrix_power(T, i) * np.exp(m*i) for i in range(1, max(w, c+v)+1)}
        A, B, W = kernels[b] / Z**0.5, kernels[c] / Z**0.5, kernels[w]
        f = np.stack([kernels[i] for i in range(b-v, c+v+1)]) / Z**0.5
        for j, constant in enumerate([0.5, 0.75, 4.5], start=1):
            moment = np.diff(f, n=j, axis=0) / a**j
            bound = (v*a)**(2*j) * (moment**2).sum(axis=(1, 2)).max()
            le(bound, constant * eps)
        M = np.sqrt(A*B)
        e = root_error(A, B)
        le(float(np.linalg.norm(e)) * 2 * v**2,
           h**2 * np.sqrt((1.25 + 6 * np.sqrt(27/8)) * eps))
        p = np.einsum("xz,zy,yt,tx->xzyt", W, A, W, B)
        q = np.einsum("xz,zy,yt,tx->xzyt", W, B, W, A)
        close(p.sum(), 1)
        close(q.sum(), 1)
        H4 = ((np.sqrt(p)-np.sqrt(q))**2).sum()
        H3 = ((np.sqrt(p.sum(axis=3))-np.sqrt(q.sum(axis=3)))**2).sum()
        close(H4, 2 - 2 * np.sum(M * (W @ M @ W)))
        le(H3, H4)
        le(H4, 2*H3)
        le(H4 * v**2, 11 * eps * h**2)
        largest = max(largest, H4 * v**2 / (eps * h**2))
    print(f"142-145        {count} nonnegative grids, 80 transfer layouts, max. sampled ratio={largest:.5g}")


if __name__ == "__main__":
    check_docs()
    check_transfer()
    check_local()
    check_abelian()
    check_derivative()
    check_obstruction()
    check_glaeser()
    check_grid()
    check_central()
    check_su()
    print("variance63 checks passed")

