"""Offline finite checks for the strip, coverage and spectral-bin estimates.

Python 3.10+, NumPy.  Run with python3 -B check.py.  No network or file I/O.
This script exercises finite identities; it does not certify a physical mass gap.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
from fractions import Fraction
from itertools import combinations, product
from math import exp, log, pi, sqrt
from random import Random

import numpy as np

TOL = 8e-9


def near(x, y):
    assert abs(x - y) <= TOL * max(1, abs(x), abs(y)), (x, y)


def lower(x, y):
    assert x <= y + TOL * max(1, abs(x), abs(y)), (x, y)


def runs(u, n):
    if len(u) == n:
        return [list(range(n))]
    out = []
    for a in sorted(u):
        if (a - 1) % n in u:
            continue
        row = [a]
        while (row[-1] + 1) % n in u:
            row.append((row[-1] + 1) % n)
        out.append(row)
    return out


def mask_geometry(n, u, g):
    circle = set(range(n))
    gaps = runs(circle - u, n)
    assert 1 <= len(gaps) <= 2
    far = {x for gap in gaps for x in gap[g:-g]}
    narrow = circle - u - far
    assert len(narrow) <= 4 * g and len(runs(narrow, n)) <= 4
    # Every u-to-far gap has at least g unused sites.
    for step in range(-g, g + 1):
        assert not ({(x + step) % n for x in u} & far)
    if n <= 96 * g:
        return 0
    cover = narrow | {x for gap in runs(circle - narrow, n)
                      if len(gap) < g for x in gap}
    assert len(cover) <= 8 * g and len(runs(cover, n)) <= 4
    forbidden = {(x - y + step) % n for x in cover for y in cover
                 for step in range(-g, g + 1)}
    assert len(forbidden) <= 96 * g and 0 in forbidden
    available = set(circle)
    accepted = []
    while available:
        a = min(available)
        accepted.append(a)
        available.difference_update((a + i) % n for i in forbidden)
    assert len(accepted) * 96 * g >= n
    for a, b in combinations(accepted, 2):
        assert (a - b) % n not in forbidden
    return len(accepted)


def geometry():
    count = large = placements = 0
    for n in range(8, 15):
        for p in (2, 4):
            for cuts in combinations(range(n), p):
                u = {x for i in range(0, p, 2)
                     for x in range(cuts[i], cuts[i + 1])}
                for zone in (u, set(range(n)) - u):
                    for g in range(2, n // 4 + 1):
                        mask_geometry(n, zone, g)
                        count += 1
    rng = Random(100)
    for g in (2, 3, 4, 5):
        n = 257 * g
        for _ in range(40):
            p = rng.choice((2, 4))
            cuts = sorted(rng.sample(range(n), p))
            zone = {x for i in range(0, p, 2)
                    for x in range(cuts[i], cuts[i + 1])}
            placements += mask_geometry(n, zone, g)
            large += 1
    return count, large, placements


def herm(x):
    return (x + x.conj().T) / 2


def entropy(vals):
    vals = np.asarray(vals)
    lower(-2e-10, vals.min(initial=0))
    vals = vals[vals > 1e-15]
    return float(-vals @ np.log(vals))


def entropy_matrix(rho):
    return entropy(np.linalg.eigvalsh(herm(rho)))


def trace_norm(x):
    return float(np.abs(np.linalg.eigvalsh(herm(x))).sum())


def positive_trace(x):
    return float(np.maximum(np.linalg.eigvalsh(herm(x)), 0).sum())


def pure_cut(x, keep, dims):
    row = sorted(keep)
    rest = sorted(set(range(len(dims))) - set(row))
    d = int(np.prod([dims[i] for i in row]))
    return x.reshape(dims).transpose(row + rest).reshape(d, -1)


def marginal(x, keep, dims):
    t = pure_cut(x, keep, dims)
    return t @ t.conj().T


def pure_entropy(x, keep, dims):
    t = pure_cut(x, keep, dims)
    return entropy(np.linalg.svd(t, compute_uv=False) ** 2)


def thermal(n, s, lam):
    """One spectator of an n by s by 1 by 1 Z2 Wilson torus."""
    spin = np.asarray(list(product((-1., 1.), repeat=n)))
    mag = np.prod(1 + lam * spin * np.roll(spin, 1, axis=1), axis=1)
    electric = np.prod(1 + lam * spin[:, None, :] * spin[None, :, :], axis=2)
    step = np.sqrt(mag[:, None] * mag[None, :]) * electric
    w, u = np.linalg.eigh(step)
    lower(-1e-9 * w[-1], w[0])
    w = np.maximum(0, w / w[-1])
    q = w ** s
    L = log(q.sum())
    q = q / q.sum()
    return q, u, L


def charge(n, s, lam):
    r = lam ** (n * s)
    return log(1 + r), entropy([1 / (1 + r), r / (1 + r)])


def strips():
    """Two spectator Ising ladders and the exact two-dimensional flux pair."""
    records = []
    n, s, g = 8, 4, 2
    dims = [2] * (2 * n)
    all_sites = set(range(n))
    for lam in (0.2, 0.47, 0.73, 0.87):
        q, u, ls = thermal(n, s, lam)
        f = (u * np.sqrt(q)) @ u.T
        lf, hf = charge(n, s, lam)
        H, L = 2 * entropy(q) + hf, 2 * ls + lf
        lower(L, H)
        cache = {}

        def S(cuts):
            cuts = frozenset(cuts)
            if not cuts or len(cuts) == 2 * n:
                return 0.
            if cuts not in cache:
                cache[cuts] = 2 * pure_entropy(f, cuts, dims) + hf
            return cache[cuts]

        def pair(region):
            return region | {n + x for x in region}

        def chi(region):
            return H + S(region) - S(all_sites - region)

        def match(region):
            return 2 * S(region) - S(pair(region))

        def Hgap(region):
            return chi(region) - match(region)

        def mi(a, c):
            return S(a) + S(c) - S(a | c)

        def sx(length):
            return 2 * thermal(s, length, lam)[2] + charge(s, length, lam)[0]

        B = 2 * sx((g - 1) / 2)
        cost = 2 * B - sx(n)
        a, b, c, d = (set(range(2 * i, 2 * i + 2)) for i in range(4))
        D = S(a | b | c) - S(a)
        near(S(all_sites), H)
        near(chi(a | c), H)
        near(2 * D, chi(a | b | c) - chi(a))
        lower(mi(a, c), cost)
        lower(mi(pair(a), pair(c)), cost)
        lower(H, 2 * D + cost)
        near(2 * D - H, chi(a | c) - chi(a) - chi(c))
        near(match(a | c) - match(a) - match(c),
             mi(pair(a), pair(c)) - 2 * mi(a, c))
        for width in range(1, n):
            zone = set(range(width))
            far = set(range(width + g, n - g))
            thin = all_sites - zone - far
            near(chi(zone) + chi(all_sites - zone), 2 * H)
            lower(0, Hgap(zone))
            lower(Hgap(zone), mi(pair(zone), pair(far)) + chi(thin))
        records.append(tuple(round(x, 7) for x in (lam, L, H, D, match(a))))
    return records


def bin_cost(L):
    return 2 * log(1 + L) + exp(-1)


def ranks(f, r):
    """Unnormalised top-r weights after a one-site computational measurement."""
    return sum(np.sort(np.linalg.eigvalsh(m @ m.conj().T))[-r:].sum()
               for m in f.reshape(2, 8, -1))


def group_data(f, r):
    d = f.shape[1]
    dims = [2] * 4 + [d]
    rho = marginal(f, [0, 1, 2, 4], dims)
    ay = marginal(f, [0, 4], dims).reshape(2, d, 2, d)
    bc = marginal(f, [1, 2], dims)
    trial = np.einsum('iyjz,kl->ikyjlz', ay, bc).reshape(8 * d, 8 * d)
    z = trace_norm(rho - trial) / 2
    H = entropy_matrix(f.conj().T @ f)
    a, c, ac, abc = (pure_entropy(f, ids, dims)
                     for ids in ([0], [2], [0, 2], [0, 1, 2]))
    return H, z, abc - a, a + c - ac, ranks(f, r)


def bins_and_posteriors():
    nb = trials = 0
    for lam, s, r in product((0.12, 0.35, 0.56, 0.8), (4, 6), (1, 2, 5)):
        q, u, L = thermal(4, s, lam)
        mask = q > 1e-25
        q, u = q[mask], u[:, mask]
        q /= q.sum()
        f = u * np.sqrt(q)
        H, z, D, B, V = group_data(f, r)
        lower(H, 2 * D + B)
        p = np.sum(np.abs(f.reshape(2, 2, 2, 2, -1)) ** 2, axis=(1, 3, 4))
        cap = np.log(np.max(p / np.outer(p.sum(axis=1), p.sum(axis=0))))
        lower(V, .5 + (exp(cap) * r ** 2 * q.max()) ** (1/3))
        idx = np.floor(-np.log(q)).astype(int)
        zbar = W = Vbar = 0.
        for j in sorted(set(idx)):
            chosen = idx == j
            p = q[chosen].sum()
            l = -log(p)
            t = f[:, chosen] / sqrt(p)
            H1, z1, D1, B1, V1 = group_data(t, r)
            lower(j - l, H1)
            lower(H1, log(chosen.sum()))
            lower(log(chosen.sum()), j + 1 - l)
            # Directly test the conditional group inequality with the actual B1.
            lower(H1 - B1, 2 * D1)
            lower(2 * D1, 2 * z1 * log(chosen.sum()) + 2 * log(2))
            lower((1 - 2 * z1) * (j + 1), B1 + 1 + 2 * log(2) + l)
            W += L * p * l / (j + 1)
            zbar += p * z1
            Vbar += p * V1
            nb += 1
        lower(zbar, z)
        lower(W, bin_cost(L))
        lower(V, Vbar)
        trials += 1

    # Distributions with very long log-probability tails.  Values are specified
    # by the group masses and index, with no array of exponentially many roots.
    for L, m in product((1., 23., 1e3, 1e6, 1e12), (5, 10, 20, 100)):
        p = np.ones(m) / m
        v = L + 2 + np.arange(m, dtype=float) ** 8
        lower(L * np.dot(p / v, -np.log(p)), bin_cost(L))
    return trials, nb


def logmat(a):
    vals, U = np.linalg.eigh(herm(a))
    assert vals.min() > 0
    return (U * np.log(vals)) @ U.conj().T


def adjoint(a):
    return a.conj().T


def coverage():
    rng = np.random.default_rng(1009)

    def random_hermitian(m):
        return herm(rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m)))

    def abs_matrix(a):
        w, u = np.linalg.eigh(a)
        return (u * abs(w)) @ adjoint(u)

    def state(m):
        x = random_hermitian(m)
        a = x @ x + .01 * np.eye(m)
        return a / np.trace(a).real

    def matrix_cap(rho, sigma):
        w, U = np.linalg.eigh(sigma)
        inv = (U / np.sqrt(w)) @ adjoint(U)
        return np.linalg.eigvalsh(herm(inv @ rho @ inv))[-1]

    count = 0
    for m, k in product((2, 3, 4), range(36)):
        sigma = [state(2), state(m)]
        p0 = np.kron(*sigma)
        rho = state(2 * m)
        # Auerbach basis is the two diagonal matrix units on side one.
        y, z = random_hermitian(m), random_hermitian(m)
        F = np.kron(np.diag([1., 0.]), y) + np.kron(np.diag([0., 1.]), z)
        F *= .9 / trace_norm(F)
        D = abs_matrix(F).reshape(2, m, 2, m).trace(axis1=0, axis2=2)
        p1 = D / np.trace(D).real
        pi1 = np.kron(np.eye(2) / 2, p1)
        a = max(1., 2 * trace_norm(F))
        lower(matrix_cap(F, pi1), a)
        Q = np.kron((sigma[0] + np.eye(2) / 2) / 2, (sigma[1] + p1) / 2)
        d = log(matrix_cap(rho, p0))
        residual = rho - F
        extra = (residual + abs_matrix(residual)) / 2
        eps = positive_trace(residual)
        lower(np.linalg.eigvalsh(rho - a * 4 * Q - extra)[-1], 0)
        relative = np.trace(rho @ (logmat(rho) - logmat(Q))).real
        s1 = rho.reshape(2, m, 2, m).trace(axis1=1, axis2=3)
        s2 = rho.reshape(2, m, 2, m).trace(axis1=0, axis2=2)
        im = entropy_matrix(s1) + entropy_matrix(s2) - entropy_matrix(rho)
        lower(im, relative)
        delta_log = np.trace(rho @ (logmat(Q + extra / (4 * a)) - logmat(Q))).real
        lower(relative, log(4 * a) + delta_log)
        lower(delta_log, eps * (1 + max(0., d - log(a))))
        for u in (.001, .025, .2):
            v, V = np.linalg.eigh(Q + u * extra)
            # Frechet derivative of log, in the eigenbasis of Q+u*extra.
            diff = v.reshape(-1, 1) - v
            np.fill_diagonal(diff, 1)
            div = (np.log(v).reshape(-1, 1) - np.log(v)) / diff
            np.fill_diagonal(div, 1 / v)
            deriv = V @ (div * (adjoint(V) @ extra @ V)) @ adjoint(V)
            lower(0, np.linalg.eigvalsh(herm(deriv))[0])
            near(np.trace((Q + u * extra) @ deriv).real, eps)
            lower(np.trace(rho @ deriv).real, min(4 * exp(d), 1 / u) * eps)
        count += 1
    # Positive parts are not monotone in the suggested direction.
    rho = np.diag([1., 0.])
    F = np.ones((2, 2)) / 2
    delta = (rho - F + abs_matrix(rho - F)) / 2
    assert np.linalg.eigvalsh(rho - delta)[0] < -.1
    return count


def erasure():
    """Two equally likely sides carry one unknown d-level state."""
    for d in range(1, 7):
        v = np.zeros((d + 1, d + 1, 2 * d))
        for i in range(d):
            v[i + 1, 0, i] = v[0, i + 1, d + i] = 1 / sqrt(2 * d)
        rho = marginal(v, [0, 2], [d + 1, d + 1, 2 * d])
        F = np.zeros_like(rho)
        F[d:2 * d, d:2 * d] = np.eye(d) / d
        near(trace_norm(F), 1.)
        near(positive_trace(rho - F), .5)
        near(np.linalg.matrix_rank(F.reshape(d + 1, 2 * d, d + 1, 2 * d)
                                  .transpose(0, 2, 1, 3).reshape((d + 1)**2, -1)), 1)
        near(entropy_matrix(rho), entropy_matrix(marginal(v, [1], v.shape)))
    return Fraction(1, 2)


def sharp_exponent():
    # Bare diagonal probabilities suffice, including d too large to materialize.
    for k in range(1, 31):
        d = 2**k
        K = 16 * d**2
        m = (K - d) // 2
        assert K == 2 * m + d
        assert Fraction(9, 16 * m) >= Fraction(1, K)
        assert Fraction(1, 16 * d * d) == Fraction(1, K)
        eps = Fraction(m, K)
        assert K * (Fraction(1, 2) - eps) ** 2 == Fraction(1, 64)
    return 30


def same_half():
    """Check the binary test, positive square root and inverse-weighted readout."""
    rng = np.random.default_rng(10061)

    def gaussian(d, k):
        return rng.normal(size=(d, k)) + 1j * rng.normal(size=(d, k))

    def unitary(d):
        return np.linalg.qr(gaussian(d, d))[0]

    def spec_power(a, x):
        lam, V = np.linalg.eigh(herm(a))
        return (V * lam**x) @ adjoint(V)

    count = tests = 0
    for d, trial in product((2, 3, 4, 5), range(16)):
        D = d**2
        perm = np.arange(D).reshape(d, d).T.reshape(-1)
        base = gaussian(D, trial % D + 1)
        un = base @ adjoint(base)
        C = un + un[np.ix_(perm, perm)]
        C /= np.linalg.norm(C)
        K = 1 / np.linalg.eigvalsh(C)[-1] ** 2
        warm = np.trace(C).real ** 2
        lower(K, warm)
        nu = marginal(C, [0, 2], [d] * 4)
        # Inverse-free contraction and its independent realignment formula.
        R = C.reshape([d] * 4).trace(axis1=0, axis2=2)
        G = (np.kron(np.eye(d), R) @ C).reshape([d] * 4).trace(axis1=1, axis2=3)
        near(np.linalg.norm(G - (nu @ np.eye(d).reshape(-1)).reshape(d, d)), 0.)
        roots = np.sqrt(np.maximum(0., np.linalg.eigvalsh(herm(G)))).sum()
        lower(np.trace(C).real, roots)
        trace_root_C = np.sqrt(np.maximum(0., np.linalg.eigvalsh(C))).sum()
        lower(roots, trace_root_C * sqrt(np.trace(C).real))
        U = unitary(d)
        sigma = np.exp(-np.arange(d) * log(2) * .84)
        if trial % 3 == 0:
            sigma[-1] = 0
        sigma /= sigma.sum()
        tau = np.exp(-rng.random(D) * 4)
        tau /= tau.sum()
        vec = (adjoint(np.kron(U, U)) @ C).reshape(d, d, D)
        true = marginal(vec, [0, 2], [d, d, D])
        a = .2 + .25 * trial
        F = a * np.kron(np.diag(sigma), np.diag(tau))
        err = positive_trace(true - F)
        blocks = np.full(d, 10000, dtype=int)
        nz = sigma > 0
        blocks[nz] = np.floor(-np.log2(sigma[nz])).astype(int)
        for r in (.35, 1., sqrt(K / (4 * a)), 2., 5.):
            J = tau <= r / K
            proj = np.zeros_like(true)
            for group in set(blocks):
                ii = np.flatnonzero(blocks == group)
                jj = np.flatnonzero(blocks <= group)
                zz = np.flatnonzero(J)
                if not len(zz):
                    continue
                coords = np.asarray([i * D + z for i in ii for z in zz])
                cols = vec[np.ix_(ii, jj, zz)].transpose(0, 2, 1).reshape(len(coords), len(jj))
                V, vals, _ = np.linalg.svd(cols, full_matrices=False)
                V = V[:, vals > 1e-11]
                piece = np.eye(len(coords)) if group == 10000 else V @ adjoint(V)
                proj[np.ix_(coords, coords)] = piece
            good = np.trace(proj @ true).real
            bill = np.trace(proj @ F).real
            lower(.5 - 1 / r, good)
            lower(bill, 4 * a * r / K)
            lower(good - bill, err)
            tests += 1
        # Full and compressed temporal half-region tests.
        for rank in range(1, d + 1):
            X = U[:, :rank]
            weights = np.exp(rng.normal(size=rank))
            B = (X * weights) @ adjoint(X)
            J = X @ adjoint(X)
            v = B.reshape(-1)
            Gamma = (v.conj() @ nu @ v).real * np.sum(weights ** -2)
            p = np.trace(np.kron(J, np.eye(d)) @ C @ C).real
            q = np.trace(np.kron(J, np.eye(d)) @ C).real / np.trace(C).real
            lower(K * max(2 * p - 1, 0) ** 2, Gamma)
            lower(warm * max(2 * q - 1, 0) ** 2, Gamma)
            partial = (np.kron(B, np.eye(d)) @ C).reshape([d] * 4).trace(axis1=0, axis2=2)
            near((v.conj() @ nu @ v).real, np.linalg.norm(partial) ** 2)
            projected = (np.kron(adjoint(X), np.eye(d)) @ C
                         @ np.kron(X, np.eye(d))).reshape(rank, d, rank, d)
            mats = [projected[j, :, j, :] for j in range(rank)]
            gram = np.asarray([[np.trace(M @ N).real for N in mats] for M in mats])
            near(Gamma, (weights @ gram @ weights) * np.sum(weights ** -2))
            lower(-1e-10, gram.min())
            row_cap = np.sqrt(np.maximum(0., gram.sum(axis=1))).sum() ** 2
            lower(K * max(0., 2 * p - 1) ** 2, row_cap)
            lower(warm * max(0., 2 * q - 1) ** 2, row_cap)
            count += 1
        W = unitary(d)
        first = (U * sigma) @ adjoint(U)
        second = (W * (tau[:d] / tau[:d].sum())) @ adjoint(W)
        theta = (first + second) / 2
        B = spec_power(theta, -.5)
        v = B.reshape(-1)
        ref = np.kron(first, second.conj())
        cost = (v.conj() @ nu @ v).real
        lower(warm, cost)
        lower((v.conj() @ ref @ v).real, 1.)
        if nz.all():
            inv = spec_power(ref, -.5)
            lower(cost, np.linalg.eigvalsh(herm(inv @ nu @ inv))[-1])
    return tests, count


def modes(n, s, massive):
    """Cubic real-frequency sum, with signed-momentum multiplicities."""
    p = np.arange(n // 2 + 1)
    energies = 4 * np.sin(np.pi * p / n) ** 2
    mult = np.full(len(p), 2.)
    mult[0] = mult[-1] = 1
    b = n / s
    eig = energies[:, None] + energies[None, :]
    weight = mult[:, None] * mult[None, :]
    L = H = 0.
    for j in range(len(p)):
        u = 2 * s * np.arcsinh(.5 * np.sqrt(eig + energies[j] + massive / n**2))
        if not massive and j == 0:
            u[0, 0] = np.inf
        phi = -np.log(-np.expm1(-u))
        hu = np.zeros_like(u)
        keep = u < 100
        hu[keep] = u[keep] / np.expm1(u[keep])
        L += mult[j] * (weight * phi).sum()
        H += mult[j] * (weight * (phi + hu)).sum()
    return 6 * L / b**3, 6 * H / b**3


def massless():
    rows = []
    for n, s in ((24, 4), (64, 6), (144, 10), (256, 14), (448, 22)):
        rows.append((n, s, *modes(n, s, False), *modes(n, s, True)))
    for index in (2, 4):
        target = pi**2 / 15
        assert abs(rows[-1][index] - target) < .02
        assert abs(rows[-1][index + 1] - 4 * target) < .07
    # For one SO(3) vector the degree-k singlet multiplicity is 1 for k even
    # and 0 otherwise.  Integrate the exact angular characters by a long
    # discrete circle, testing the factor (1 - cos theta) of Haar measure.
    angles = (2 * np.pi / 256) * np.arange(256)
    c = np.cos(angles)
    for q in (.05, .25, .5, .75):
        P = (1 - q)**2 / (1 - 2 * q * c + q*q)
        near(np.mean((1 - c) * P), (1 - q)**3 / (1 - q*q))
        # Two vectors generate three invariant scalar products of degree two.
        near(np.mean((1 - c) * P**2), (1 - q)**6 / (1 - q*q)**3)
    return rows


def main():
    print("Cyclic masks, large sparse masks, greedy translates:", geometry())
    print("Z2 two-spectator control (lambda, log K, H, D, M):")
    for row in strips():
        print(" ", row)
    print("Recovery and posterior examples, spectral bins:", bins_and_posteriors())
    print("Complex signed covers, three log derivatives each:", coverage())
    print("Exact rank-one erasure deficit:", erasure())
    print("Sharp exponent examples:", sharp_exponent())
    print("Half-sheet binary and same-half tests:", same_half())
    print("n, s, scaled six-mode log K, H for nonzero and regulated spectra:")
    for row in massless():
        print(" ", *[round(x, 8) for x in row])
    print("All finite checks passed. No production-scale gap test was run.")


if __name__ == "__main__":
    main()
