"""Finite checks for Lowest.md. The horizontal and vertical examples are independent."""
from fractions import Fraction
from itertools import product
from math import cos, exp, pi

import numpy as np


def close(left, right, tol=3e-12):
    error = float(np.max(np.abs(left - right)))
    assert error < tol, (left, right, error)


def gap_coefficients():
    """XLM6 from the indicator on grid cells, including wrapping intervals."""
    count = 0
    for mask in range(256):
        points = [r / 2 for r in range(8) if mask & (1 << r)]
        ends = points[1:] + [points[0] + 4] if points else []
        for h, n in product((0.5, 1., 1.5), (-7, -3, -1, 1, 2, 5)):
            w = pi * n / 2

            def cell(a, b):
                return (np.exp(-1j*w*a) - np.exp(-1j*w*b)) / (4j*w)

            direct = sum(cell(r/2, (r+1)/2) for r in range(8)
                         if any((x - (r+0.5)/2) % 4 < h for x in points))
            via_gaps = -sum(cell(a, b-h) for a, b in zip(points, ends) if b-a > h)
            close(direct, via_gaps)
            count += 1
    print("XLM6 signed gap integrals", count)


def horizontal():
    """XLM12,13,17,18. Use two different lowest ideals and unequal signed weights."""
    # The first two blocks lie below the lowest affected energy.
    blocks = [(0., [0], [0]), (.125, [0, .5], [0, 1]),
              (1., [0, .75, .625, 1.125, 1.5], [0, 1, -1, 2, -2]),
              (1., [0, .5, 1.125, 1.25, .875], [0, 1, -1, 2, -2]),
              (1.375, [0, .5, .625], [0, 1, -1])]
    energy = np.array([a+x for a, gaps, _ in blocks for x in gaps])
    p = np.array([k for _, _, pp in blocks for k in pp])
    size = len(p)
    P = np.eye(size)
    P[0, 0] = 0.
    Q = np.zeros_like(P, dtype=complex)
    rng = np.random.default_rng(273)
    first = 0
    for j, (_, gaps, _) in enumerate(blocks):
        ids = slice(first, first+len(gaps))
        if j >= 2:
            v = rng.standard_normal(len(gaps)) + 1j*rng.standard_normal(len(gaps))
            Q[ids, ids] = np.outer(v, v.conj()) / np.vdot(v, v)
        first += len(gaps)
    L = P-Q
    close(Q@Q, Q)
    close(L@L, L)
    affected = energy >= 1.
    head = energy == 1.
    a = 1.
    delta = np.min(energy[energy > a])-a
    coeff = np.abs(Q)**2
    dp = p[None, :] - p[:, None]
    grid = np.arange(17)*4/17
    modes = np.arange(-4, 5)
    transform = np.exp(-.5j*pi*np.outer(modes, grid)) / len(grid)

    def traces(M, U, V):
        # The second operator is X_t M X_t^*, with t on the physical circle.
        B, C = np.diag(np.exp(-U*energy)), np.diag(np.exp(-V*energy))
        out = []
        for t in grid:
            X = np.diag(np.exp(.5j*pi*p*t))
            out.append(np.trace(M @ B @ X @ M @ X.conj().T @ C))
        return np.array(out)

    for U, V in ((.25, 1.5), (.5, 3.), (2., .125)):
        table = coeff * np.exp(-U*energy[None, :]-V*energy[:, None])
        fourier = transform @ traces(Q, U, V)
        close(fourier, np.array([table[dp == n].sum() for n in modes]))
        close((transform @ traces(L, U, V))[modes != 0], fourier[modes != 0])
        assert abs(fourier[3]-fourier[5]) > 1e-7  # Catch a reversed sign.

    beta = 6.
    for n in (-2, -1, 1, 2):
        mask = (dp == n) & (coeff > 0.)
        hits = mask & head[:, None]
        en = energy[hits.any(axis=0)].min()
        assert beta*delta > en-a
        weight = energy[None, :] + beta*energy[:, None]
        lam = beta*a + en
        target = hits & (energy[None, :] == en)
        assert np.array_equal(mask & (weight == lam), target)
        remain = mask & ~target
        gap = np.min(weight[remain]-lam)
        assert gap > 0.
        c = coeff[target].sum()
        upper = np.sum(coeff[remain]*np.exp(lam-weight[remain]))
        for m in (1, 2, 4, 8):
            actual = (transform @ traces(Q, m, beta*m))[n+4] * exp(m*lam)
            reference = np.sum(coeff[mask]*np.exp(m*(lam-weight[mask])))
            close(actual, reference, 1e-10)
            assert -1e-14 <= reference-c <= upper*exp(-(m-1)*gap)+1e-14

    bound = np.exp(a-energy[affected]).sum()
    for s in (.25, 1., 2.5):
        head_weights = np.exp(-s*(energy-a))*coeff[head].sum(axis=0)
        expected = np.exp(.5j*pi*np.outer(grid, p)) @ head_weights
        for V in (1., 4., 16., 48.):
            actual = exp(a*(s+V))*traces(Q, s, V)
            close(actual, np.exp(.5j*pi*np.outer(grid, dp.ravel())) @ (
                coeff*np.exp(-s*(energy[None, :]-a)-V*(energy[:, None]-a))).ravel())
            err = np.sum(np.exp(-V*(energy[energy > a]-a)))
            assert np.max(np.abs(actual-expected)) < err+2e-12
            assert np.max(np.abs(actual)) <= bound+2e-12
        # I-L leaves the lowest, excluded block and spoils the uniform bound.
        wrong = exp(a*(s+16))*traces(np.eye(size)-L, s, 16)
        assert abs(wrong[0]) > 1e5*bound
    print("XLM12,13,17,18 Fourier tables 3, leading terms 16, one-sided limits 12")


def vertical():
    """XLM10,11,16,17 on finite compressed generators, with variable horizontal period."""
    count = phases = 0
    for d, T, ratio in product((6, 8), (2., 7.), (1/7, 2/3)):
        energy = np.linspace(.02, 2., d)**1.5
        K = np.exp(-4*energy).sum()
        U = T*ratio
        y = np.exp(2j*pi*np.arange(d)*U/T)
        Y = np.diag(y)
        P = np.eye(d)
        P[-1, -1] = 0.
        # The original basis and restrictions have a common first vector.
        # Each other paired coordinate rotates to a different line.
        basis = np.eye(d, dtype=complex)
        W = np.column_stack([basis[:, 0]] +
                            [(basis[:, i]+1j*basis[:, i+1])/np.sqrt(2)
                             for i in range(1, d-1, 2)])
        lam, Z = np.linalg.eigh(W.conj().T @ np.diag(energy) @ W)
        W = W @ Z

        def B(v):
            return np.diag(np.exp(-v*energy))

        def S(v):
            return (W*np.exp(-v*lam)) @ W.conj().T

        def moved(v):
            return Y @ S(v) @ Y.conj().T

        def both(v):
            return np.diag([np.exp(-v*energy[0])] + [0.]*(d-1))

        for h, v in product((.01+.1j, .375-.6j, 1.125+.55j, 1.99-.4j),
                            (.003, .25, .5, .96, .999)):
            t, x = v*h, h+v*(4-2*h)
            triples = ((S(t), both(h-t), moved(t), B(4-h-t)),
                       (S(h), B(x-h), moved(h), B(4-h-x)),
                       (moved(t), both(h-t), S(t), B(4-h-t)))
            for lengths, pieces in zip(((t, h-t, t, 4-h-t), (h, x-h, h, 4-h-x),
                                        (t, h-t, t, 4-h-t)), triples):
                close(sum(lengths), 4.)
                for length, piece in zip(lengths, pieces):
                    assert length.real > 0
                    power = 4/length.real
                    values = np.linalg.svd(piece, compute_uv=False)
                    assert sum(values**power) <= K+2e-8
                assert abs(np.trace(np.linalg.multi_dot(pieces))) <= K+1e-12
                count += 1
        for h, u, imag in product((.125, .875, 1.75), (.15, .5, .85), (-3., 0., .75)):
            z = h+u*(4-2*h)+1j*imag
            D = P @ B(h)-S(h)
            close(D, D.conj().T)
            real_upper = np.trace(D @ B(z.real-h) @ D @ B(4-h-z.real))
            trace = np.trace(D @ B(z-h) @ Y @ D @ Y.conj().T @ B(4-h-z))
            table = np.abs(D)**2*np.exp(-(z-h)*energy[None, :] -
                                         (4-h-z)*energy[:, None])
            close(trace, np.sum(table*y[None, :]*y.conj()[:, None]))
            close(np.sum(np.abs(table)), real_upper)
            assert abs(trace) <= real_upper.real+1e-13
            expanded = np.trace(P @ B(4))-2*np.trace(S(h) @ B(4-h))
            expanded += np.trace(S(h) @ B(z-h) @ moved(h) @ B(4-h-z))
            close(trace, expanded)
            phases += 1
    print("XLM10,11 complex heat products", count, "XLM16,17 phase bounds", phases)


def short_arcs():
    """XLM14,21,23,24. Exact barrier boundary values and independent Fourier tests."""
    grid = [Fraction(j, 32) for j in range(-32, 33)]
    for x in grid:
        barrier = lambda u, v: 2*v+u*u-v*v
        assert barrier(x, 0) >= 0 and barrier(x, 1) >= 1
        assert barrier(1, abs(x)) >= 1 and barrier(-1, abs(x)) >= 1
    for k, tau, s in product((1, 3), (.25, .5), (1., 4.)):
        w = pi*k/2
        z = -1j*tau*s
        close(np.exp(1j*w*z-s*w/8), np.exp(s*w*(tau-1/8)))
    for R, size in product((2, 3, 7), (9, 16, 31)):
        Q = 8*R
        k = np.arange(size)-size//2
        m = k*Q+(k*k+3*k+1) % R
        u = 4*np.arange(size)/size-2
        A = np.exp(.5j*pi*np.outer(u, k))/np.sqrt(size)
        C = np.exp(.5j*pi*np.outer(u, m/Q))/np.sqrt(size)
        close(A.conj().T @ A, np.eye(size))
        assert np.linalg.norm(C-A, 2) <= exp(pi*R/Q)-1 < 1.
        extra = np.exp(.5j*pi*R*u/Q)
        close(C @ np.linalg.solve(C, extra), extra)
    count = 0
    for q in range(1, 10):
        for r in range(q):
            n = np.arange(-25, 26)
            j = np.arange(q)
            keep = np.mean(np.exp(2j*pi*np.outer(n-r, j)/q), axis=1)
            close(keep, ((n-r) % q == 0).astype(float))
            l = q+r
            tail = [q*2**i+r for i in range(4, 20)]
            assert sum(2/m for m in tail) < 4/q
            assert np.prod([cos(pi*l/(2*m)) for m in tail]) > 0
            for m in tail:
                close(cos(pi*m/(2*abs(m))), 0.)
            count += 1
    print("XLM14 boundary points 65, XLM21 signed shifts 8, XLM23 grids 9, XLM24 classes", count)


def split_only():
    """XLM27. J erases a lower, wholly failing block and couples two zero modes."""
    E = np.array([0., .125, 1., 1.5, 1.75, 2., 2.25])
    p = np.array([0, 1, 0, 0, 1, -1, 2])
    mark = np.array([0, 0, 3, 4, 0, 0, 0])/5
    J = np.outer(mark, mark)
    vec = np.array([0, 0, 4, -3, 2j, -1, 3j])
    Q = np.outer(vec, vec.conj())/np.vdot(vec, vec)
    Q[:2, :2] = .5
    L = np.eye(len(E))-Q
    close(Q@Q, Q)
    close(J@J, J)
    close(Q@J, 0.)
    assert np.linalg.norm(J@np.diag(E)-np.diag(E)@J) > .1
    triples = Q[:, :, None]*Q[None, :, :]*J.T[:, None, :]
    assert np.min(triples.real) < 0
    nkl = np.broadcast_to(p[None, :, None]-p[None, None, :], triples.shape)
    t = 4*np.arange(13)/13
    X = np.exp(.5j*pi*np.outer(t, p))

    def trace(M, U, V):
        B, C = np.diag(np.exp(-U*E)), np.diag(np.exp(-V*E))
        return np.array([np.trace(M @ B @ (x[:, None]*M*x.conj()[None, :]) @ C @ J @ C)
                         for x in X])

    for U, V in ((.25, 1.), (1., .125)):
        weight = U*E[None, :, None]+V*(E[:, None, None]+E[None, None, :])
        direct = trace(Q, U, V)
        close(direct, np.exp(.5j*pi*np.outer(t, nkl.ravel())) @
              (triples*np.exp(-weight)).ravel())
        diff = trace(L, U, V)-direct
        close(diff, diff[0])
    a, beta = 1., 4.
    scale = E[None, :, None]+beta*(E[:, None, None]+E[None, None, :])
    for k in (4, 5, 6):
        n = p[k]
        lam = E[k]+2*beta*a
        keep = (nkl == n) & (np.abs(triples) > 0)
        leading = keep & (scale == lam)
        target = J[2, 2]*abs(Q[2, k])**2
        close(triples[leading].sum(), target)
        rem = keep & ~leading
        gap = np.min(scale[rem]-lam)
        assert gap > 0
        upper = np.sum(np.abs(triples[rem])*np.exp(lam-scale[rem]))
        for m in (1, 2, 4):
            c = np.mean(trace(Q, m, beta*m)*np.exp(-.5j*pi*n*t))*exp(m*lam)
            assert abs(c-target) <= upper*exp(-gap*(m-1))+1e-12
            assert c.real < target  # A signed correction, even at fixed frequency.
    for s in (.25, 1.5):
        expected = J[2, 2]*X @ (np.abs(Q[2, :])**2*np.exp(-s*(E-a)))
        for V in (2., 8., 20.):
            actual = exp(a*(s+2*V))*trace(Q, s, V)
            assert np.max(np.abs(actual-expected)) <= 3*exp(-.5*V)+1e-13
    print("XLM27 signed triple tables 2, leading terms 9, marked limits 6")


def kernel_bound():
    """XLM28,29 using a killed heat kernel on a path."""
    def step(H):
        energy, vec = np.linalg.eigh(H)
        return lambda v: (vec*np.exp(-v*energy)) @ vec.T

    count = 0
    for size in (4, 7, 10):
        H = 2*np.eye(size)-np.eye(size, k=1)-np.eye(size, k=-1)
        S = step(H)
        masks = [np.delete(np.eye(size), i, axis=1) for i in (0, size//2)]
        killed = [step(W.T@H@W) for W in masks]
        for h, v, imag in product((.25, 1., 1.625), (.125, .5, .75), (-2., 0., 3.)):
            D = [S(h)-W@G(h)@W.T for W, G in zip(masks, killed)]
            left, right = v*(4-2*h), (1-v)*(4-2*h)
            upper = []
            for A in D:
                assert np.min(A) > -1e-13 and np.min(S(h)-A) > -1e-13
                same = np.trace(A @ S(left) @ A @ S(right))
                assert -1e-13 <= same <= np.trace(A @ S(4-h))+1e-13
                upper.append(same)
            mixed = np.trace(D[0] @ S(left+1j*imag) @ D[1] @ S(right-1j*imag))
            assert abs(mixed)**2 <= np.prod(upper)+2e-13
            count += 1
    print("XLM28,29 marked kernel comparisons", count)


if __name__ == "__main__":
    gap_coefficients()
    horizontal()
    vertical()
    short_arcs()
    split_only()
    kernel_bound()
