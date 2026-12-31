"""Independent finite checks for the audit and Conjugate.md.

Run from this directory with python3 -IB compare.py.
Only NumPy and the Python standard library are used. No Wilson simulation.
"""
from math import comb, e, log1p, pi, sqrt
from pathlib import Path
import re

import numpy as np


def close(x, y, tol=4e-11):
    err = float(np.max(np.abs(x - y)))
    assert err < tol, err
    return err


def geometry(n, a, b, k):
    """Projection to the loop plane suffices for cross-tube exclusion."""
    L = n // 32
    moving, transverse, anchor = {}, set(), set()
    for axis, length, sep in ((0, b, a), (1, a, b)):
        def edge(t, u, direction):
            return (t, u, direction) if axis == 0 else (u, t, direction)
        for side in (0, sep):
            for t in range(k, length - k):
                for u in range(side - L, side + L + 1):
                    point = edge(t, u, axis)
                    if point in moving:
                        return False
                    moving[point] = (axis, side, t)
                for endpoint in (t, t + 1):
                    for u in range(side - L - 1, side + L + 1):
                        transverse.add(edge(endpoint, u, 1 - axis))
                for u in (side - L - 1, side + L + 1):
                    anchor.add(edge(t, u, axis))
    faces = {}
    for (x, w, axis), label in moving.items():
        for origin in ((x, w), (x - axis, w - 1 + axis)):
            if faces.setdefault(origin, label) != label:
                return False
    # Changing this retained corner link never touches an active plaquette.
    return (not (set(moving) & (anchor | transverse))
            and (0, 0) not in faces and (0, -1) not in faces)


def check_geometry():
    count = 0
    for n in (33, 65, 97, 129):
        L = n // 32
        for a, b in ((n + 1, n + 1), (n + 1, 2*n + 3), (2*n, 2*n)):
            assert geometry(n, a, b, 2*L + 4)
            assert not geometry(n, a, b, L)
            count += 1
    print("geometry valid cases and failed short margins", count)


def heat(c, time):
    """Heat density on S^3 in the variable c = cos(theta)."""
    # U_j(c) is the degree j character. Positive times used below exceed 0.25.
    u0, u1 = np.ones_like(c), 2*c
    out = u0.copy()
    for j in range(1, 38):
        out += (j + 1) * np.exp(-j*(j+2)*time/2) * u1
        u0, u1 = u1, 2*c*u1 - u0
    assert np.min(out) > 0
    return out


def haar_rule(nt, nz):
    """Chebyshev U radial rule, Gauss-Legendre for the polar cosine."""
    theta = pi*np.arange(1, nt + 1)/(nt + 1)
    z, wz = np.polynomial.legendre.leggauss(nz)
    return theta[:, None], z[None, :], np.sin(theta[:, None])**2 * wz[None, :] / (nt + 1)


def as_su2(q):
    a, b, c, d = np.moveaxis(q, -1, 0)
    return np.stack((a + 1j*b, c + 1j*d, -c + 1j*d, a - 1j*b), axis=-1).reshape(-1, 2, 2)


def sym_power(U, j):
    """Group action on normalized homogeneous symmetric tensors."""
    dims = j + 1
    rep = np.zeros((len(U), dims, dims), complex)
    for col in range(dims):
        for i in range(j - col + 1):
            for k in range(col + 1):
                row = i + k
                coeff = sqrt(comb(j, col)/comb(j, row))*comb(j - col, i)*comb(col, k)
                rep[:, row, col] += (coeff*U[:, 0, 0]**(j-col-i)*U[:, 1, 0]**i
                                      *U[:, 0, 1]**(col-k)*U[:, 1, 1]**k)
    return rep


def conjugation_average(j, time):
    theta, z, weight = haar_rule(30, 6)
    phi = np.arange(12)[None, None, :]*pi/6
    c, z, phi = np.broadcast_arrays(np.cos(theta)[..., None], z[..., None], phi)
    r = np.sqrt(1 - c*c)
    rp = r * np.sqrt(1 - z*z)
    U = as_su2(np.stack((c, r*z, rp*np.cos(phi), rp*np.sin(phi)), axis=-1))
    weight = (weight[..., None] * heat(c, time)/12).reshape(-1)
    close(weight.sum(), 1.)
    rep = sym_power(U, j)
    d = j + 1
    return np.einsum('u,uik,ujl->ijkl', weight, rep, rep.conj()).reshape(d*d, d*d)


def check_conjugations():
    rng = np.random.default_rng(183288)
    raw = rng.normal(size=(24, 4))
    fundamental = as_su2(raw/np.linalg.norm(raw, axis=1, keepdims=True))
    for j in (1, 2, 3, 4):
        d = j+1
        steps = np.arange(1, d)
        raising = np.diag(np.sqrt(steps*(j + 1 - steps)), 1)
        gen = [1j*np.diag(j - 2*np.arange(d)), raising - raising.T, 1j*(raising + raising.T)]
        adj = [np.kron(x, np.eye(d)) - np.kron(np.eye(d), x.T) for x in gen]
        eig, basis = np.linalg.eigh(sum(x @ x for x in adj))
        time = 0.37
        direct = conjugation_average(j, time)
        op = (basis*np.exp(time*eig/2)) @ basis.conj().T
        diff = close(direct, op)
        X, Y = np.split(sym_power(fundamental, j), 2)
        close(X.conj().transpose(0, 2, 1) @ X, np.eye(d))
        # Keep track separately of direct group conjugation and ordered K U.
        vec = wrong = np.eye(d).reshape(-1)
        mat = np.eye(d)
        for i, (x, y) in enumerate(zip(X[::-1], Y[::-1]), 1):
            unitary = np.kron(x, y.conj())
            vec = op @ unitary @ vec
            wrong = unitary @ op @ wrong
            mat = (direct @ (x @ mat @ y.conj().T).reshape(-1)).reshape(d, d)
            close(vec, mat.reshape(-1))
            if i == 1:
                wrong_order_error = np.linalg.norm(wrong - vec)
                assert wrong_order_error > 0.03
        print("heat conjugation j", j, "max error", "%.2e" % diff,
              "wrong order at step one", "%.5f" % wrong_order_error)


def check_damping():
    sizes = 0
    for n in (33, 99, 309, 1023):
        b = n**12
        for beta in (b/12, b, b**3):
            for j in (1, max(1, int(sqrt(beta/b))), int(sqrt(beta)/2), int(sqrt(beta))):
                lam = j*(j+2)
                log_rho = -0.5*log1p(lam/(6*beta))
                assert -lam/(12*beta) <= log_rho + 1e-15*abs(log_rho)
                assert (b//2 - 1) * log_rho <= -j*j*b/(72*beta)
                sizes += 1
    print("contraction exponent cases", sizes)


def check_entropy():
    theta, z, w = haar_rule(70, 50)
    close(w.sum(), 1.)
    g = 0.253  # a convenient numerical upper bound for the time choices here
    C = max((e**3 - 1)*(5+12*g)+4, 3+24*g)
    B = sqrt(pi**3/16 * sum(comb(4, d)*np.prod(np.arange(1, 2*d+2, 2))*(4*g)**d
                              for d in range(5)))
    def integral(f):
        return np.sum(w*f)
    def triangular(p, k):
        return (p - k)**2/(p + k)
    def bound_entropy(p, k):
        lr = np.log(p/k)
        positive = (p - k)*lr
        assert np.min((2 + abs(lr))*triangular(p, k) - positive) >= -1e-14
    count = 0
    for s, time in ((0.63, 0.39), (1., .6), (1.35, .94)):
        v = 1 + (2 - 2*np.cos(theta))/s**2
        def shift(a):
            c = np.cos(a)*np.cos(theta) + np.sin(a)*np.sin(theta)*z
            return heat(c, time)
        k = shift(0)
        close(integral(k), 1.)
        assert integral(v*np.sqrt(k*s**3))/s**3 <= B
        for angle in (.015, .28, .92, 1.7, 2.4):
            delta = angle/s
            km = shift(angle)
            close(integral(km), 1.)
            if delta <= 1:
                assert np.max(np.log(km*km/(k*shift(2*angle)))) <= angle**2/time + 1e-8
            gamma = .24 * delta**2
            q = .76*k + .18*km + .06*shift(-angle)
            assert integral(v*triangular(q, k)) <= C*gamma
            for mix in (0., 1e-5, .19, .75):
                p = (1-mix)*q + mix*shift(-1.36)
                alpha = s**3 * np.max(abs(p-q))
                J = integral(v*(p-k))
                assert integral(v*triangular(p, k)) <= 37*C*gamma + 3*abs(J) + 12*B*sqrt(alpha)
                bound_entropy(p, k)
                count += 1
    print("entropy and weighted triangular discrimination cases", count)


def check_links():
    for source in Path(__file__).parent.glob("*.md"):
        for ref in re.findall(r'\]\(([^)]+\.md)\)', source.read_text()):
            if ref.startswith(("https://", "http://")):
                continue
            assert (source.parent/ref).is_file(), ref


if __name__ == "__main__":
    assert __debug__
    check_geometry()
    check_conjugations()
    check_damping()
    check_entropy()
    check_links()
