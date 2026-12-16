"""Deterministic, finite-dimensional tests for DF4-27. No production sampling."""
import itertools
import math
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.linalg import expm


def psd(a, tol=1e-10):
    assert np.max(np.abs(a - a.T)) < tol
    e = np.linalg.eigvalsh(a)
    assert e[0] > -tol, e[0]
    return e[0]


def orthogonal(q, bits, mask):
    # Haar amplitudes of all fields with fixed exterior.
    eq = (bits[:, None] ^ bits[None, :]) & ~mask == 0
    den = eq @ q
    y = np.sqrt(q / den)
    return np.outer(y, y) * eq


def ring(n, par):
    bits = np.arange(1 << n)
    x = 1 - 2 * ((bits[:, None] >> np.arange(n)[None, :]) & 1)
    q = np.exp(np.sum(x * np.roll(x, 1, axis=1), axis=1) * par / 13.
               + x.sum(axis=1) / 7.)
    q /= q.sum()
    p = q * np.exp(.7 * x.prod(axis=1) - .1 * x[:, 0] * x[:, n//2])
    p /= p.sum()
    mat = [orthogonal(q, bits, i) for i in bits]
    ident = np.eye(len(q))
    h = np.array([ident - mat[1 << i] for i in range(n)])
    assert np.linalg.norm(mat[-1] - np.outer(q**.5, q**.5)) < 1e-10
    assert np.linalg.norm(h[1] @ h[2] - h[2] @ h[1]) > .01
    for i, j in itertools.combinations(range(n), 2):
        if (i - j) % n not in (1, n-1):
            assert np.linalg.norm(h[i] @ h[j] - h[j] @ h[i]) < 1e-10
    return bits, p, q, mat, ident, h


def mask_at(x, k, n):
    return sum(1 << ((x+i) % n) for i in range(k))


def partition():
    cnt = 0
    for n, par in itertools.product((5, 6, 7), (2, 7, 16)):
        _, p, q, mat, one, h = ring(n, par)
        weights = .5 + (np.arange(n) % 3) / 3.
        a = weights[:, None, None] * h
        H = sum(a)
        for k in range(2, n-1):
            psi = np.zeros(n)
            psi[:k] = np.sin(np.arange(1, k+1)*np.pi/(k+1))
            psi /= np.linalg.norm(psi)
            coeffs = np.array([np.roll(psi, z) for z in range(n)])
            d = 1-coeffs.T @ coeffs
            assert abs(d[0, 1] - (1-math.cos(np.pi/(k+1)))) < 1e-13
            s = np.max([sum(weights[j]*d[i, j]
                            for j in ((i+1) % n, (i-1) % n))
                        for i in range(n)])
            local = np.einsum("zi,iab->zab", coeffs, a)
            cover = sum(one-mat[mask_at(i, k, n)] for i in range(n))
            for z in range(n):
                assert np.linalg.norm(mat[mask_at(z, k, n)] @ local[z]) < 1e-11
            psd(H @ H + s * H - sum(local @ local))
            psd(cover / psi.sum()**2 - np.linalg.solve(H + s*one, H))
            cnt += 1
    for k in [16, 64, 256, 1024]:
        sine = np.sin(np.arange(1, k+1) * np.pi/(k+1))
        sine /= np.linalg.norm(sine)
        assert (1-np.dot(sine[1:], sine[:-1])) < 5/(k+1)**2
        assert 1-(k-1)/k == 1/k
    print("DF4-10 weighted spectral tests", cnt, "hard and sine windows", 4)


def boundary(mask, n, i):
    return (mask & (1 << i)) == 0 and bool(
        mask & ((1 << ((i+1) % n)) | (1 << ((i-1) % n))))


def grow(seed, n, b, mat, one, h):
    ids = [s for s in range(1 << n) if s & seed == seed]
    where = {s: j for j, s in enumerate(ids)}
    P = np.array([mat[s] for s in ids])
    bd = np.array([[boundary(s, n, i) for i in range(n)] for s in ids])
    # Upper block exponential gives both the exact end law and occupation.
    m = len(ids)
    G = np.zeros((2*m, 2*m))
    G[:m, m:] = np.eye(m)
    for j, s in enumerate(ids):
        for i in np.flatnonzero(bd[j]):
            G[j, where[s | (1 << i)]] += 1.
            G[j, j] -= 1.
    pi, times = np.split(expm(b * G)[0], 2)
    assert min(pi.min(), times.min()) > -1e-12
    assert abs(pi.sum()-1) + abs(times.sum()-b) < 1e-11
    assert np.max(times @ bd) < 1+1e-12
    assert np.max(np.abs(times @ G[:m, :m] + np.eye(m)[0] - pi)) < 2e-11
    R = np.einsum("i,ijk->jk", times/b, P)
    psd(R)
    psd(one-R)
    assert np.min(R) > -1e-12
    err = 0 * one
    first = 0 * one
    # Isolate each frontier contribution as an operator on arbitrary data.
    for i in range(n):
        front = np.einsum("j,jab->ab", times * bd[:, i], P)
        Xi = h[i] @ front
        err += Xi.T @ Xi
        rest = h[i] @ (R-front/b)
        psd((0. if seed & (1 << i) else 1.) * h[i] - rest.T @ rest)
        if seed & (1 << i):
            assert np.linalg.norm(h[i] @ R) < 1e-11
        for j, s in enumerate(ids):
            if not bd[j, i]:
                continue
            more = mat[s | (1 << i)]
            assert np.linalg.norm(more @ P[j]-more) < 1e-10
            first += times[j] * (P[j]-more)
    loss = P[0]-np.einsum("i,ijk->jk", pi, P)
    assert np.linalg.norm(first - loss) < 2e-10
    psd(loss - err)
    # A non-exchangeable conditional law with nonlocal dependence breaks
    # the remote part of the inequality for single-site starts.
    return R


def growth():
    tests = cones = bad = switches = groups = 0
    for n, par in itertools.product((5, 6, 7), (2, 7)):
        bits, p, q, mat, one, h = ring(n, par)
        H = sum(h)
        I = np.minimum(3, (bits * 4) // (1 << n))
        U = np.sqrt(p[:, None]) * (I[:, None] == np.arange(4)[None, :])
        b_bad = orthogonal(p, bits, 1)
        a_bad = orthogonal(p, bits, 4)
        assert np.linalg.norm(a_bad @ b_bad-b_bad @ a_bad) > 1e-3
        bad += 1
        for b in (.15, 1., 3.):
            seed = mask_at(0, n//2, n)
            other = ((1 << n)-1) ^ seed
            R = grow(seed, n, b, mat, one, h)
            S = grow(other, n, b, mat, one, h)
            tests += 2
            psd(4*one/b**2 - R @ S @ H @ S @ R)
            cones += 1
            for T in (S @ R, expm(-b*H)):
                x = T @ U
                assert (x >= -1e-12).all()
                assert np.linalg.norm(x.sum(axis=1)) <= 1+1e-11
                c = (U*x).sum()
                theta = c/4
                avg = 0
                for j in range(1 << 4):
                    survivors = np.array([(j >> k) & 1 for k in range(4)], float)
                    v = x * survivors
                    h2 = np.sort(v, axis=1)[:, -2]
                    w = np.maximum(0., v-h2[:, None])
                    assert np.max((w > 0).sum(axis=1)) <= 1
                    erg = w.T @ H @ w
                    assert np.trace(erg) <= 2*np.trace(x.T @ H @ x)+1e-10
                    psd(2*np.diag(np.diag(erg))-erg)
                    m = int(survivors.sum())
                    avg += theta**m * (1-theta)**(4-m) * (w*U).sum()
                    switches += 1
                    if j != 15:
                        continue
                    # Killed and terminal compression of the heat process.
                    for col in w.T:
                        ind = col > 1e-8
                        if not np.any(ind):
                            continue
                        v0 = col[ind] / np.linalg.norm(col[ind])
                        sub = H[np.ix_(ind, ind)]
                        killed = expm(-sub)
                        assert (v0 @ killed @ v0) + 2e-10 >= math.exp(-v0 @ sub @ v0)
                        assert np.min(expm(-H)[np.ix_(ind, ind)]-killed) > -1e-10
                        groups += 1
                assert avg >= theta*c-theta**2-1e-10
    print("DF21-27 growth laws", tests, "two-stage bounds", cones,
          "nonlocal commutator failures", bad)
    print("DF14-20 retained subfamilies", switches, "killed comparisons", groups)


if __name__ == "__main__":
    partition()
    growth()
    print("DF157 OK")
