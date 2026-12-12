"""Finite checks on mirror interpolation, conditional information and Wilson circles.

Use python3 -B. No downloads. Not a verification of the continuum hypotheses.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, log

import numpy as np
from scipy.integrate import quad_vec

from archive import main as saved_scores


def mirrors():
    # Interpolate time characters in C4, including the real Nyquist character.
    lams = (F(1), F(7, 8), F(2, 3), F(1, 5))
    units = ((1, 0), (0, 1), (-1, 0), (0, -1))
    checked = reverse = 0
    for r, h, tilt in product((12, 20, 36), range(1, 5), (0, 1, 2)):
        def weights(s):
            a = [F(0) for _ in range(4)]
            for i, x in enumerate(lams):
                for j, y in enumerate(lams):
                    c = F((1 + (i + j * 3 + tilt) % 3) ** 2, 144)
                    a[(i - j) % 4] += c * x ** (s - 1) * y ** (r - s - 1)
            assert 0 < sum(a) <= 1
            return a

        def moment(s, m):
            return sum(q * (2 - 2 * units[(p * h) % 4][0]) ** m
                       for p, q in enumerate(weights(s)))

        half = weights(r // 2)
        for d in range(3, r // 2 + 1):
            for k in (1, 2, 3):
                n = -(-(k * (r // 2 - 2)) // (d - 2))
                left, right = moment(d, k), moment(r // 2, n)
                assert left ** n <= right ** k
                reverse += int(left > moment(r // 2, k))
                for component in (0, 1):
                    exact = sum((-1) ** (n + j) * comb(2 * n, j)
                                * sum(q * units[(p * h * (j - n)) % 4][component]
                                      for p, q in enumerate(half))
                                for j in range(2 * n + 1))
                    assert exact == (right if component == 0 else 0)
                checked += 1
    assert reverse > 0
    print("exact moment tests", checked, "same-order comparison failures", reverse)


def circles():
    # Distinct strictly positive symmetric kernels, including nonconstant Perron vectors.
    rng = np.random.default_rng(851461)
    err = 0.0
    count = 0
    for dim, r in product((2, 3, 5, 8), (12, 16, 24)):
        t = rng.uniform(.02, .4, (dim, dim + 1))
        k = t @ t.T + np.diag(rng.uniform(.25, 3, dim))
        k /= np.linalg.eigvalsh(k)[-1]
        powers = [np.eye(dim)]
        for _ in range(2 * r):
            powers.append(powers[-1] @ k)
        z = np.trace(powers[r])
        s = np.log([np.trace(u) for u in powers])
        pi = np.diag(powers[r]) / z
        psi = np.sqrt(np.outer(pi, pi))

        def p(b):
            return powers[b] * powers[r-b] / z

        def kl(x, y):
            return np.sum(x * (np.log(x) - np.log(y)))

        def divergence(b, j):
            return kl(p(b), powers[j] ** 2 / np.trace(powers[2*j]))

        def info(l, b):
            triple = (powers[l][:, :, None] * powers[b][None, :, :]
                      * powers[r-l-b][:, None, :]) / z
            reference = p(l)[:, :, None] * p(l+b)[:, None, :] / pi[:, None, None]
            return kl(triple, reference)

        h = {b: np.sum(p(b) * np.log(powers[b] / psi)) for b in range(1, r)}
        ar = 2 * s[r] - s[2*r]
        for b in range(1, r):
            j2 = s[2*b] + s[2*r-2*b] - 2*s[r]
            g = h[b] - h[r-b]
            err = max(err, abs(divergence(b, b) - (s[2*b] - s[r] - g)),
                      abs(divergence(b, b) + divergence(b, r-b) - j2))
            assert s[r] - 1e-11 <= h[b] <= s[b] + 1e-11
            for l in range(1, r-b):
                observed = info(l, b)
                rhs = (j2 + s[2*r-2*b-2*l] - s[2*r-2*b] - divergence(b, b)
                       - divergence(b+l, r-b-l) - 2*(h[r-l] - s[r]) - info(l, r-b-l))
                err = max(err, abs(observed - rhs),
                          abs(observed - (h[b] - h[b+l] - h[r-l] + s[r])))
                if 2*b + 2*l <= r // 2:
                    assert observed <= j2 + 4*l*ar/r + 1e-11
                count += 1
        for j in range(1, r // 2 + 1):
            jr = s[j] + s[2*r-j] - 2*s[r]
            u, c = jr + ar/r, 2*s[j] - s[2*j] - (1 - 1/r)*ar
            assert -1e-11 <= jr <= s[j] - s[r] + 1e-11
            assert u <= c + 1e-11 and c <= 2*s[j] + 1e-11
            assert s[j] <= 2*r*u + 1e-11
    assert err < 1e-10
    print("conditional information comparisons", count, "max error", err)


def z2_transfer():
    # Three-dimensional Z2 on 2 x 2 x n. Spatial gauge classes have 2^5 elements.
    links = list(product(range(2), repeat=2))
    edges = [(i, links.index((x ^ (k == 0), y ^ (k == 1))))
             for i, (x, y) in enumerate(links) for k in range(2)]
    signs = np.array(list(product((1, -1), repeat=8)), dtype=int)
    gauge = np.array([[v[i] * v[j] for i, j in edges]
                      for v in product((1, -1), repeat=4) if v[0] == 1])
    # Fix links leaving (0,0) and the x direction leaving (0,1).
    reps = signs[(signs[:, [0, 1, 2]] == 1).all(axis=1)]
    assert len(reps) == 32
    assert np.unique((reps[:, None] * gauge).reshape(-1, 8), axis=0).shape == signs.shape
    m = np.zeros(32)
    for i in range(4):
        ex, ey = 2*i, 2*i+1
        square = [ex, ey, 2*edges[ex][1]+1, 2*edges[ey][1]]
        m += reps[:, square].prod(axis=1)
    electric = np.einsum("ie,je,ke->ijk", reps, reps, gauge)
    score = electric + .5*(m[:, None, None] + m[None, :, None])
    # The factor 1/256 takes both normalized orbit and temporal gauge averages.
    times = (4, 8, 12, 20, 24)

    def read(beta):
        w = np.exp(beta * score) / 256
        t, dt = w.sum(-1), (w * score).sum(-1)
        logs = np.log([np.trace(np.linalg.matrix_power(t, j)) for j in times])
        means = [np.trace(np.linalg.matrix_power(t, j-1) @ dt)
                 / np.exp(v) / 12 for j, v in zip(times, logs)]
        return logs, np.asarray(means)

    def forms(v):
        n, two_n, big, adjoint, twice = v
        long = 2*big - twice
        return np.array([n + adjoint - 2*big + long/12, 2*n - two_n - 11*long/12])

    def signed_integrand(u):
        n, two_n, big, adjoint, twice = read(u)[1]
        return 12 * np.array([4*(n-big) + 20*(adjoint-big) + 2*(big-twice),
                             8*(n-two_n) - 22*(big-twice)])

    assert max(abs(read(0)[0])) < 1e-12
    beta = log(3)/2
    direct = forms(read(beta)[0])
    inferred, err = quad_vec(signed_integrand, 0, beta, epsabs=1e-12, epsrel=1e-12)
    assert 0 < direct[0] < direct[1]
    assert max(abs(direct-inferred)) < 1e-10 and err < 1e-9
    print("Z2 2 x 2 signed integral", inferred.tolist(), "direct", direct.tolist())


if __name__ == "__main__":
    mirrors()
    circles()
    z2_transfer()
    saved_scores()
