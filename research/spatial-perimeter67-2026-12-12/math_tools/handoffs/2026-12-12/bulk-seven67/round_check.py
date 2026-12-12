"""Check the nondivisible-period trace padding and the paired-position bounds."""
from itertools import product
from math import comb, factorial

import numpy as np


def close(a, b, tol=4e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def positive_power(a, x):
    if x == 0:
        return np.eye(len(a))
    d, v = np.linalg.eigh(a)
    assert d.min() > -2e-12
    return (v * (np.maximum(0, d) ** x)) @ v.conj().T


def pad_trace():
    rng = np.random.default_rng(4477)
    worst, count, nondivisible = 0., 0, 0
    for size, singular in product((2, 5, 8), (False, True)):
        z = rng.uniform(size=(size, size - int(singular)))
        t = z @ z.T + (0. if singular else 0.35) * np.eye(size)
        t /= np.linalg.norm(t, 2)
        for p in range(1, 9):
            for k, w in product(range(p), (1, 3)):
                left, right = (p + k) % 4, (2 * k + w) % 3
                length = p * (2*w + left + right) + k
                trans = np.linalg.matrix_power(t, w)
                c = trans * rng.uniform(-1, 1, trans.shape)
                c = c * np.exp(1j * rng.uniform(-3, 3, trans.shape))
                if singular:
                    c[0] = 0.
                d = c.conj().T @ np.linalg.matrix_power(t, left) @ c
                root = positive_power(d, .5)

                def a(x):
                    return root @ positive_power(t, right + x) @ root

                lhs = np.linalg.eigvalsh(a(k/p)) ** p
                rhs = np.linalg.svd(positive_power(a(0), (p-k)/2)
                                    @ positive_power(a(1), k/2),
                                    compute_uv=False) ** 2
                prefix = np.cumprod(np.sort(lhs)[::-1]) - np.cumprod(rhs)
                worst = max(worst, float(prefix.max()))
                assert prefix.max() <= 2e-7
                clock = np.linalg.matrix_power(d @ np.linalg.matrix_power(t, right), p-k)
                clock = clock @ np.linalg.matrix_power(d @ np.linalg.matrix_power(t, right+1), k)
                rhs0 = np.trace(clock).real
                schatten = np.linalg.svd(positive_power(t, left/2) @ c @
                                        positive_power(t, (right+k/p)/2),
                                        compute_uv=False) ** (2*p)
                close(lhs.sum(), schatten.sum(), 3e-7)
                close(rhs.sum(), rhs0, 3e-7)
                assert schatten.sum() <= rhs0 + 2e-7
                assert rhs0 <= np.trace(np.linalg.matrix_power(t, length)) + 3e-9
                count += 1
                nondivisible += int(bool(k))
    print("Schatten cases / fractional remainders / worst partial-product slip",
          count, nondivisible, worst)


def complex_gaps():
    t = np.array([[1., .45, .27], [.45, .91, .38], [.27, .38, .78]])
    t /= np.linalg.norm(t, 2)
    rng = np.random.default_rng(621)
    length = 47
    z = np.trace(np.linalg.matrix_power(t, length))
    w, p = [2, 4, 5], [11, 5, 4]
    gap = [9, 13, 14]
    assert sum(w) + sum(gap) == length
    pad = [length/(2*i)-j for i, j in zip(p, w)]
    worst = 0.
    for k in range(200):
        clock = np.eye(3)
        shift = (rng.uniform(-2, 2, 3) + 1j * rng.uniform(-2, 2, 3))
        for i in range(3):
            g = gap[i] + shift[(i+1) % 3] - shift[i]
            assert g.real > pad[i] + pad[(i+1) % 3]
            tilt = np.ones((3, 3)) if k == 0 else rng.uniform(-1, 1, (3, 3))
            clock = clock @ (np.linalg.matrix_power(t, w[i]) * tilt) @ positive_power(t, g)
        worst = max(worst, abs(np.trace(clock)) / z)
    close(worst, 1.)
    print("Mixed-width complex cyclic traces / maximum normalized modulus", 200, worst)


def close_graph():
    """Independent integer tuple enumeration for (699) and (727)."""
    cases = 0
    for n, ell in ((4, 4), (10, 4), (6, 6), (4, 8)):
        q = ell//2
        tuples = np.asarray(list(product(range(n), repeat=ell)), dtype=float)
        xu = np.sort(tuples, axis=1)
        gaps = np.diff(xu, axis=1)
        d = np.minimum(np.pad(gaps, ((0, 0), (1, 0)), constant_values=n),
                       np.pad(gaps, ((0, 0), (0, 1)), constant_values=n))
        lhs = np.prod((1 + d) ** (-2), axis=1).mean()
        rhs = factorial(2*q) * 4**q * 2**q * comb(n+q-1, q) / n**(2*q)
        assert lhs <= rhs <= (32*q/n)**q
        # For the bad-column test only the most isolated vertex is retained.
        sample = np.linspace(0, len(xu) - 1, min(400, len(xu)), dtype=int)
        for row, gaps_row in zip(xu[sample], d[sample]):
            j = int(gaps_row.argmax())
            dist = float(gaps_row[j])
            val = 0.
            for r in range(-n+1, n):
                diff = min(dist, float(np.abs(row[j]-row-r).min()))
                val += (n-abs(r)) * (1+diff) ** (-2) / n**2
            assert val <= (1+dist)**(-2) + 3*ell/n
            cases += 1
        # No isolated vertex forces a spanning forest with at least ell/2 edges.
        for row in xu[sample]:
            for radius in range(n):
                cuts = np.nonzero(np.diff(row) > radius)[0] + 1
                lengths = np.diff(np.r_[0, cuts, ell])
                if np.all(lengths >= 2):
                    assert ell - len(lengths) >= q
    print("Isolated-coordinate tests / forest checks", cases)


def run():
    pad_trace()
    complex_gaps()
    close_graph()


if __name__ == "__main__":
    run()
