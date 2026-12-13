"""Exact magnetic radial moments on one three-loop SU(2) spatial site.

No files are read, and all certificate arithmetic is rational.
"""
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial, lcm

P = list(permutations(range(3)))
KEYS = [(a, b, c) for a in range(5) for b in range(a + 1)
        for c in range(b + 1) if a + b + c <= 4]


def angular_coefficients(nmax):
    """Legendre convolution eigenvalues times one common integer."""
    d = 1
    rows = []
    term = F(1)
    for a in range(nmax + 1):
        if a:
            term *= F(2 * a, 2 * a + 1)
        row = [term]
        for j in range(1, a + 1):
            row.append(row[-1] * F(-(a - j + 1) * (2 * j - 1),
                                   j * (2 * a + 2 * j + 1)))
        rows.append(row)
        d = lcm(d, *(x.denominator for x in row))
    return d, [[(d // x.denominator) * x.numerator for x in row] for row in rows]


def shells(nmax):
    """Return exact numerator arrays for radial monomials times powers of B."""
    d, leg = angular_coefficients(nmax)
    centre = [comb(2 * j + 2, j + 1) for j in range(nmax + 5)]
    radial = [centre[j:j + 5] for j in range(nmax + 1)]
    out = {k: [0] * (nmax + 1) for k in KEYS}
    for n in range(nmax + 1):
        for a in range(n // 3 + 1):
            u = radial[n - a]
            for b in range(a, (n - a) // 2 + 1):
                c = n - a - b
                nu = 1 if a == c else 3 if a == b or b == c else 6
                h = sum((4 * j + 1) * x * y * z
                        for j, (x, y, z) in enumerate(zip(leg[a], leg[b], leg[c])))
                coef = nu * comb(n, a) * comb(n - a, b) * h
                v, w = radial[n - b], radial[n - c]
                for key in KEYS:
                    x = sum(u[key[i]] * v[key[j]] * w[key[k]] for i, j, k in P)
                    out[key][n] += coef * x
    return 48 * d ** 3, out


def evaluate(data, beta, exponent, nmax):
    """Bound E[V^exponent * R^k] for all k in KEYS by alternating Taylor."""
    d, raw = data
    assert nmax % 2 == 0 and nmax >= 2
    coeff = [0] * (nmax + 1)
    base = F(2) * beta * exponent / 16
    p, q = base.numerator, base.denominator
    coeff[-1] = (-p) ** nmax
    for n in range(nmax, 0, -1):
        a, r = divmod(coeff[n], -p)
        assert r == 0
        coeff[n - 1] = a * (q * n)
    intervals = {}
    for key in KEYS:
        den = d * 4 ** sum(key) * q ** nmax * factorial(nmax)
        lo = sum(x * y for x, y in zip(coeff[:-1], raw[key]))
        hi = lo + coeff[-1] * raw[key][nmax]
        intervals[key] = F(lo, den), F(hi, den)
    return intervals


def spectral(beta, ellmax=5, n=24):
    """Bounds for I_(l+1)(beta)/I_1(beta), a(beta), exp(beta)."""
    beta = F(beta)
    bare = []
    for ell in range(ellmax + 1):
        k = ell + 1
        term = (beta / 2) ** k / factorial(k)
        s = term
        for j in range(1, n + 1):
            term *= (beta / 2) ** 2 / (j * (j + k))
            s += term
        q = (beta / 2) ** 2 / ((n + 1) * (n + k + 1))
        assert q < 1
        bare.append((s, s + term * q / (1 - q)))
    b0, b1 = bare[0]
    t = F(1)
    e = t
    for j in range(1, 2 * n + 1):
        t *= beta / j
        e += t
    q = beta / (2 * n + 1)
    assert q < 1
    return ([(F(1), F(1))] + [(lo / b1, hi / b0) for lo, hi in bare[1:]],
            (2 * b0 / beta, 2 * b1 / beta), (e, e + t * q / (1 - q)))


def legendre_check():
    """Independent moment integration of each Legendre polynomial for a <= 12."""
    d, rows = angular_coefficients(12)
    p, q = [F(1)], [F(0), F(1)]
    for n in range(25):
        if n % 2 == 0:
            for a, row in enumerate(rows):
                acc = sum(coef * F((-1) ** j * comb(a, j), i + 2 * j + 1)
                          for i, coef in enumerate(p) if i % 2 == 0
                          for j in range(a + 1))
                assert acc == (F(row[n // 2], d) if n // 2 <= a else 0)
        r = [F(0)] * (len(q) + 1)
        for i, x in enumerate(q):
            r[i + 1] += x * F(2 * n + 3, n + 2)
        for i, x in enumerate(p):
            r[i] -= x * F(n + 1, n + 2)
        p, q = q, r


def test(data):
    legendre_check()
    d, raw = data
    for k, r in raw.items():
        val = F(1)
        for a in k:
            val *= F(comb(2 * a + 2, a + 1), 2 * 4 ** a)
        assert F(r[0], d * 4 ** sum(k)) == val
    # B = sum_{i<j} |v_i cross v_j|^2. A pair uses two independent links.
    assert F(raw[0, 0, 0][1], d * 16) == F(9, 8)
    assert F(raw[0, 0, 0][2], d * 16 ** 2) == (
        3 * F(5, 8) ** 2 * F(8, 15) + 6 * F(5, 8) * F(3, 4) ** 2 * F(2, 3) ** 2)


if __name__ == "__main__":
    data = shells(112)
    test(data)
    for beta in (F("2.299188"), F("2.510363")):
        print("beta", beta)
        for exp, n in ((1, 70), (2, 112)):
            res = evaluate(data, beta, exp, n)
            for key, (lo, hi) in res.items():
                print(exp, key, float(lo), float(hi - lo))
                assert 0 < lo < hi < 1 and hi - lo < F(1, 10 ** 14)

