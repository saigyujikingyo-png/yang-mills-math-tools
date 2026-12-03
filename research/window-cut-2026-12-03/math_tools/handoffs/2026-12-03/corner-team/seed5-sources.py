"""Check the unequal-arm circle, conditional KL and the missing-coordinate example.

Use --check-265 at the project root to re-read the two archived per-root tables.
No four-dimensional configurations are generated. The SU(2) calibration is 2D.
"""

import argparse
import json
from itertools import product
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ive, roots_legendre


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def kl(p, q):
    return (p * np.log(p / q)).sum(axis=-1)


def row_secants(p, q):
    """Compare one conditional expectation, its even form and the square bound."""
    ell = np.log(p / q)
    r = ell[:, :, None] - ell[:, None, :]
    weights = p[:, :, None] * q[:, None, :]
    j = kl(p, q) + kl(q, p)
    close((weights * r).sum(axis=(1, 2)), j)
    close((weights * r * np.tanh(r / 2)).sum(axis=(1, 2)), j)
    sq = (weights * r**2).sum(axis=(1, 2)) / 2
    assert (j <= sq + 2e-13).all()
    assert (1 - np.sqrt(p * q).sum(axis=-1) <= j / 8 + 2e-13).all()
    return j, sq


def audit(p, q, b, expected):
    """Rows are prefixes. Columns encode the remaining coordinates."""
    for v in (p, q, b):
        assert (v > 0).all()
        close(v.sum(), 1)
    h = np.sqrt(p * q).sum()
    close(np.sqrt(p * q) / h, b)
    lam = -2 * log(h)
    close(lam, expected)
    p0, q0, b0 = (v.sum(axis=1) for v in (p, q, b))
    nu = np.sqrt(p0 * q0)
    h0 = nu.sum()
    nu /= h0
    lam0 = -2 * log(h0)
    u, v, w = (z / z.sum(axis=1, keepdims=True) for z in (p, q, b))
    r = kl(w, u) + kl(w, v)
    close(r, -2 * np.log(np.sqrt(u * v).sum(axis=1)))
    close(lam, kl(b0, p0) + kl(b0, q0) + b0 @ r)
    close(lam - lam0, b0 @ r + 2 * kl(b0, nu))
    close(lam - lam0, 2 * log(b0 @ np.exp(r / 2)))
    close(lam - lam0, -2 * log(nu @ np.exp(-r / 2)))
    assert b0 @ r - 1e-12 <= lam - lam0 <= nu @ r + 1e-12
    j, sq = row_secants(u, v)
    mix = (p0 + q0) / 2
    assert h0**2 - h**2 <= h0 * (mix @ j) / 4 + 2e-12
    ju, su = row_secants(w, u)
    jv, sv = row_secants(w, v)
    assert (r <= ju + jv + 2e-12).all()
    for group in (r <= np.median(r), r >= np.median(r)):
        sub = np.minimum(p0, q0) * group
        assert lam <= -2 * log(sub.sum()) + sub @ r / sub.sum() + 2e-12
    return np.array([lam, lam0, b0 @ r, 2 * kl(b0, nu), nu @ r,
                     nu @ (ju + jv), nu @ (su + sv), h0 * (mix @ sq) / 4])


def finite_kernel():
    t = np.array([[21, 1, 1, 1], [1, 20, 1, 1], [1, 1, 11, 1],
                  [1, 1, 1, 6]], dtype=float) / 23
    assert np.linalg.eigvalsh(t).min() > 0
    for j in (12, 20):
        k, l = (np.linalg.matrix_power(t, s // 2) for s in (4, j))
        z0, z1, z2 = [np.trace(np.linalg.matrix_power(t, s))
                     for s in (4, (4 + j) // 2, j)]
        result = audit(k**2 / z0, l**2 / z2, k * l / z1, log(z0 * z2 / z1**2))
        assert result[3] > 1e-6
        print(f"four states, t=4 j={j:2}", result[:5])


def characters(theta, d):
    u = theta[:, None] * d
    sin_t, cos_t = np.sin(theta[:, None]), np.cos(theta[:, None])
    chi = np.sin(u) / sin_t
    return chi, (d * np.cos(u) - chi * cos_t) / sin_t


def wilson(m, ratio, nodes, cutoff, check_arc=False):
    """Two-dimensional SU(2), space 2m, time t=m, j=ratio*m."""
    d = np.arange(1, cutoff + 1)
    theta = np.arange(1, nodes + 1) * np.pi / (nodes + 1)
    wt = 2 * np.sin(theta)**2 / (nodes + 1)
    haar = np.outer(wt, wt)
    beta = 11 * m**2 / 18
    a = (ive(d, beta) / ive(1, beta)) ** (m * m)
    x = characters(theta, d)[0]
    k = (x * a) @ x.T
    l = (x * a**ratio) @ x.T
    assert min(k.min(), l.min()) > 0
    z0, z1, z2 = [(a**r).sum() for r in (2, 1 + ratio, 2 * ratio)]
    result = audit(haar * k**2 / z0, haar * l**2 / z2,
                   haar * k * l / z1, log(z0 * z2 / z1**2))
    if check_arc:
        # Rotate the two class representatives to the same meridian on S^3.
        s, dw = roots_legendre(36)
        for i, u, v in ((2, 1, nodes - 3), (nodes // 3, 8, 10),
                        (nodes // 2, nodes // 2, nodes // 2)):
            dist = theta[u] - theta[v]
            chi, derivative = characters(theta[v] + (s + 1) * dist / 2, d)
            def force(arm):
                return (derivative @ arm) / (chi @ arm)
            diff = force(x[i] * a) - force(x[i] * a**ratio)
            close(dist * (dw @ diff) / 2, log(k[i, u] * l[i, v] / (l[i, u] * k[i, v])))
    return result


def invisible():
    """An exact integer tally after dropping any one coordinate of two endpoints."""
    g, n, num, den = 4, 3, 3, 5
    for arm in (2, 6, 10):
        hist = [{} for _ in range(2 * n)]
        for pair in product(range(g), repeat=2 * n):
            match = (sum(pair[:n]) - sum(pair[n:])) % g == 0
            wt = (den**arm + (g * match - 1) * num**arm)**2
            for i, table in enumerate(hist):
                key = pair[:i] + pair[i + 1:]
                table[key] = table.get(key, 0) + wt
        for table in hist:
            assert len(table) == g**(2 * n - 1)
            assert set(table.values()) == {g * (den**(2 * arm) + (g - 1) * num**(2 * arm))}
    print("blind strict marginals, exact integer checks:", 3 * 2 * n * g**(2 * n - 1))
    for power in (6, 12, 24):
        # M=2^(6 power), lambda=2^(-power), crossing at s*=6.
        energy = power * log(2)
        def f(s):
            return np.logaddexp(0, energy * (6 - s))
        def capacity(s):
            y = exp(-energy * abs(6 - s))
            return (s * energy)**2 * y / (1 + y)**2
        vals = []
        for j in (12, 20):
            mid = (4 + j) / 2
            lam = f(4) + f(j) - 2 * f(mid)
            area = quad(lambda s: min(s - 4, j - s) * capacity(s) / s**2,
                        4, j, points=[6, mid], epsabs=1e-12, epsrel=1e-12)[0]
            close(lam, area)
            vals.append(lam)
        witnessed = max(capacity(s) for s in (4, 8, 12, 20))
        print(f"M=2^{6 * power:3}  max C observed={witnessed:.10g} "
              f"C(6)={capacity(6):.10g}  Lambda={vals[0]:.10g}, {vals[1]:.10g}")


def windows():
    """Integer checks at every breakpoint of the piecewise linear tent functions."""
    def tent(a, b, x):
        return max(0, min(x - a, b - x))
    count = 0
    for t in range(2, 38, 2):
        for j in range(t + 2, 1026, 2):
            r, spans = t, []
            while 3 * r < j:
                spans.append((r, 3 * r))
                r *= 2
            spans.append((r, j))
            pts = {t, j, (t + j) // 2}
            for a, b in spans:
                assert t <= a < b <= j and b <= 3 * a
                pts.update((a, b, (a + b) // 2))
            for x in pts:
                full = tent(t, j, x)
                partial = sum(tent(a, b, x) for a, b in spans)
                assert full <= 3 * partial and partial <= 2 * full
                count += 1
    print("dyadic windows, exact breakpoint checks:", count)


def archived():
    from scipy.stats import t as student
    base = Path("scalar")
    a, b = [json.loads((base / f"mixed_paired_spatial_resumed_{key}.json").read_text())
            for key in ("discrimination", "remainder")]
    assert a["raw_hash_by_old_extra_coupled_folder"] == b["original_input_sha256"]
    assert a["tree_first_chords"] == 2 * a["side"]**3 + 1 == 3457
    assert (a["side"], a["time"], a["beta"]) == (12, 6, 2.299188)
    assert len(a["roots"]) == len(b["roots"]) == 24
    rows = []
    for i, (p, q) in enumerate(zip(a["roots"], b["roots"])):
        assert p["root"] == q["root"] == i and p["rank"] == q["rank"]
        m2, rest = [row["fine"]["full"]["coupled_weight_2"][name] for row, name in
                    ((p, "M2_upper"), (q, "residual_upper"))]
        rows.append(np.mean(m2) / 2 + np.mean(rest))
    up = np.mean(rows) + student.ppf(0.95, 23) * np.std(rows, ddof=1) / sqrt(24)
    close(up, 0.0001644728700850, 1e-15)
    print(f"stage 265, old geometry only: mean={np.mean(rows):.12g} "
          f"working upper={up:.14g} ratio={up / b['budget']:.8g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-265", action="store_true")
    args = parser.parse_args()
    np.set_printoptions(precision=10)
    windows()
    finite_kernel()
    print("Lambda, Lambda0, E_B R, 2KL(B0|nu), E_nu R, E_nu J, E_nu sq/2, D-tail bound")
    for length in (6, 12, 24):
        for r in (2, 3):
            coarser = wilson(length, r, 33, 12, True)
            finer = wilson(length, r, 65, 20)
            close(coarser, finer)
            print(f"2D Wilson m={length:2} j/t={r}", finer)
    invisible()
    if args.check_265:
        archived()
