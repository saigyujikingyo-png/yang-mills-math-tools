"""Finite SU(2) Wilson certificate for three spatial loops and periodic time.

The proof uses only integer or Fraction comparisons. Decimal output is diagnostic.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
from magnetic import shells, evaluate, test, spectral
from sector_bridge import certify as certify_bridge

A = {(0, 0, 0): F(1)}
ZERO = {}
SCALE = 10 ** 16


def floorq(x, d=SCALE):
    return F((x * d).__floor__(), d)


def ceilq(x, d=SCALE):
    return F((x * d).__ceil__(), d)


def plus(*items):
    r = {}
    for p in items:
        for k, v in p.items():
            r[k] = r.get(k, F(0)) + v
    return {k: v for k, v in r.items() if v}


def times(*items):
    r = A
    for p in items:
        if isinstance(p, (int, F)):
            p = {(0, 0, 0): F(p)}
        s = {}
        for k, v in p.items():
            for h, z in r.items():
                key = tuple(i + j for i, j in zip(k, h))
                s[key] = s.get(key, F(0)) + v * z
        r = s
    return r


R = [{tuple(int(i == j) for j in range(3)): F(1)} for i in range(3)]
S = [plus(A, times(-1, x)) for x in R]       # s_i^2
H = [plus(times(3, A), times(-4, x)) for x in R]   # 4*s_i^2 - 1
J = [plus(times(2, A), times(-4, x)) for x in R]   # U_3(s_i)/(2*s_i)


def moment(p, raw):
    lo = hi = F(0)
    for k, v in p.items():
        a, b = raw[tuple(sorted(k, reverse=True))]
        lo += min(v * a, v * b)
        hi += max(v * a, v * b)
    return lo, hi


def gram_upper(weight, basis, raw):
    """An upper bound as a matrix. Off-diagonal rounding uses diagonal loading."""
    n = len(basis)
    r = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            a, b = moment(times(weight, basis[i], basis[j]), raw)
            if i == j:
                r[i][i] += b
            else:
                r[i][j] = r[j][i] = (a + b) / 2
                r[i][i] += (b - a) / 2
                r[j][j] += (b - a) / 2
    return r


def count_negative(a):
    """Inertia by congruence. Zero pivot returns None to reject the test."""
    n = len(a)
    a = [row[:] for row in a]
    neg = 0
    for i in range(n):
        p = a[i][i]
        if not p:
            return None
        neg += int(p < 0)
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                a[j][k] -= a[j][i] * a[i][k] / p
    return neg


def resolvent_weights(rho, threshold, p):
    assert 0 <= rho < threshold and p >= 1
    q = rho / threshold
    return [q ** j / threshold / (1 - q if j == p - 1 else 1) for j in range(p)]


def scalar_test(rho, eigenvalues, weight, basis, raw, count):
    gs = [gram_upper(weight, basis, r) for r in raw]
    assert all(t > rho for t in eigenvalues)
    n = len(basis)
    def valid(c):
        if c <= rho:
            return False
        w = resolvent_weights(rho, c, len(raw))
        a = [[F(int(i == j), eigenvalues[i] - rho)
              - sum(z * g[i][j] for z, g in zip(w, gs))
              for j in range(n)] for i in range(n)]
        k = count_negative(a)
        return k is not None and k <= count
    return valid


def trace_test(rho, terms, raw):
    tr = [sum((v - rho) * moment(p, r)[1] for v, p in terms) for r in raw]
    assert all(v >= rho for v, _ in terms)
    def valid(c):
        if c <= rho:
            return False
        return sum(x * y for x, y in zip(tr, resolvent_weights(rho, c, len(tr)))) < 1
    return valid


def search(test, den=100000):
    """Find a certified upper endpoint. No numerical root is used."""
    lo, hi = 0, den
    assert test(F(hi, den))
    while hi > lo + 1:
        j = (lo + hi) // 2
        if test(F(j, den)):
            hi = j
        else:
            lo = j
    assert test(F(hi, den))
    return F(hi, den)


def trial_lower(weight, basis, penalties, raw):
    """A rational vector is refined by a fixed number of power steps."""
    n = len(basis)
    g = [[moment(times(weight, u, v), raw)[0] for v in basis] for u in basis]
    coeff = [F(1)] + [F(0)] * (n - 1)
    for _ in range(10):
        a = [sum(x * y for x, y in zip(row, coeff)) / p for row, p in zip(g, penalties)]
        coeff = [floorq(x / a[0], 10 ** 6) for x in a]
    u = plus(*(times(x, v) for x, v in zip(coeff, basis)))
    mu = moment(times(weight, u, u), raw)[0]
    d = sum(p * x * x for x, p in zip(coeff, penalties))
    return floorq(mu / d, 10 ** 7), coeff


def classify(r, floor):
    """All SU(2) conjugation singlets with electric eigenvalue above floor."""
    assert r[4] <= floor and r[5] <= r[4] and all(a > b for a, b in zip(r, r[1:]))
    rows = {}
    for ell in product(range(4), repeat=3):
        p = prod(r[l] for l in ell)
        if p <= floor:
            continue
        for j in product(*(range(l + 1) for l in ell)):
            if sum(j) < 2 * max(j):
                continue
            code = "".join(sorted(".vst"[2 * ((l - k) % 2) + (k % 2)]
                                   for l, k in zip(ell, j)))
            rows.setdefault(code, []).append((ell, j, p))
    return rows


def check_table(r, threshold, rho, table):
    all_modes = classify(r, min([threshold] + list(rho.values())))
    for key in set(table) | set(all_modes):
        if key not in table:
            assert not any(v > threshold for _, _, v in all_modes[key]), key
            continue
        multiplicity, vals = table[key]
        listed = [v for _, _, v in all_modes.get(key, []) if v > rho[key]]
        assert sorted(listed) == sorted(vals * multiplicity), (key, listed, vals, rho[key])


def certify(data, beta, verbose=True):
    raw = []
    for p, n in ((1, 70), (2, 112), (3, 154)):
        m = evaluate(data, beta, p, n)
        assert all(0 < a < b < 1 and b - a < F(1, 10**14) for a, b in m.values())
        raw.append({k: (floorq(a), ceilq(b)) for k, (a, b) in m.items()})
    ratios, ab, eb = spectral(beta)
    assert 0 < beta < 4
    rr = [ceilq(x[1], 10**9) for x in ratios]
    one, r, h, j, k, _ = rr
    base = max(h * h, r * j)
    assert base == h * h
    rho = {"...": base, "..s": r * h * h, ".ss": r * j, ".vv": r * j,
           ".tv": r * h * h, "sss": j * r * r, "svv": j * r * r,
           "vvv": j * r * r, "stv": r * r * k, "tvv": r * r * k}
    # r4 can dominate the smallest threshold even if forbidden by parity.
    # For those rows use a common floor large enough for raw enumeration.
    for key in rho:
        rho[key] = max(rho[key], k)
    assert all(x <= base for x in rho.values())
    table = {"...": (1, [one, h, h, h]),
             "..s": (3, [r, r * h, r * h, j]),
             ".ss": (3, [r * r, r * r * h]),
             ".vv": (3, [r * r, r * r * h, r * r * h]),
             ".tv": (6, [r * h]),
             "sss": (1, [r ** 3]), "svv": (3, [r ** 3]), "vvv": (1, [r ** 3]),
             "stv": (6, [r * r * h]), "tvv": (3, [r * r * h])}
    check_table(rr, base, rho, table)
    _, rl, hl, jl, kl, _ = [floorq(x[0], 10**9) for x in ratios]
    hh = plus(*(times(H[i], H[(i + 1) % 3]) for i in range(3)))
    l4 = plus(*(plus(times(16, x, x), times(-12, x), A) for x in S))
    vacuum, coeff = trial_lower(A, [A, plus(*H), hh, l4],
                                [1, 3 / hl, 3 / (hl * hl), 3 / kl], raw[0])
    sym = {"...": (A, [A] + H),
           "..s": (times(4, S[0]), [A, H[1], H[2], J[0]]),
           ".ss": (times(16, S[0], S[1]), [A, H[2]])}
    pair = times(F(16, 3), R[0], R[1])
    triple = times(*R)
    upper = {
        ".vv": [pair, times(pair, H[2], H[2]), times(F(256, 15), triple, R[2])],
        ".tv": [times(32, S[0], R[0], R[1])],
        "sss": [times(64, *S)],
        "svv": [times(4, pair, S[2])],
        "vvv": [times(F(32, 3), triple)],
        "stv": [times(128, S[0], S[2], R[2], R[1])],
        "tvv": [times(64, S[2], triple)]
    }
    bounds = {}
    vacuum_hi = search(scalar_test(base, table["..."][1], *sym["..."], raw, 0))
    odd_lo, _ = trial_lower(*sym["..s"], [1 / rl, 1 / (rl * hl), 1 / (rl * hl), 1 / jl], raw[0])
    for key, (mult, vals) in table.items():
        row = []
        if key in sym:
            w, b = sym[key]
            for count in range(int(key == "..."), len(vals)):
                row.append(search(scalar_test(rho[key], vals, w, b, raw, count)))
        else:
            u = search(trace_test(rho[key], list(zip(vals, upper[key])), raw))
            row = [min(u, v) for v in sorted(vals, reverse=True)]
        assert max(row) < vacuum
        bounds[key] = row
    p4 = times(*([S[0]] * 4))
    bound_phi = plus(p4, times(F(1, 6 * beta), plus(A, S[0], times(S[0], S[0]),
                           times(S[0], S[0], S[0]), times(-4, p4))))
    trace = ceilq((eb[1] / ab[0]) ** 3 * moment(bound_phi, raw[0])[1], 10**7)
    ratio = max(base, max(max(v) for v in bounds.values())) / vacuum
    ratio_lo = odd_lo / vacuum_hi
    assert vacuum <= vacuum_hi and ratio_lo < ratio
    assert odd_lo > max([base] + [max(v[int(key == "..s"):]) for key, v in bounds.items()])
    certify_bridge(beta, raw[0], (ratios, ab, eb), vacuum, vacuum_hi, base, bounds,
                   trace, verbose)
    def z(n):
        high = sum(table[key][0] * sum((c / vacuum) ** n for c in cs if c > base)
                   for key, cs in bounds.items())
        return 1 + high + (trace / vacuum - 1) * (base / vacuum) ** (n - 1)
    if verbose:
        print("beta", float(beta), "vacuum", [float(vacuum), float(vacuum_hi)],
              "trial", [float(x) for x in coeff], "odd lower", float(odd_lo),
              "base", float(base), "trace upper", float(trace))
        print("spectral ratio", float(floorq(ratio_lo, 10**5)), float(ceilq(ratio, 10**5)))
        for key, row in bounds.items():
            print(key, table[key][0], [float(c) for c in row])
        for n in (12, 16, 20, 24, 32, 64):
            print("N", n, "Z", float(floorq(1 + 3 * ratio_lo ** n, 10 ** 6)), float(ceilq(z(n), 10 ** 6)),
                  "purity lower", float(floorq(1 / z(n) ** 2, 10 ** 6)))
    return ratio_lo, ratio, z


def main():
    data = shells(154)
    test(data)
    for beta, rlo, rhi, zlo, zhi, pur in (
        ("2.299188", ".69414", ".77522", "1.008717", "1.052003", ".903579"),
        ("2.510363", ".69775", ".83643", "1.009470", "1.196031", ".699061")
    ):
        low, high, z = certify(data, F(beta))
        assert F(rlo) < low <= high < F(rhi)
        assert F(zlo) < 1 + 3 * low ** 16 <= z(16) < F(zhi)
        assert F(pur) * z(16) ** 2 < 1


if __name__ == "__main__":
    main()

