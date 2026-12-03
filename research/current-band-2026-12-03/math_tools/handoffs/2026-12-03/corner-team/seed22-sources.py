"""Exact checks for seed22-sources.md. Standard library, no file writes."""
from fractions import Fraction as F
from math import isqrt


def moments(mu, n):
    return [sum(w * x**i for x, w in mu) for i in range(n + 1)]


def rows(c):
    """Yule-Walker update. Item n-1 stores gamma_n, alpha_n, V, phi_(n-1)."""
    out, phi, v = [], [], c[0]
    for n in range(1, len(c)):
        g = c[n] - sum(b * c[n - j] for j, b in enumerate(phi, 1))
        alpha = g / v
        out.append((g, alpha, v, phi))
        phi = [b - alpha * d for b, d in zip(phi, reversed(phi))] + [alpha]
        v *= 1 - alpha**2
        assert v > 0 and min(phi) >= 0
    return out


def solve(c, n):
    """Independent elimination on the n-1 interior observations."""
    a = [[c[abs(i - j)] for j in range(1, n)] + [c[i]] for i in range(1, n)]
    for i in range(n - 1):
        pivot = a[i][i]
        assert pivot > 0
        a[i] = [u / pivot for u in a[i]]
        for j in range(n - 1):
            if i != j:
                a[j] = [u - a[j][i] * v for u, v in zip(a[j], a[i])]
    return [row[-1] for row in a]


def cm(a):
    count = 0
    while a:
        assert min(a) >= 0
        count += len(a)
        a = [x - y for x, y in zip(a, a[1:])]
    return count


def check_table(mu, nmax=12):
    c = moments(mu, nmax)
    rr = rows(c)
    checks = sum(cm([r[i] for r in rr]) for i in range(3))
    for n, (g, alp, v, p) in enumerate(rr, 1):
        assert p == solve(c, n)
        assert v == c[0] - sum(b * c[j] for j, b in enumerate(p, 1))
        assert 0 <= c[n] - g <= sum(c[j] * c[n-j] for j in range(1, n)) / c[0]
        if n == nmax or not c[n]:
            continue
        rho = c[n+1] / c[n]
        kappa = (c[1] - sum(b * c[j+1] for j, b in enumerate(p, 1))) / v
        assert 0 <= kappa <= c[1] / c[0]
        assert kappa == rr[n][3][0]
        excess = sum(b * (rho * c[n-j] - c[n-j+1]) for j, b in enumerate(p, 1))
        assert excess >= 0
        assert rr[n][0] == (rho - kappa) * g + excess
        assert (rho - c[1]/c[0]) * g <= rr[n][0]
        if n >= 2:
            assert rr[n][0] * rr[n-2][0] >= g**2
        top = max(x for x, w in mu if w > 0)
        if rho < top:
            s = (rho + top) / 2
            tail = sum(x*w for x, w in mu if x >= s) / c[1]
            best = rho**n * F((n-1)**(n-1), n**n)
            assert tail * (s-rho) * s**(n-1) <= best
    return checks


def rank_one():
    # Inverse Fourier coefficients for a mass at 0 and a mass at x.
    tests = 0
    for x, t in [(F(2,3), F(1,2)), (F(3,4), F(1,4)), (F(4,5), F(1,5))]:
        a = F(3,2)
        b = a * (x-t) * (1-x*t) / (t * (1-x*x))
        mu = [(F(0), a), (x, b)]
        m = a + b*(1-x)/(1+x)
        M = a + b*(1+x)/(1-x)
        c = moments(mu, 16)
        gamma = [r[0] for r in rows(c)]
        u = gamma[1] / (t * gamma[0])
        eta = (1-u) / (1-u*t*t)
        assert 0 < eta < 1
        for n, g in enumerate(gamma, 1):
            an = b*(1-x*x)*t**(n+1) / (a*a*x*(1-t*t))
            assert m*m*an <= g <= M*M*an
            first = gamma[0] * (1-eta) * t**(n-1)
            rem = eta * t**(2*(n-1))
            assert g * (1-rem) == first
            assert rem <= min((1-m/M)**2, (M * an/(1-t))**2)
            tests += 1
        assert 0 <= x-t <= c[1]/c[0]
    return tests


def auxiliary_tag():
    # This model stands only for the moment inequalities on the two labels.
    v = [(F(1,4), F(1,2)), (F(1,2), F(1,2))]
    target = [(F(3,5), F(2,3)), (F(5,6), F(1,3))]
    c = moments(target, 6)
    L = sum(w*x/(1-x) for x, w in target)
    D = F(1,2)
    assert sum(w*(1-x) for x, w in v) >= D
    tests = 0
    for r in [64, 100, 144]:
        k = isqrt(r)
        assert F(4*k, r) <= D
        scale2 = 2**k * F(r, 4*k)**(2*k)
        tag = [(x**r, w * scale2 * (1-x)**(2*k)) for x, w in v]
        z = moments(tag, 6)
        assert z[0] >= 2**k
        assert all(z[j] <= F(1, 2**k * j**(2*k)) for j in range(1, 7))
        d = [x+y for x, y in zip(c, z)]
        for n, row in enumerate(rows(d), 1):
            err = abs(row[0]-c[n])
            assert err <= F(1, 2**k) * (1+(n-1)*(c[1]+1)**2)
            assert err <= F(1, 2**k) * (1+(L+2)**2)
            tests += 1
    return tests


def main():
    cases = [
        [(F(0), F(1))], [(F(2,3), F(1))],
        [(F(0), F(3,4)), (F(2,3), F(1,4))],
        [(F(1,2), F(99,100)), (F(3,4), F(1,100))],
        [(F(1,9), F(5,8)), (F(1,3), F(1,4)), (F(8,9), F(1,8))],
    ]
    checks = 0
    for mu in cases:
        fine = rows(moments(mu, 36))
        for step in (1, 2, 3):
            sub = [(x**step, w) for x, w in mu]
            checks += check_table(sub)
            coarse = rows(moments(sub, 12))
            for n, row in enumerate(coarse, 1):
                assert row[0] >= fine[step*n-1][0]
    c = moments(cases[3], 3)
    g = [r[0] for r in rows(c)]
    assert g[2]/g[1] > c[3]/c[2]
    assert all(r[0] == 0 for r in rows(moments(cases[1], 9))[1:])
    print("exact Toeplitz rows", len(cases)*3*12, "finite-difference signs", checks)
    print("rank-one comparisons", rank_one(), "auxiliary rows", auxiliary_tag())
    print("reverse bound fails", g[2]/g[1], ">", c[3]/c[2])


if __name__ == "__main__":
    main()
