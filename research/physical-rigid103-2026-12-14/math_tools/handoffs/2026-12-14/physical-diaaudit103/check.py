#!/usr/bin/env python3
"""Independent integer checks, rational Taylor checks and Lean kernel audit."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent


def rooted(n, p):
    return n * sum(comb(2 * p, p + l * n)
                   for l in range(-(p // n), p // n + 1))


def verify_discrete():
    nmax, pmax = 19, 48
    samples = 0
    for n in range(1, nmax + 2):
        counts = [1] + [0] * (n - 1)
        for p in range(pmax + 1):
            assert sum(counts) == 4**p
            assert n * counts[0] == rooted(n, p)
            counts = [counts[(j - 1) % n] + 2 * counts[j] + counts[(j + 1) % n]
                      for j in range(n)]
    # An unbounded integer walk, keeping its minimum and maximum. A closed
    # walk of span s has exactly one translate visiting both endpoints of [0,s].
    states = Counter({(0, 0, 0): 1})
    for p in range(pmax + 1):
        by_span = Counter()
        for (z, lo, hi), count in states.items():
            if z == 0:
                by_span[hi - lo] += count
        assert sum(by_span.values()) == comb(2 * p, p)
        for n in range(2, nmax + 1):
            delta = rooted(n - 1, p) + rooted(n + 1, p) - 2 * rooted(n, p)
            assert delta == by_span[n - 1]
            assert (delta == 0) == (p < n - 1)
            if p >= n - 1:
                assert delta >= 2 * (n - 1)
            if p == n - 1:
                assert delta == 2 * (n - 1)
            samples += 1
        for _ in range(2):
            nxt = Counter()
            for (z, lo, hi), count in states.items():
                for y in (z - 1, z + 1):
                    nxt[y, min(lo, y), max(hi, y)] += count
            states = nxt
    print(f"walks: {samples} span identities + thresholds, n=2..{nmax}, p=0..{pmax}")


def verify_binomial():
    def b(p, j):
        return j * comb(2 * p, p + j)

    cases = 0
    for p in range(121):
        for j in range(1, p + 4):
            actual = b(p, j - 1) + b(p, j + 1) - 2 * b(p, j)
            if j <= p:
                assert actual * ((p + 1)**2 - j**2) == (
                    2 * j * (2 * j**2 - 3 * p - 2) * comb(2 * p, p + j))
            else:
                assert actual == (b(p, p) if j == p + 1 else 0)
            cases += 1
    # At the threshold one shell can vanish. Outside it a single shell can
    # be negative, so one should not drop the other frequencies.
    assert b(2, 1) + b(2, 3) - 2 * b(2, 2) == 0
    assert b(3, 1) + b(3, 3) - 2 * b(3, 2) == -6
    assert rooted(1, 3) + rooted(3, 3) - 2 * rooted(2, 3) == 2
    print(f"binomial: {cases} second differences, shell controls 0, -6, total +2")


# Truncated polynomials in z = -x. All coefficients are rational.
K = 10
ONE = [F(1)] + [F(0)] * K


def product(f, g):
    return [sum(f[j] * g[k - j] for j in range(k + 1)) for k in range(K + 1)]


def quotient(f, g):
    out = []
    for k in range(K + 1):
        out.append((f[k] - sum(out[j] * g[k - j] for j in range(k))) / g[0])
    return out


def dlog(f):
    return quotient([k * f[k] for k in range(1, K + 1)] + [F(0)], f)[:K]


def sinh_ratio(t):
    # u(-z) from its derivative integral, then sinh(t sqrt(u)/2)/(t sqrt(u)/2).
    u = [F(0)] + [-F(factorial(k - 1)**2, k * factorial(2 * k - 1))
                  for k in range(1, K + 1)]
    out, power = ONE.copy(), ONE
    for k in range(1, K + 1):
        power = product(power, u)
        coeff = (t * t / 4)**k / factorial(2 * k + 1)
        out = [a + coeff * b for a, b in zip(out, power)]
    return out


def verify_taylor():
    for a, b in [(F(1, 5), F(2, 3)), (F(5, 2), F(11, 3)),
                 (F(1), F(32)), (F(2), F(8))]:
        m, c = (a + b) / 2, abs(a - b) / 2
        ya, yb, ym, yc = map(sinh_ratio, (a, b, m, c))
        ratio = quotient(product(yc, yc), product(ym, ym))
        ratio = [(c / m)**2 * v for v in ratio]
        complement = [t - r for t, r in zip(ONE, ratio)]
        assert all(v > 0 for v in dlog(ratio))
        assert all(v > 0 for v in ratio)
        hprime = [-v / 2 for v in dlog(complement)]
        assert hprime == [z - (x + y) / 2 for x, y, z in
                          zip(dlog(ya), dlog(yb), dlog(ym))]
        assert hprime[0] == (a - b)**2 / 96
        assert all(v > 0 for v in hprime)
    print(f"Taylor: 4 rational period pairs, exact log R and H signs through order {K}")


def verify_flux():
    # a=1, b=3 gives H(x)=log((x+4)/(x+3))/2. The untwisted triangle
    # has spectrum 0,3,3 and one negative edge changes it to 1,1,4.
    def g(q, x):
        return F(factorial(q - 1), 2) * (F(1, (x + 3)**q) - F(1, (x + 4)**q))

    def w(j):
        return 2**j + 2 * (-1)**j - ((-2)**j + 2)

    assert [w(j) for j in range(4)] == [0, 0, 0, 12]
    for q in range(1, 7):
        exact = g(q, 0) + 2 * g(q, 3) - 2 * g(q, 1) - g(q, 4)
        partial = F(0)
        for j in range(49):
            partial += w(j) * g(q + j, 2) / factorial(j)
            assert 0 <= exact - partial <= 6 * g(q, -1) * F(2, 3)**(j + 1)
        assert exact > 12 * g(q + 3, 2) / factorial(3) > 0
    print("flux: 6 derivative signs + 294 exact tail bounds on a signed triangle")


def verify_affinity():
    def matmul(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)]
                for i in range(2)]

    mats = [[[1, 0], [0, 1]]]
    for _ in range(8):
        mats.append(matmul(mats[-1], [[4, 1], [1, 2]]))
    za, zb, zm = [D(sum(mats[t][i][i] for i in range(2))) for t in (2, 8, 5)]

    def gaussian(x, t):
        r = (x + 2 - (x * (x + 4)).sqrt()) / 2
        return r.sqrt()**t / (1 - r**t)

    with localcontext() as ctx:
        ctx.prec = 70
        g = [gaussian(x, 5) / (gaussian(x, 2) * gaussian(x, 8)).sqrt()
             for x in (D("0.5"), D(3))]
        cross = [sum(mats[1][i][j] * mats[4][i][j] for j in range(2))
                 for i in range(2)]
        assert cross == [mats[5][i][i] for i in range(2)]
        aff = zm / (za * zb).sqrt()
        direct = sum(cross[i] * g[i] for i in range(2)) / (za * zb).sqrt()
        cond = sum(mats[5][i][i] * g[i] for i in range(2)) / zm
        assert abs(direct - aff * cond) < D("1e-67")
        assert 0 < direct < aff < 1
        print(f"affinity (70 digit check): original {aff:.12f}, augmented {direct:.12f}")


def verify_lean():
    source = (HERE / "PathTrace.lean").read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit|unsafe|native_decide)\b", source)
    assert re.findall(r"(?m)^import (.*)$", source) == ["Std"]
    version = subprocess.check_output(["lean", "--version"], cwd=HERE, text=True)
    assert "version 4.32.0," in version
    print(version.strip())
    result = subprocess.run(["lean", "-DwarningAsError=true", "PathTrace.lean"],
                            cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True)
    print(result.stdout, end="")
    result.check_returncode()
    rows = re.findall(r"'PathTrace\.(\w+)' depends on axioms: \[([^\]]*)\]", result.stdout)
    targets = {"lazy_step", "bridge", "both_sum", "convex", "sharp", "equality_iff"}
    assert {name for name, _ in rows} == targets
    assert len(rows) == len(targets)
    for _, names in rows:
        assert {x.strip() for x in names.split(",")} <= {
            "propext", "Quot.sound", "Classical.choice"}
    print("Lean: all six exports audited, no extra axioms")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain assertions.")
    verify_discrete()
    verify_binomial()
    verify_taylor()
    verify_flux()
    verify_affinity()
    verify_lean()
