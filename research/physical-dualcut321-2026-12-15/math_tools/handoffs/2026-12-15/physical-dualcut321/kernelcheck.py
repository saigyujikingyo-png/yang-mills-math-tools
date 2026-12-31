"""Finite independent checks. Run python3 -IB kernelcheck.py."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
import re


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def matvec(a, x):
    return [dot(row, x) for row in a]


def multiply(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def submatrix(a, u):
    return [[a[i][j] for j in u] for i in u]


def inverse_det(a):
    """Exact elimination for positive semidefinite Gram matrices."""
    n = len(a)
    rows = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(a)]
    det = F(1)
    for i in range(n):
        p = rows[i][i]
        if not p:
            return None, F(0)
        assert p > 0
        det *= p
        rows[i] = [x / p for x in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                multiplier = rows[j][i]
                rows[j] = [x - multiplier * y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows], det


def ising(width, steps, z):
    n = 1 << width

    def spins(i):
        return width - (i ^ ((2 * i) % n + (i >> (width - 1)))).bit_count()

    a = [[z ** (spins(i) + width - (i ^ j).bit_count()) for j in range(n)]
         for i in range(n)]
    b = a
    for _ in range(steps - 1):
        b = multiply(b, a)
    return tr(b)


def geometry():
    for z in range(1, 10):
        f1, f2, f4 = [ising(4, t, z) for t in (1, 2, 4)]
        g2, g3, g4, g6, g8 = [ising(2, t, z) for t in (2, 3, 4, 6, 8)]
        assert f2 == g4 and g2 <= f1 and f4 <= g8 and g3**2 <= g2 * g4
        assert f4 * f1**2 >= f2**3 and f1 * g6 >= f2**2
        x = F(f1**2, f2)
        # Arbitrary common positive factor raised to the planar area.
        for u in (F(3, 5), F(5, 2)):
            a, b = f1 * u**4, f2 * u**8
            assert a * a / b == x
            assert (a / b)**3 * (g3 * u**6)**2 == F(f1, f2)**3 * g3**2
            assert (a / b)**3 * g6 * u**12 - x == F(f1, f2)**3 * g6 - x
    print("integer Ising rectangles and common calibration", 9)


def scalar():
    count = 0
    for q in range(1, 17):
        for p in range(81):
            u = F(p, q)
            s = u * u
            a = s**2 - s
            r = s * (u - 1)**2
            assert a + r == 2 * (s**2 - u**3)
            assert 2 * (s**2 - 2 * s**2 / (1+s)) == a + s * (s-1)**2 / (1+s)
            assert r <= s * (s-1)**2 / (1+s) <= 2*r
            assert a + s * (s-1)**2 == s**3 - s**2
            assert s**4 - s**2 == 2 * (s**3 - s**2) + s**2 * (s-1)**2
            assert s**2 <= 4*s + 4*r
            if s >= F(3, 4):
                assert (s-1)**2 <= 5*r
            else:
                assert s <= 56*r
            assert u**4 - 3*u**2 + 2*u == u*(u-1)**2*(u+2)
            assert u**32 - 31*u**2 + 30*u == u*(u-1)**2*sum(
                (30-k)*u**k for k in range(30))
            count += 1
    print("rational scalar points", count)


def walsh(j, x):
    return (-1)**((j & x).bit_count())


def kernel(s, power, rank):
    n = len(s)
    w = [v**power for v in s[:rank]]
    row0 = [sum(w[j] * walsh(j, x) for j in range(rank))/n for x in range(n)]
    assert min(row0) >= 0
    return [[row0[x ^ y] for x in range(n)] for y in range(n)]


def rank_trial(columns, points, inv, strong, raw, r):
    """Use projected strong vectors first, then complete inside their column space."""
    n = len(raw)
    f = [columns[i] for i in points]
    vectors = []
    for j in strong:
        e = [walsh(j, x) for x in range(n)]
        vectors.append(matvec(list(zip(*f)), matvec(inv, matvec(f, e))))
    basis = []
    overlap = F(0)
    for x in vectors + f:
        for y in basis:
            a = dot(x, y) / dot(y, y)
            x = [xi - a * yi for xi, yi in zip(x, y)]
        if dot(x, x):
            basis.append(x)
            overlap += dot(x, matvec(raw, x))/dot(x, x)
        if len(basis) == r:
            break
    assert len(basis) == r
    return tr(multiply(raw, raw)) + F(r, 2) - F(3, 2)*overlap


def check_columns(roots, rank, b, m):
    """Selected point sets vs selected spectral sets, with exact rational weights."""
    s = [u*u for u in roots]
    n = len(s)
    h = sum(x*x for x in s)
    dh = h - sum(u**3 for u in roots)
    tau = sum(s[rank:])
    assert sum(s) <= h and h * F(2, 3)**(2*m) <= 1+b
    nearest = int(h + F(1, 2))
    l = min(rank, nearest + b)
    a = {j for j in range(rank) if s[j] >= F(3, 4)}
    weak = {j for j in range(rank) if s[j] <= F(1, 2)}
    r = h - 2 * sum(v*v/(1+v) for v in s)
    r0 = h - 2 * sum(v*v/(1+v) for v in s[:rank])
    w = sum(v**3 for v in s) - h
    uh = h - 2*h*h/(2*h+w)
    assert dh <= r <= 2*dh and r <= r0 <= r+2*tau
    assert r <= uh <= w/2
    raw = kernel(s, 1, n)
    assert multiply(raw, raw) == kernel(s, 2, n)
    assert tr(multiply(multiply(raw, raw), raw))-h == w
    if rank == n//2:
        # Actual averaging over the group generated by a half-period permutation.
        assert kernel(s, 1, rank) == [[(raw[i][j]+raw[i ^ 4][j])/2
                                       for j in range(n)] for i in range(n)]
    powers = [kernel(s, 2*m+j, rank) for j in range(3)]
    columns = kernel(s, m, rank)
    assert multiply(columns, columns) == powers[0]
    normal, omitted, pairs = F(0), F(0), F(0)
    z0, z1 = F(0), F(0)
    for subset in combinations(range(rank), l):
        weight = prod(s[k]**(2*m) for k in subset)
        tilted = weight * prod(1+s[k] for k in subset)
        z0 += tilted
        z1 += tilted * sum(s[k]**2/(1+s[k]) for k in subset)
        missing = len(a.difference(subset))
        normal += weight
        omitted += weight * missing
        pairs += weight * missing * len(weak.intersection(subset))
    assert pairs <= 4*len(a)*F(2, 3)**(2*m)*sum(s[i]**2 for i in weak)*normal
    total, lost, cert, tests = F(0), F(0), F(0), 0
    gram0, gram1, trial_cost = F(0), F(0), F(0)
    for points in combinations(range(n), l):
        g0, g1, g2 = [submatrix(k, points) for k in powers]
        inv, det = inverse_det(g0)
        if not det:
            continue
        plus = [[x+y for x, y in zip(r1, r2)] for r1, r2 in zip(g0, g1)]
        inv_plus, det_plus = inverse_det(plus)
        gain = tr(multiply(inv_plus, g2))
        c = h - 2*gain
        gram0 += det_plus
        gram1 += det_plus * gain
        if l <= nearest:
            trial = h+F(l, 2)-F(3, 2)*tr(multiply(inv, g1))
        else:
            trial = rank_trial(columns, points, inv, a, raw, nearest)
        trial_cost += det * trial
        assert dh <= r <= r0 <= c <= trial
        # Direct overlap of point-column projection with the strong spectrum.
        retained = F(0)
        for j in a:
            coords = [s[j]**m * walsh(j, i) for i in points]
            retained += dot(coords, matvec(inv, coords))/n
        assert 0 <= retained <= len(a)
        lost += det * (len(a)-retained)
        total += det
        cert += det*c
        tests += 1
    # Ordered configurations contribute exactly l! times the subset sum.
    assert total == normal and lost == omitted
    assert (gram0, gram1) == (z0, z1)
    assert dh <= h - 2*z1/z0 <= 400*(dh+tau)
    assert lost <= 200*(dh+tau)*total
    assert cert <= trial_cost <= 400*(dh+tau)*total
    return tests


def columns():
    tests = cases = 0
    for u, v, w, z in ((F(6, 5), F(1), F(9, 10), F(1, 4)),
                       (F(5, 4), F(1), F(4, 5), F(1, 3)),
                       (F(7, 5), F(9, 10), F(2, 3), F(1, 5)),
                       (F(11, 10), F(1), F(1), F(1, 8)),
                       (F(1), F(1), F(1), F(1))):
        roots = [u, v, w, w, z, z, z, z]
        h = sum(r**4 for r in roots)
        for m in range(1, 8):
            if h*F(2, 3)**(2*m) <= 1:
                break
        for rank in (4, 8):
            for b, power in ((0, m), (int(h/2), 1)):
                tests += check_columns(roots, rank, b, power)
                cases += 1
    print("Gram ensemble cases, nonsingular point sets", cases, tests)


def families():
    getcontext().prec = 340
    for large in (True, False):
        for t in map(D, (8, 16, 64, 256, 1024)):
            r = t*t
            count = r**40 if large else t**3
            b = (count+r)/(count+r*r)
            h = b*(count+r)
            d = h-b*b.sqrt()*(count+r*r.sqrt())
            w = b**3*(count+r**3)-h
            u = h*w/(2*h+w)
            e = h*((1+r/count).ln()+(1+r**32/count).ln()
                   -2*(1+r**16*r.sqrt()/count).ln())/2
            assert 0 < d <= u <= w/2 and d <= e
            if large:
                assert abs(d/(r**2/2)-1) < 3/t
                assert abs(w/r**3-1) < 4/r
                assert abs(u/(r**3/2)-1) < 4/r
                assert abs(e/(r**32/2)-1) < 2/r
            else:
                assert abs(h/(t*t)-1) <= 2/t
                assert abs(d/h-1) < 3/t.sqrt()
                assert abs((b*r)**2/h-t/(1+t)) < D("1e-320")
        if large:
            assert abs(e/d**16/D(2)**15-1) < D("0.04")
            assert abs(e/(w**(D(32)/3)/2)-1) < D("0.0001")
    print("positive volume families", 10)


def links():
    path = Path(__file__).with_name("Kernel.md")
    refs = re.findall(r'\]\(([^)]+\.md)\)', path.read_text())
    assert len(refs) >= 8
    for ref in refs:
        assert (path.parent / ref).is_file(), ref
    print("local references", len(refs))


if __name__ == "__main__":
    scalar()
    geometry()
    columns()
    families()
    links()
    print("OK")
