"""Exact finite checks for MA1–64, using only Python's standard library.

python3 -I -B check.py
python3 -I -B check.py --links  # also check the companion note in its source tree

The finite Ising torus checks the cuts, seams and multiplicities, not a
continuum Wilson history. No file is read in the default mode.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, gcd
from pathlib import Path
import re
import sys


def curvature_ratio():
    """Expand the six times independently. The input variable is exp(z)."""
    d = {64: 1, 8: -9, 1: 8}
    d_square = Counter()
    for j, a in d.items():
        for k, b in d.items():
            d_square[j + k - 1] += a * b
    assert d_square == {127: 1, 71: -18, 64: 16, 15: 81, 8: -144, 1: 64}
    for order in (0, 1):
        assert sum(a * j**order for j, a in d.items()) == 0
    assert sum(a * j**2 for j, a in d.items()) == 3528
    for order in range(4):
        assert sum(a * j**order for j, a in d_square.items()) == 0
    assert sum(a * j**4 for j, a in d_square.items()) == factorial(4) * 1764**2

    def compute(rows):
        z = {j: sum(mult * b**j for mult, b in rows) for j in d_square}
        s1 = sum(a * z[j] for j, a in d.items())
        s2 = sum(a * z[j] for j, a in d_square.items())
        assert s1 == sum(m * (b**64 - 9 * b**8 + 8 * b) for m, b in rows)
        assert s2 == sum(m * (b**64 - 9 * b**8 + 8 * b)**2 / b for m, b in rows)
        assert 0 < s1**2 <= s2 * z[1]
        neff = min(sum(m for m, _ in rows), s1**2 / s2)
        return s1, s2, neff

    last = None
    for k in (256, 1024, 4096, 16384):
        n = k**2
        rows = [(n**2, 1 + F(e, k)) for e in (-1, 1)]
        s1, s2, neff = compute(rows)
        a, b, c = s1 / n, s2 / n, neff / n
        assert 3500 < a < 3600
        assert n < c <= 2 * n
        if last:
            assert 0 < a - 3528 < last[0] - 3528
            assert b < last[1] / 8 and c > 8 * last[2]
        last = a, b, c
        # An extra separated cluster leaves a restricted band much larger.
        all1, all2, all_eff = compute(rows + [(n, F(17, 16))])
        assert s1 > all1 / 2 and all2 > 1000 * n
        assert all_eff < 20000 * n
    assert neff > 10000 * all_eff
    return neff // n, all_eff // n


def matrix_product(a, b):
    columns = list(zip(*b))
    assert len(a[0]) == len(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def power(a, k):
    assert k > 0
    result = a
    for _ in range(k - 1):
        result = matrix_product(result, a)
    return result


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def subtract(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def hs_square(a):
    return sum(x * x for row in a for x in row)


def diagonal(v):
    return [[x if i == j else 0 for j in range(len(v))] for i, x in enumerate(v)]


def det(a):
    if not a:
        return 1
    return sum((-1)**i * x * det([row[:i] + row[i + 1:] for row in a[1:]])
               for i, x in enumerate(a[0]))


def assert_psd(a):
    assert a == [list(row) for row in zip(*a)]
    for k in range(1, len(a) + 1):
        for idx in combinations(range(len(a)), k):
            assert det([[a[i][j] for j in idx] for i in idx]) >= 0


def projection():
    """Check the two separate nonnegative terms, with nonzero commutator."""
    d = [[F(3, 5), F(1, 5), 0], [F(1, 5), F(3, 5), 0], [0, 0, 1]]
    assert_psd(d)
    assert_psd(subtract(diagonal([1, 1, 1]), d))
    w = diagonal([F(1, 2), 2, 3])
    dw = matrix_product(d, w)
    defect = trace(matrix_product(subtract(d, power(d, 2)), power(w, 2)))
    comm = hs_square(subtract(dw, matrix_product(w, d))) / 2
    assert defect > 0 and comm > 0
    assert defect + comm == trace(matrix_product(d, power(w, 2))) - trace(power(dw, 2))
    # The trace defect after restriction includes both sides of the cut.
    p = diagonal([0, 1, 1])
    a = matrix_product(p, matrix_product(d, p))
    pd = matrix_product(p, d)
    cross = hs_square(subtract(pd, a))
    assert cross == F(1, 25)
    assert trace(subtract(a, power(a, 2))) == (
        trace(matrix_product(p, subtract(d, power(d, 2)))) + cross)
    for k in range(2, 7):
        assert trace(subtract(a, power(a, k))) <= (k - 1) * trace(subtract(a, power(a, 2)))


def rotate(state, width, shift):
    """At coordinate j read the old bit at j + shift."""
    offset = shift % width
    mask = (1 << width) - 1
    return ((state >> offset) | (state << (width - offset))) & mask


@lru_cache(maxsize=None)
def transfer(width):
    """Weight 2 for equal neighbours and 1 otherwise, periodic along a row.

    T = D V is diagonally similar to sqrt(D) V sqrt(D).  The mark selects
    both rows with the same diagonal projection, so all cuts are exact.
    """
    size = 1 << width
    h = [width - (r ^ rotate(r, width, 1)).bit_count() for r in range(size)]
    return [[1 << (h[i] + width - (i ^ j).bit_count()) for j in range(size)]
            for i in range(size)]


def marked(t, width, starts):
    """All four vertices of each indicated ordinary plaquette have spin +."""
    mask = 0
    for site in starts:
        assert site + 1 < width
        mask |= 3 << site
    return [[x if (i & j & mask) == mask else 0 for j, x in enumerate(row)]
            for i, row in enumerate(t)]


def twisted_trace(a, width, shift):
    return sum(row[rotate(i, width, -shift)] for i, row in enumerate(a))


def direct_torus(width, height, shift):
    """Enumerate all assignments on the skew torus, with no matrix cuts."""
    total = 0
    sites = width * height

    def loc(x, t):
        return (t % height) * width + ((x - (t // height) * shift) % width)

    edges = [(loc(x, t), loc(x + dx, t + dt))
             for x in range(width) for t in range(height)
             for dx, dt in ((1, 0), (0, 1))]
    mark = {loc(x, t) for x in (0, 1) for t in (0, 1)}
    required = sum(1 << j for j in mark)
    for bits in range(1 << sites):
        if bits & required == required:
            equal = sum(((bits >> i) ^ (bits >> j)) & 1 == 0 for i, j in edges)
            total += 1 << equal
    return total


def cover_trace(width, height, shift):
    """Cut on the other axis after reducing the shift to lowest terms."""
    pitch = gcd(width, shift)
    order = width // pitch
    a = shift // pitch
    inverse = pow(a, -1, order) if order > 1 else 0
    seam = inverse * height
    size = height * order
    if pitch == 1:
        # The two columns of the plaquette now straddle the closure.
        value = 0
        for i in range(1 << size):
            j = rotate(i, size, -seam)
            if (i & j & 3) != 3:
                continue
            exponent = 2 * size - (i ^ j).bit_count() - (i ^ rotate(i, size, 1)).bit_count()
            value += 1 << exponent
        return value
    w = transfer(size)
    k = marked(w, size, [0])
    return twisted_trace(matrix_product(k, power(w, pitch - 1)), size, seam)


def torus_checks():
    width, height = 6, 2
    w = transfer(width)
    k = marked(w, width, [0])
    current = matrix_product(k, w)
    values = []
    projected = []
    # Fourier character plus its conjugate, integer on the 6-cycle.
    twice_cos = [2, 1, -1, -2, -1, 1]
    for t in range(2, 9):
        vals = [twisted_trace(current, width, shift) for shift in range(width)]
        if t == height:
            values = vals
            for shift, val in enumerate(values):
                assert val == direct_torus(width, height, shift)
                assert val == cover_trace(width, height, shift)
            assert vals[1] == vals[5] and vals[2] == vals[4]
        projected.append([sum(twice_cos[f * shift % width] * z
                              for shift, z in enumerate(vals)) for f in range(width)])
        assert projected[-1][1] == 2 * (vals[0] - vals[3] - vals[2] + vals[1])
        assert min(projected[-1]) >= 0
        if t < 8:
            current = matrix_product(current, w)
    # Each genuine momentum projection has positive short-axis moments.
    for f in range(width):
        for offset in range(3):
            assert_psd([[projected[offset + i + j][f] for j in range(3)] for i in range(3)])
    assert projected[0][1] > 0

    # A period T=3 has one marked step between two free steps.
    for short in (2, 3, 4):
        w = transfer(short)
        k = marked(w, short, [0])
        c = matrix_product(w, matrix_product(k, w))
        for copies in (1, 2):
            long = 3 * copies
            t = transfer(long)
            repeated = marked(t, long, range(0, long, 3))
            assert trace(power(c, copies)) == trace(matrix_product(repeated, power(t, short - 1)))
        # MA23 on the same section without subtracting a large baseline.
        z = {j: trace(power(w, j)) for j in range(2, 10)}
        h = {j: trace(matrix_product(k, power(w, j - 1))) for j in range(2, 10)}
        for u, v in ((3, 4), (3, 6), (5, 7)):
            diff = (h[v] - h[u])**2
            assert 0 < diff <= h[u] * (z[2*v-u] - 2*z[v] + z[u])
    return values, projected[0][1]


def mobius_table(limit):
    result = {1: 1}
    for j in range(2, limit + 1):
        result[j] = -sum(result[i] for i in range(1, j) if j % i == 0)
    return result


def primitive_tests():
    mu = mobius_table(80)
    assert 3 * (F(1, 2**8) + F(1, 7 * 2**7)) < 1
    for b in (-1, 1):
        for k in range(1, 5):
            exponent = 6 * k - 1

            def scaled(y, j):
                return (2 * y**exponent + b * max(0, y - j)**exponent) / F(j**(8 * k))

            for y in (F(1, 3), F(1), F(3, 2), F(5), F(37, 2), F(120)):
                base = scaled(y, 1)
                terms = [mu[j] * scaled(y, j) for j in mu]
                assert base > sum(abs(x) for x in terms[1:])
                assert sum(terms) > 0
                # Truncate by the product, as in the absolutely convergent inversion.
                series = 0
                for i in mu:
                    for j in range(1, len(mu) // i + 1):
                        series += mu[j] * scaled(y, i * j)
                assert series == base
                for j in (2, 3, 7, 9):
                    assert j * scaled(j*y, 1) >= base / j**(2*k)
    return len(mu)


def exp_bounds(t, n=22):
    """Consecutive Taylor polynomials bracket exp(-t) for t>0."""
    assert t > 0 and n % 2 == 0
    upper = sum((-t)**j / factorial(j) for j in range(n + 1))
    lower = upper - t**(n + 1) / factorial(n + 1)
    assert 0 < lower < upper
    return lower, upper


def quantiles():
    # MA30/31 imply the pointwise square estimate before averaging.
    for r in (F(1001, 1000), F(5, 4), F(2), F(7)):
        for m in range(13):
            a = F(13, 7)
            b = a * (1/r + (r - 1/r) * F(m, 12))
            assert r * (a-b)**2 <= (r-1)**2 * a * b
            if m in (0, 12):
                assert r * (a-b)**2 == (r-1)**2 * a * b
        for v in (F(1), F(4, 5), F(2, 7)):
            w = F(1, 3)
            lhs = ((r*r + 1)*(v-w)**2 / (r-1)**2 - v*v - w*w) / 2
            assert lhs == r*(v-r*w)*(v-w/r) / (r-1)**2

    # MA38: identify a common rank strictly inside the jump by rational bounds.
    t, t1, tau = F(2), F(2001, 1000), F(1)
    r = (t1 - tau) / (t - tau)
    old, new = exp_bounds(t), exp_bounds(t1)
    assert old[0] > new[1]
    lo = F(1, 8) + new[1] / 16
    hi = F(1, 8) + old[0] / 16
    rank = (lo + hi) / 2
    assert lo < rank < hi < F(1, 4)
    delta = 4 / tau**3
    for sign in (-1, 0, 1):
        x, y = sign / t**3, sign / t1**3
        assert (delta - x) / r <= delta - y <= r * (delta - x)
    assert delta > r * (delta - 1 / t**3)
    # Uniform constants used for the scalar estimates, independent of rank.
    assert F(7, 2) * F(27, 256) / 4 <= F(1, 8)
    assert F(7, 2) * F(27, 256) < 3
    return delta - r * (delta - 1 / t**3)


def divisor_tail():
    """Inversion of the uniform primitive on [1,2], whose first moment is 3/2."""
    def window(r, end):
        return sum(max(0, min(2, F(end, j)) - max(1, F(r, j))) * F(1, j*j)
                   for j in range(1, end + 1))

    previous = 0
    for r in (8, 16, 32, 64, 128, 256, 512):
        relative = r * window(r, 2*r)
        fixed = r**2 * window(r, r + 1)
        assert abs(relative - F(3, 4)) < F(4, r)
        assert fixed == sum(F(r*r, j**3) for j in range(r//2 + 1, r + 1))
        assert previous < fixed < F(3, 2)
        assert F(3, 2) - fixed < F(8, r)
        previous = fixed
    # One and two derivatives of the truncated divisor transform.
    for q in (F(1, 3), F(9, 10), F(47, 48)):
        for stop in (2, 11, 37):
            d1 = sum(F(j, j*j) * q**j for j in range(1, stop + 1))
            d2 = sum(F(j*j, j*j) * q**j for j in range(1, stop + 1))
            assert d1 == sum(q**j/j for j in range(1, stop + 1))
            assert d2 == q * (1 - q**stop) / (1-q)


def orbit_and_diagonal():
    """Every mirror pairs the signed permutation orbit across its plane."""
    orbit = {tuple(e*x for e, x in zip(signs, order))
             for signs in product((-1, 1), repeat=4)
             for order in permutations((4, 8, 12, 16))}
    assert len(orbit) == 384
    normals = []
    for i in range(4):
        normals.append(tuple(int(k == i) for k in range(4)))
        for j in range(i):
            for e in (-1, 1):
                normals.append(tuple(int(k == i) + e*int(k == j) for k in range(4)))
    for axis in normals:
        norm = sum(x*x for x in axis)
        for z in orbit:
            dot = sum(x*y for x, y in zip(z, axis))
            assert abs(dot) >= 4 and 2*dot % norm == 0
            reflected = tuple(x - (2*dot//norm)*y for x, y in zip(z, axis))
            assert reflected in orbit

    # A true tilted torus with u=t+x, v=x-t. There are 4 slices and 2
    # vertices per slice. Each adjacent pair forms a complete bipartite graph.
    def weight(r, s):
        return 1 << sum(((r >> i) ^ (s >> j)) & 1 == 0
                        for i in (0, 1) for j in (0, 1))

    one = [[weight(i, j) for j in range(4)] for i in range(4)]
    w = power(one, 2)
    k = matrix_product(matrix_product(one, diagonal([0, 1, 0, 1])), one)
    assert_psd(w)
    assert_psd(k)
    base, mark = 0, 0

    def site(t, x):
        return 4 * (t % 2) + ((x - 2*(t//2)) % 4)

    edges = [(site(t, x), site(t+dt, x+dx)) for t in range(2) for x in range(4)
             for dt, dx in ((1, 0), (0, 1))]
    # Marks at (u,v)=(1,1),(3,1), i.e. (t,x)=(0,1),(1,2).
    mask = (1 << site(0, 1)) | (1 << site(1, 2))
    for state in range(256):
        value = 1 << sum(((state >> i) ^ (state >> j)) & 1 == 0 for i, j in edges)
        base += value
        if state & mask == mask:
            mark += value
    assert base == trace(power(w, 2)) and mark == trace(power(k, 2))
    assert 0 < mark < base
    return base, mark


def radial():
    for n, width, v, q, angle in ((35, 3, F(1, 3), 60, F(7, 12)),
                                  (16, 2, F(-2, 3), 15, F(2, 5))):
        t1 = F(n*width, 2*q)
        s1, u1 = t1 + v, 2*t1 + v
        x1 = q*u1/n
        assert x1*n - q*u1 == 0 and x1*n - q*v == n*width
        assert (q*angle).denominator == 1
        assert 2*x1*t1 == width*u1
        assert t1 + s1 == u1 and s1-t1 == v
    # D13–14, including the sign of the pole under the diagonal map.
    for z in (F(0), F(1, 3), F(5, 2), F(3)):
        w = (z-1)/(z+1)
        assert z**2/(1+z**2)**2 == F(1, 4) - w**2/(1+w**2)**2
    # Unshifted density da/(768*pi) transforms to t^(-6) by both kernels.
    assert F(8, 3) * F(2, 5) * F(factorial(6), 768) == 1
    assert F(32, 768) * 4 * factorial(3) == 1
    assert F(8, 3) * factorial(4) == 64 == 32 * factorial(2)
    # Third derivative of (sqrt(u)-1)^6/sqrt(u), powers in sqrt(u).
    got = Counter()
    for j in range(7):
        got[j-7] += comb(6, j)*(-1)**(6-j)*F((j-1)*(j-3)*(j-5), 8)
    expected = {-(2*k+1): (-1)**k*comb(3, k)*F(15, 8) for k in range(4)}
    assert {p: c for p, c in got.items() if c} == expected


def allocation():
    """An abstract likelihood-ratio ordered table, separate from MA38."""
    w = ((4, 8, 12, 16), (16, 12, 8, 4), (27, 9, 3, 1))
    pairs = list(combinations(range(3), 2))

    def upper(i, j, amount):
        result = 0
        for x, y in zip(w[i], w[j]):
            result += min(amount, x) * F(y, x)
            amount = max(0, amount - x)
        return result

    def interval(i, j, amount):
        return 40 - upper(i, j, 40-amount), upper(i, j, amount)

    for i, j in pairs:
        ratios = [F(v, u) for u, v in zip(w[i], w[j])]
        assert all(a>b for a, b in zip(ratios, ratios[1:]))
    for k in product(range(5), repeat=4):
        obs = [sum(F(x*y, 4) for x, y in zip(k, row)) for row in w]
        for i, j in pairs:
            lo, hi = interval(i, j, obs[i])
            assert lo <= obs[j] <= hi

    obs = (3, 7, 3)
    for i, j in pairs:
        lo, hi = interval(i, j, obs[i])
        assert lo < obs[j] < hi
    a = (-1, 1, -1)
    def score(v):
        return sum(i*j for i, j in zip(a, v))
    support = sum(max(0, score(col)) for col in zip(*w))
    assert score(obs) == 1 and support == 0


def mass_squares():
    count = 0
    for b in range(2, 14):
        for k in range(1, b):
            for d in range(1, 8):
                if gcd(k, b) != 1 or gcd(d, b) != 1:
                    continue
                q = next(j for j in range(1000, 1000+b*d) if j % d == (k*j+1) % b == 0)
                a = (k*q+1)//b
                assert a*b - k*q == 1 and gcd(a, q) == 1
                t, s, beta = F(5, 2), F(1, 7), F(1, d)
                length = b*q*s
                assert F(a, q) == F(k, b) + s/length
                col = (t, a*length/q, beta)
                old = (0, length, 0)
                pure = tuple(q*u - a*v - (q//d)*w for u, v, w in zip(col, old, (0, 0, 1)))
                mixed = tuple(b*u-k*v for u, v in zip(col, old))
                assert pure == (q*t, 0, 0) and mixed == (b*t, length/q, b*beta)
                assert (q*t/length)**2 * (length/q)**2 / ((length/q)**2 + (b*t)**2) == (
                    t**2 / (b*b*(t*t+s*s)))
                count += 1
    # Invert a positive primitive supported at a=1. All masses are exact.
    mu = mobius_table(80)
    for j in mu:
        original = F(1, j**6)
        recovered = sum(F(mu[d], d**6) * F(1, (j//d)**6) for d in mu if j % d == 0)
        assert recovered == int(j == 1)
        assert original * j**4 == F(1, j**2)
        assert original * j**5 == F(1, j)
        # The radial cumulative distribution is proportional to Y (Y^2-a)^(3/2).
        # Square both sides of the scaling identity to stay rational.
        y = F(5*j, 2)
        assert original**2 * y**2 * (y**2 - j**2)**3 == (
            F(1, j**4) * (y/j)**2 * ((y/j)**2-1)**3)
    for m in (4, 16, 64, 256):
        scaled = sum(F(m**5, j**6) for j in range(m+1, 2*m))
        assert 0 < F(31, 160)-scaled <= F(1, m)
        # 1-exp(-u²) >= u²/(1+u²) gives a fixed lower bound in MA64.
        assert sum(F(m, m*m + j*j) for j in range(1, m+1)) >= F(1, 2)
    return count


def links():
    here = Path(__file__).resolve().parent
    content = (here / "README.md").read_text(encoding="utf-8")
    refs = set(re.findall(r"\]\(([^)]+)\)", content))
    for path in refs:
        assert (here / path.split("#")[0]).is_file(), path
    tags = list(map(int, re.findall(r"\\tag\{MA([0-9]+)\}", content)))
    assert tags == list(range(1, 65)), tags
    for opening, closing in ((r"\(", r"\)"), (r"\[", r"\]")):
        assert content.count(opening) == content.count(closing), opening
    print("Local references and MA1–64:", len(refs), "paths")


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks.")
    if sys.argv[1:] not in ([], ["--links"]):
        raise SystemExit("Usage: python3 -I -B check.py [--links]")
    print("MA13–20, floor of effective counts / n, retained and full:", curvature_ratio())
    projection()
    print("MA28–29, projection defect and spectral cut: OK")
    vals, fourier = torus_checks()
    print("MA23, MA30, MA36, 6 x 2 skew torus:", vals)
    print("Twice the frequency-one character sum:", fourier)
    print("MA31–35, MA38, exact marked violation:", quantiles())
    print("MA36–38, primitive density and inversion through divisor:", primitive_tests())
    divisor_tail()
    print("MA39–43, uniform primitive, fixed and relative windows: OK")
    print("MA45, tilted torus, ordinary and marked:", orbit_and_diagonal())
    radial()
    allocation()
    print("MA44–58, tilt, radial constants, Abel inversion and finite allocations: OK")
    print("MA59–64, divisor inversion and exact grids:", mass_squares())
    if "--links" in sys.argv:
        links()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
