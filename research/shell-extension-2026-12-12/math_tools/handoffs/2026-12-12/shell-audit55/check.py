"""Independent exact checks for shell-audit55. Python standard library only."""

from collections import Counter
from fractions import Fraction as R
from itertools import combinations, permutations, product
from random import Random


class Q(tuple):
    """Integer quaternion."""

    def __new__(cls, *coefficients):
        return tuple.__new__(cls, coefficients)

    def __add__(x, y):
        return Q(*(a + b for a, b in zip(x, y)))

    def __sub__(x, y):
        return Q(*(a - b for a, b in zip(x, y)))

    def __neg__(x):
        return Q(*(-a for a in x))

    def __mul__(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return Q(a * e - b * f - c * g - d * h,
                 a * f + b * e + c * h - d * g,
                 a * g - b * h + c * e + d * f,
                 a * h + b * g - c * f + d * e)

    def bar(x):
        a, b, c, d = x
        return Q(a, -b, -c, -d)

    def n2(x):
        return sum(z * z for z in x)


ZERO = Q(0, 0, 0, 0)
I = range(4)
PAIRS = tuple(combinations(I, 2))
VECTORS = tuple(product(range(3), repeat=4))
LATTICE = range(len(VECTORS))
E = tuple(VECTORS.index(tuple(int(i == j) for j in I)) for i in I)
PLUS = tuple(tuple(VECTORS.index(tuple((a + b) % 3 for a, b in zip(v, w)))
                   for w in VECTORS) for v in VECTORS)
NEG = tuple(VECTORS.index(tuple(-a % 3 for a in v)) for v in VECTORS)


def shift(x, v):
    return PLUS[x][v]


def back(x, v):
    return PLUS[x][NEG[v]]


def add(*fields):
    return [sum(values, ZERO) for values in zip(*fields)]


def sub(f, g):
    return [a - b for a, b in zip(f, g)]


def inner(f, g):
    return sum((a.bar() * b)[0] for a, b in zip(f, g))


def check_open_paths():
    random = Random(2026121255)
    units = [Q(*(s * int(k == j) for k in I)) for j in I for s in (-1, 1)]
    u = [[random.choice(units) for x in LATTICE] for i in I]

    def d(i, v, f):
        return [u[i][x] * f[shift(x, E[i])] - f[x] * u[i][shift(x, v)]
                for x in LATTICE]

    def ds(i, v, f):
        # v is the endpoint displacement of the input.
        return [u[i][back(x, E[i])].bar() * f[back(x, E[i])]
                - f[x] * u[i][back(shift(x, v), E[i])].bar() for x in LATTICE]

    def li(i, v, f):
        value = [f[x] + f[x] - u[i][x] * f[shift(x, E[i])] * u[i][shift(x, v)].bar()
                 - u[i][back(x, E[i])].bar() * f[back(x, E[i])]
                 * u[i][back(shift(x, v), E[i])] for x in LATTICE]
        assert value == ds(i, shift(v, E[i]), d(i, v, f))
        assert value == d(i, back(v, E[i]), ds(i, v, f))
        dd = d(i, shift(v, E[i]), d(i, v, f))
        assert inner(dd, dd) == inner(value, value)
        return value

    curvature = {(i, j): d(i, E[j], u[j]) for i, j in product(I, repeat=2)}
    b = [add(*(ds(i, shift(E[i], E[j]), curvature[i, j]) for i in I)) for j in I]
    # No stationarity is assumed. Check the radial component alone.
    for j in I:
        for x in LATTICE:
            radial = sum(curvature[i, j][x].n2()
                         + curvature[i, j][back(x, E[i])].n2() for i in I)
            assert 2 * (u[j][x].bar() * b[j][x])[0] == radial

    for i, j, k in combinations(I, 3):
        bianchi = add(*(d(a, shift(E[p], E[q]), curvature[p, q])
                        for a, p, q in ((i, j, k), (j, k, i), (k, i, j))))
        assert not any(z.n2() for z in bianchi)

    def mixed(j, i, v, f):
        direct = sub(d(j, back(v, E[i]), ds(i, v, f)),
                     ds(i, shift(v, E[j]), d(j, v, f)))
        c = [u[j][x] * u[i][back(shift(x, E[j]), E[i])].bar()
             - u[i][back(x, E[i])].bar() * u[j][back(x, E[i])] for x in LATTICE]
        for x in LATTICE:
            xm = back(x, E[i])
            y = shift(xm, E[j])
            assert u[i][xm] * c[x] * u[i][y] == curvature[i, j][xm]
            assert direct[x] == c[x] * f[y] - f[x] * c[shift(x, v)]
        return direct

    h_total = 0
    for p, q in PAIRS:
        v = shift(E[p], E[q])
        f = curvature[p, q]
        lf = add(*(li(i, v, f) for i in I))
        w = add(*(sub(mixed(p, i, shift(E[i], E[q]), curvature[i, q]),
                       mixed(q, i, shift(E[i], E[p]), curvature[i, p])) for i in I))
        assert lf == sub(sub(d(p, E[q], b[q]), d(q, E[p], b[p])), w)
        h = 0
        h_rhs = inner(lf, lf)
        for i, j in product(I, repeat=2):
            di = d(i, v, f)
            dj = d(j, v, f)
            didj = d(i, shift(v, E[j]), dj)
            djdi = d(j, shift(v, E[i]), di)
            comm = sub(didj, djdi)
            for x in LATTICE:
                y = shift(shift(x, E[i]), E[j])
                assert comm[x] == (curvature[i, j][x] * f[y]
                                   - f[x] * curvature[i, j][shift(x, v)])
            h += inner(didj, didj)
            h_rhs += inner(didj, comm) - inner(dj, mixed(j, i, shift(v, E[i]), di))
        assert h == h_rhs
        h_total += h
    assert h_total > 0
    print(f"Open paths and Hessian identity on 3^4 sites, H = {h_total}")


def check_exterior_algebra():
    rows = {}
    for degree in (1, 3):
        for subset in combinations(I, degree):
            rows[subset] = [0] * 24
    for column, (k, ij) in enumerate(product(I, PAIRS)):
        subset = tuple(sorted(set(ij) ^ {k}))
        rows[subset][column] = (-1) ** sum(j < k for j in ij)
    for s, row in rows.items():
        for t, other in rows.items():
            assert sum(a * b for a, b in zip(row, other)) == 3 * int(s == t)
    # Check all coefficients of |a(l⊗n)|² + |b(l⊗n)|² = |l|² |n|².
    coefficients = Counter()
    for row in rows.values():
        for p, q in product(range(24), repeat=2):
            key = (tuple(sorted((p // 6, q // 6))), tuple(sorted((p % 6, q % 6))))
            coefficients[key] += row[p] * row[q]
    assert coefficients == Counter({((k, k), (j, j)): 1 for k in I for j in range(6)})
    print("Joint alternating and contraction projection, 8 orthogonal rows of norm² 3")


def check_frames():
    # Relative signs of the three coordinate directions at the common corner.
    counts = Counter()
    for i, j, k in permutations(I, 3):
        tri = tuple(sorted((i, j, k)))
        missing = next(t for t in I if t not in tri)
        for mask in ((1 << i) | (1 << j), (1 << k) | (1 << missing)):
            counts[mask, tri] += 1
    two = tuple(mask for mask in range(16) if mask.bit_count() == 2)
    assert counts == Counter({(mask, tri): 2 for mask in two for tri in combinations(I, 3)})
    assert Counter(frame ^ mask for frame in range(16) for mask in two) == Counter(
        {frame: 6 for frame in range(16)})
    # Each three-factor term really uses the indicated common corner.
    def face(x, a, b):
        return {x, shift(x, E[a]), shift(x, E[b]), shift(shift(x, E[a]), E[b])}
    for i, j, k in permutations(I, 3):
        left = face(E[i], j, k) & face(0, i, j) & face(E[j], i, k)
        right = face(0, j, k) & face(E[k], i, j) & face(0, i, k)
        assert left == {shift(E[i], E[j])}
        assert right == {E[k]}
    print("16 frames, 48 products per frame, no translation term after averaging")


def check_constants():
    c = R(8165, 10000)
    assert c * c > R(2, 3)
    a = R(1, 10**10)
    x, y = R(181, 100), R(49, 100000)
    assert x * x > 4 * c + 192 * R(1, 10**5) * x + 6 * a
    assert y * y > a * (2336 + 12 * x * x)
    assert R(15, 10**6)**2 > 2 * a
    assert (c + 4 * a) * x + 2 * y + R(15, 10**6) < R(148, 100)
    assert R(148, 100)**2 < R(221, 100)
    assert R(44, 9) * (1 - 32 * a) > R(221, 100)**2
    a = R(1, 10**7)
    x, y = R(18073, 10000), R(77, 10000)
    assert x * x > 4 * c + 6 * a
    assert R(11, 10000)**2 > 12 * a
    assert (y - R(11, 10000))**2 > a * (412 + 6 * x * x)
    assert R(45, 100000)**2 > 2 * a
    assert R(71, 100)**2 > R(1, 2)
    assert ((c + 3 * a) * x + R(121, 100) * y + R(45, 100000))**2 < R(221, 100)
    assert R(44, 9) * (1 - 20 * a) > R(221, 100)**2
    assert R(9, 8) > R(12, 11)
    print("Diffuse peak bounds 10^-10 and 10^-7 / sqrt(6), all rational margins verified")

    # Exact margins for WEIGHT.md, with a = sqrt(A).
    a = R(1, 10**4)
    assert 4 * c + 192 * a * 2 + 6 * a**2 < 4
    assert 2336 + 12 * 4 <= 2400
    assert 3**2 * 4 * 2400 < 300**2
    assert 2 * 49 + 4 * 2 + 2 < 110 and 49**2 > 2400
    assert 440 + 12100 * a < 500
    assert 3 * 4 * 6 < 9**2
    assert 1500 + 2 * (9 + 384) == 2286
    assert 450 + 300 == 750
    assert 2286 + 750 < 3200
    assert 8 * c + R(3200, 100) < 40
    assert 40 + R(75, 100) < 41
    assert R(16 * 6, 9) * 10 * 82 < 110**2  # pi² < 10
    assert (2 * 20)**2 * 6 < 100**2
    assert R(100, 8 * 50) == R(1, 4)
    assert R(2, 15) * R(1, 10000 * 16 * 2) > R(1, 1600**2)
    assert R(4 * 4 * 6, 9) == (R(4, 2)**2 * R(2, 3)) * 4
    print("Weighted Kato, chain and walk constants, asymptotic action 2 pi²")


def check_annuli():
    assert 2**2 + R(1, 2**2) == R(17, 4)
    assert 2**4 + R(1, 2**4) == R(257, 16)
    assert (4 - (-4)) == 8
    # Harmonic approximation on the fixed ball, exponents of R.
    sigma = R(1, 100)
    m = R(8, 5)
    walk = m - 4 + 3 * sigma
    exit_error = m - 2 + 2 * sigma
    kernel_error = 4 - 2 * m - 1 + 2 * sigma
    first_moment = m / 2 - 1 + 2 * sigma
    assert max(walk, exit_error, kernel_error, first_moment) == -R(9, 50)
    assert -1 + 2 * sigma + R(3, 8) < -R(1, 8)
    assert -R(1, 8) < -R(9, 200) < -R(1, 25) < -R(1, 50)
    assert R(3, 16) + R(1, 16) == R(1, 4)
    print("Annular factors 17/4 and 257/16, harmonic estimate and barrier exponents")


def check_cone():
    # All sign choices reduce to a subset of coordinates with outer value one.
    vertices = tuple(product((0, 1), repeat=4))

    def move(x, axis, value):
        return x[:axis] + (value,) + x[axis + 1:]

    def is_edge(x, y):
        return sum(a != b for a, b in zip(x, y)) == 1

    def on_shell(x, axes):
        return any(x[k] == 1 for k in axes)

    paths = 0
    sweeps = 0
    for mask in range(1, 16):
        active = tuple(i for i in I if mask & (1 << i))
        shell = [x for x in vertices if on_shell(x, active)]
        for x, y in product(shell, repeat=2):
            k = next(i for i in active if y[i])
            z = x
            length = 0
            for i in (k,) + tuple(i for i in I if i != k):
                if z[i] == y[i]:
                    continue
                zz = move(z, i, y[i])
                assert any(z[j] and zz[j] for j in active)
                z = zz
                length += 1
            assert z == y and length <= 4
            paths += 1
            if not is_edge(x, y):
                continue
            for i in active:
                xx, yy = move(x, i, 1), move(y, i, 1)
                if xx == yy or (x, y) == (xx, yy):
                    continue
                assert is_edge(x, xx) and is_edge(y, yy) and is_edge(xx, yy)
                assert any(x[k] and y[k] and xx[k] and yy[k] for k in active)
                sweeps += 1
    c0 = 2**10 * 1001**2
    assert 4 * (1 + 5 * 3) * 4 * 4 == 2**10
    assert R(32, 1000) < 1
    assert 3 * R(5, 4) <= 4
    assert R(1, 4) + 32 + R(3, 2) <= 34
    assert 8 * 2**16 * 4**3 // 4 == 2**23
    constant = 3 * 24 * 69**4 * 2**23 * c0**2
    print(f"Cone paths {paths}, sweeps {sweeps}, one admissible C = {constant}")


if __name__ == "__main__":
    check_open_paths()
    check_exterior_algebra()
    check_frames()
    check_constants()
    check_annuli()
    check_cone()

