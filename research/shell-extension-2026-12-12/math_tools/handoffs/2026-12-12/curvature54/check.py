"""Integer and rational checks for the two Wilson seam curvature notes."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def move(x, axis, amount=1):
    return tuple(a + (amount if i == axis else 0) for i, a in enumerate(x))


def active(d):
    return Counter({k: v for k, v in d.items() if v})


def boundary(p):
    x, i, j = p
    assert i < j
    return Counter({(x, i): 1, (move(x, i), j): 1,
                    (move(x, j), i): -1, (x, j): -1})


def curl(a):
    c = Counter()
    for (x, i), y in a.items():
        for j in range(len(x)):
            if j == i:
                continue
            low, high = sorted((i, j))
            coeff = y if i == low else -y
            c[x, low, high] += coeff
            c[move(x, j, -1), low, high] -= coeff
    c = active(c)
    for p, y in c.items():
        assert y == dot(a, boundary(p))
    return c


def adjoint(f):
    result = Counter()
    for p, v in f.items():
        for edge, sign in boundary(p).items():
            result[edge] += sign * v
    return active(result)


def dot(a, b):
    return sum(v * b[k] for k, v in a.items())


def lin(x, a, y, b):
    return active({k: x * a[k] + y * b[k] for k in a.keys() | b.keys()})


def lower_atan(x, n=12):
    assert 0 < x < 1 and n % 2 == 0
    return sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(n))


# arctan(1/2)+arctan(1/3)=pi/4, by the tangent addition formula.
PI_LOW = 4 * (lower_atan(Q(1, 2)) + lower_atan(Q(1, 3)))
assert PI_LOW > Q(314, 100)
C_UP = Q(11, 3) / PI_LOW ** 2
SQRT2_LOW = Q(707, 500)
assert SQRT2_LOW ** 2 < 2
ZERO = (0, 0, 0, 0)


def counts(x, y):
    return Counter((abs(x[p]), x[p] * y[p] if x[p] else abs(y[p]))
                   for p in x.keys() | y.keys())


def transported(a, x, direction, dt=1):
    def time_edge(y):
        if dt == 1:
            return a[y, 3]
        assert dt == -1
        return -a[move(y, 3, -1), 3]

    return (time_edge(x) + a[move(x, 3, dt), direction]
            - time_edge(move(x, direction)))


def sum_seam():
    p = ZERO, 0, 3
    b = boundary(p)
    # (9 - Delta_4) B in link coordinates.
    c = b.copy()
    for (x, i), s in b.items():
        for j, k in product(range(4), (-1, 1)):
            c[move(x, j, k), i] += s
    c = active(c)
    assert not (b.keys() & c.keys()) and len(c) == 28
    db, dc = curl(b), curl(c)
    assert counts(db, dc) == {
        (4, 0): 1, (1, -1): 16, (1, -3): 4,
        (0, 1): 116, (0, 2): 4, (0, 4): 4}
    assert dot(dc, dc) == 248 and dot(dc, db) == -28
    baseline = 2 + 20 * (1 - SQRT2_LOW / 2)
    s = Q(1, 12)
    cost = baseline - 28 * s * SQRT2_LOW / 2 + 124 * s ** 2
    assert cost < Q(71, 10)
    assert 3 - Q(71, 10) * C_UP > Q(1, 3)

    # Each coefficient pair corresponds to theta*B + s*C.
    target = [(ZERO, 0, 1), (ZERO, 1, 1), (move(ZERO, 1), 0, 1),
              (move(ZERO, 0), 1, -1)]
    pairs = []
    for x, i, sign in target:
        inner = tuple(sign * a[x, i] for a in (b, c))
        outer = tuple(sign * transported(a, x, i) for a in (b, c))
        pairs.append((inner, outer))
    assert pairs == [((1, 0), (-3, 0)), ((0, 0), (-1, 1)),
                     ((0, 1), (0, -3)), ((0, 0), (-1, 1))]
    mid = [tuple(Q(a + b, 2) for a, b in zip(x, y)) for x, y in pairs]
    assert mid[0] == tuple(map(sum, zip(*mid[1:]))) == (-1, 0)
    print(f"Sum seam: {len(db.keys() | dc.keys())} nontrivial faces, "
          f"action bound {cost} < 71/10, path alignment exact.")


def two_inner_slices():
    e0 = ((0, 0, 0), 0)
    e = Counter({e0: 1})
    de = curl(e)
    a = adjoint(de)
    v = lin(17, a, -1, adjoint(curl(a)))
    phi = lin(17, de, -1, curl(a))
    assert adjoint(phi) == v
    divergence = Counter()
    for (x, i), value in v.items():
        divergence[x] += value
        divergence[move(x, i)] -= value
    assert not active(divergence)
    dv = curl(v)
    norms = dot(v, v), dot(dv, dv), sum(dv[p] ** 2 for p in de)
    assert norms == (2536, 17256, 16900)
    hess = norms[1] - Q(4, 3) * norms[2] + 2 * norms[0]
    assert hess == Q(-616, 3)

    theta = Counter({(ZERO, 0): 1})
    phi = Counter()
    for dt in (-1, 1):
        phi[move(ZERO, 3, dt), 0] = 1
        start = ZERO if dt == 1 else move(ZERO, 3, -1)
        phi[start, 3], phi[move(start, 0), 3] = dt, -dt
        assert transported(phi, ZERO, 0, dt) == 3
    assert counts(curl(theta), curl(phi)) == {(1, 0): 4, (1, -3): 2, (0, 1): 30}
    x = Q(3, 5)
    cos_upper = 1 - x ** 2 / 2 + x ** 4 / 24
    sin_lower = x - x ** 3 / 6
    cos_difference_lower = (-cos_upper + 2 * SQRT2_LOW * sin_lower) / 3
    assert (1 + cos_difference_lower) / 2 > Q(3, 4) ** 2
    cost = Q(16, 3) + 2 * (1 - cos_difference_lower + 15 * Q(1, 50))
    assert cost < Q(149, 20)
    assert 3 - Q(149, 20) * C_UP > Q(1, 5)
    print(f"Two inner slices: Hessian coefficient {hess}, "
          f"action bound {cost} < 149/20, radius > 3/4.")


def determinant(a):
    m = [list(map(Q, row)) for row in a]
    val = Q(1)
    for i in range(len(m)):
        pivot = m[i][i]
        assert pivot > 0
        val *= pivot
        for j in range(i + 1, len(m)):
            factor = m[j][i] / pivot
            m[j] = [b - factor * x for x, b in zip(m[i], m[j])]
    return val


def chart_jacobians():
    # (u,z) -> (X,Y) at u=e0,z=s*e1. The frame for z is parallel.
    samples = 0
    for k in range(2, 12):
        r, s = Q(k * k - 1, k * k + 1), Q(2 * k, k * k + 1)
        assert r ** 2 + s ** 2 == 1
        cols = []
        for is_u, i in product((True, False), range(1, 4)):
            col = []
            for sign in (1, -1):
                if is_u:
                    col.append(-sign * s if i == 1 else Q(0))
                    col.extend(r if j == i else Q(0) for j in range(1, 4))
                else:
                    col.append(-s / r if i == 1 else Q(0))
                    col.extend(sign if j == i else 0 for j in range(1, 4))
            cols.append(col)
        gram = [[sum(x * y for x, y in zip(a, b)) for a in cols] for b in cols]
        assert determinant(gram) == 64 * r ** 2
        # dz=s^2 ds dn, |ds/dr|=r/s, dw=16r^3 dr du.
        assert 8 * r * s ** 2 * r / s / (16 * r ** 3) == s / (2 * r)
        # Antipodal chart at b=s*e1.
        assert 1 + (s / r) ** 2 == 1 / r ** 2
        samples += 1
    print(f"Jacobian: {samples} rational frames, Haar-pair factors 8r and s/(2r).")


def compression():
    # Powers below denote beta^{-x}.
    d, t = Q(5, 12), Q(2, 3)
    cap_mass = 3 * (t - Q(1, 2))
    loss_z, loss_b = 2 * d, 2 * t - 1 + cap_mass
    assert loss_z == loss_b == Q(5, 6)
    score_gradient = (loss_z + 1 - 2 * t) / 2
    assert score_gradient == Q(1, 4)
    assert loss_z - Q(1, 2) > score_gradient
    assert 1 - 2 * d == Q(1, 6)
    radius = Q(1, 512)
    assert 4 - 2 / (1 - radius ** 2) ** 2 - 280 * radius > 1
    assert 4 / (1 - radius ** 2) ** 2 < 5
    # Multinomial consistency with ordered derivatives.
    for r in range(1, 5):
        total = 0
        for k in product(range(r + 1), repeat=4):
            if sum(k) != r:
                continue
            weight = Q(1)
            for m in k:
                weight /= factorial(m)
            total += factorial(r) * weight
        assert total == 4 ** r
    print(f"Compression: squared loss exponent {loss_z}, "
          f"gradient correction exponent {score_gradient}, cluster exponent {1 - 2*d}.")


if __name__ == "__main__":
    sum_seam()
    two_inner_slices()
    chart_jacobians()
    compression()
