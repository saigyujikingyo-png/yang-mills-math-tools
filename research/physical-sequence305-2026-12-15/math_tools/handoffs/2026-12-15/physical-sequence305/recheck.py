"""Finite algebra controls. Run with python3 -IB recheck.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def move(z, axis, sign=1):
    return tuple(x + sign * (j == axis) for j, x in enumerate(z))


def tree(z):
    out = Counter()
    base = (0, 0, 0, 0)
    for j, x in enumerate(z):
        sign = 1 if x > 0 else -1
        for _ in range(abs(x)):
            end = move(base, j, sign)
            out[(min(base, end), j)] += sign
            base = end
    assert base == z
    return out


def strips():
    # V1, formal oriented chains with no evaluation of the field.
    count = 0
    for z in product(range(-2, 3), repeat=4):
        for i in range(4):
            loop = tree(z)
            loop[(z, i)] += 1
            loop.subtract(tree(move(z, i)))
            boundary = Counter()
            base = z[: i + 1] + (0,) * (3 - i)
            faces = 0
            for j in range(i + 1, 4):
                sign = 1 if z[j] > 0 else -1
                for _ in range(abs(z[j])):
                    end = move(base, j, sign)
                    p = min(base, end)
                    boundary[(p, i)] -= sign
                    boundary[(move(p, i), j)] -= sign
                    boundary[(move(p, j), i)] += sign
                    boundary[(p, j)] += sign
                    base = end
                    faces += 1
            assert base == z and faces <= 3 * max(map(abs, z))
            loop.subtract(boundary)
            assert not any(loop.values())
            count += 1
    return count


def derivative():
    # P10, exact quaternion matrix entries independent of Lie-series truncation.
    count = 0
    for q in product((-1, 0, 1), repeat=4):
        t, x, y, z = q
        left = ((t, -z, y), (z, t, -x), (-y, x, t))
        right = ((t, z, -y), (-z, t, x), (y, -x, t))
        for a, b in product((-3, 0, 5), repeat=2):
            for j in range(3):
                e, f, g = (int(i == j) for i in range(3))
                cross = (f * z - g * y, g * x - e * z, e * y - f * x)
                raw = tuple(a * u - b * v for u, v in zip(left[j], right[j]))
                assert raw == tuple(t * (a - b) * (i == j) + (a + b) * c for i, c in enumerate(cross))
                count += 1
    return count


def matmul(a, b):
    return tuple(tuple(sum(u * v for u, v in zip(row, col)) for col in zip(*b)) for row in a)


def matpow(a, n):
    z = ((1, 0), (0, 1))
    for _ in range(n):
        z = matmul(z, a)
    return z


def trace(a):
    return a[0][0] + a[1][1]


def seam():
    # Two-element group with its regular action. A = A*, T = A*A.
    a = ((3, 1), (1, 3))
    t = matmul(a, a)
    p = ((F(1, 2),) * 2,) * 2
    count = 0
    for n in range(2, 13):
        z = trace(matmul(matpow(t, n), p))
        assert z == 16**n
        for q in (0, F(1, 2), F(2, 3)):
            u, v = (1 + F(q)) / 2, (1 - F(q)) / 2
            d = ((u, v), (v, u))
            lhs = trace(matpow(matmul(matmul(d, t), d), n))
            rhs = trace(matmul(matpow(t, n), matpow(d, 2 * n)))
            assert lhs == rhs == z + 4**n * q ** (2 * n)
            assert lhs <= z * (1 + q ** (2 * n))
            # Endpoint projectors count once, each internal seam counts twice.
            seams = [0, *([q] * (n - 1)), 0]
            factors = [x for j in range(n) for x in seams[j : j + 2]]
            assert len(factors) == 2 * n and sum(F(1, 2 * n) for _ in factors) == 1
            assert prod(1 + x ** (2 * n) for x in factors) == (1 + q ** (2 * n)) ** (2 * n - 2)
            count += 1
    return count


def cuts():
    # The matrices are contractions after division by five. State 0 is P.
    # Common steps act identically on P but retain their Q multiplier.
    ks = {0: ((5, 0), (0, 3)), 1: ((3, 3), (-2, 2)), -1: ((3, -3), (2, 2))}
    count = 0
    for n in range(8):
        for s in product((-1, 0, 1), repeat=n):
            mats = [ks[x] for x in s]
            z = ((1, 0), (0, 1))
            q_term = prod(k[1][1] for k in mats)
            p_term = prod(k[0][0] for k in mats)
            for j, k in enumerate(mats):
                q_term += z[1][0] * k[0][1] * prod(r[1][1] for r in mats[j + 1 :])
                p_term += z[0][1] * k[1][0] * prod(r[0][0] for r in mats[j + 1 :])
                z = matmul(z, k)
            assert z[1][1] == q_term and z[0][0] == p_term
            if not any(s):
                assert z == ((5**n, 0), (0, 3**n))
            count += 1
    return count


def spectral():
    # Synthetic diagonal T, S. Includes the T nullspace, the S nullspace,
    # negative ratios and a ratio above one. B has no zero entries.
    lams, thetas = (0, 1, 2), (0, 3, -1)
    b = ((2, 1, 3), (1, 3, 2), (1, 2, 1))
    count = 0
    for n in range(6, 23, 2):
        pairs = [(la, th, b[l][j] ** 2) for j, la in enumerate(lams) for l, th in enumerate(thetas)]
        for r in range(1, n):
            direct = sum(w * la ** (n - r - 1) * th ** (r - 1) for la, th, w in pairs)
            measure = sum(w * la ** (n - 2) * F(th, la) ** (r - 1) for la, th, w in pairs if la)
            assert (direct == measure) == (r <= n - 2)
            count += 1
    atoms = ((F(-5, 4), 1), (F(-1, 3), 2), (F(0), 1), (F(6, 5), 3))
    a = [sum(w * x ** (2 * j) for x, w in atoms) for j in range(130)]
    for d in range(2, 10):
        for end in range(0, 65, 4):
            for start in range(0, end + 1, 3):
                left = sum(a[start : end + 1]) ** 2
                right = d * sum(a[start // d : end // d + 1]) * sum(a[: 2 * end + 1])
                assert left <= right
                count += 1
    return count


def diagonal():
    # A finite Fourier control using 4th roots of unity in each direction.
    # The zero denominator at the origin gets the symmetric value 1/2.
    a = c = 0
    for x, y, z, w in product(range(4), repeat=4):
        qx, qy, qz, qw = [(0, 2, 4, 2)[j] for j in (x, y, z, w)]
        total = qx + qy + qz + qw
        ratio = F(qz + qw, total) if total else F(1, 2)
        u = (4 - qy) * ratio / 256
        a += u
        c -= (-1) ** y * u
    nu = a**2 - c**2
    delta0 = (2 - a) ** 2 - c**2
    assert delta0 - nu == 4 - 4 * a < 0
    return a, c, delta0 - nu


def powers():
    # Exponents relative to R, epsilon <= R^(-7/2).
    e = F(-7, 2)
    assert max(-2, e + F(3, 2), 2 * e + F(5, 2)) <= -2
    assert max(F(-3, 2), e + 2, 2 * e + 3, e + F(1, 2), e + 1) <= F(-3, 2)
    assert max(-2, e + 1, e + F(3, 2), -3 + e + F(5, 2), F(-3, 2)) <= F(-3, 2)
    assert e - F(3, 2) == -5


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimizations.")
    powers()
    print("Coordinate-tree strip boundaries", strips())
    print("Tree derivative identities", derivative())
    print("Seams", seam())
    print("Cut products including empty words", cuts())
    print("Trace and moment tests", spectral())
    print("Finite Fourier a, c, diagonal correction", *(str(x) for x in diagonal()))
