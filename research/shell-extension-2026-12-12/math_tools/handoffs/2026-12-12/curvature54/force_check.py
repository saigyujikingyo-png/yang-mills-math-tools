"""Exact local algebra for FORCE.md and ANGLE.md. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def move(x, axis, sign=1):
    return tuple(a + (sign if j == axis else 0) for j, a in enumerate(x))


def other_faces(p):
    x, i, j = p
    for k in range(4):
        if k in (i, j):
            continue
        for sign in (-1, 1):
            if k == 3 and x[3] == 0 and sign < 0:
                continue
            base = x if sign == 1 else move(x, k, -1)
            faces = [(move(x, k, sign), i, j)]
            for a, b in ((i, j), (j, i)):
                for y in (base, move(base, b)):
                    faces.append((y, *sorted((a, k))))
            assert all(y[3] >= 0 for y, _, _ in faces)
            assert p not in faces and len(set(faces)) == 5
            yield faces


def upper_legendre(y):
    assert 0 <= y <= Q(49, 80)
    return (sum(Q(comb(2*n, n), 4**n * (2*n+1) * (2*n+2)) * y**(2*n+2)
                for n in range(6)) + y**14 / (13 * 14 * (1 - y*y)))


def atan_series(x, n):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(n))


def pi_bound(n):
    return 4 * (atan_series(Q(1, 2), n) + atan_series(Q(1, 3), n))


def half_space_faces():
    origin = (0,)*4
    root = origin, 0, 1
    primary = Counter(q for faces in other_faces(root) for q in faces)
    assert len(primary) == 15 and set(primary.values()) == {1}
    units = Counter({p: 8 for p in primary})
    for p in primary:
        for other in other_faces(p):
            if root not in other and all(q not in primary for q in other):
                units[p] -= 1
                units.update(other)
    assert Counter(units.values()) == {1: 79, 2: 2, 3: 4, 5: 1, 6: 2, 7: 12}
    for full in [(origin, 0, 3), (move(origin, 3), 0, 1)]:
        four = Counter(q for faces in other_faces(full) for q in faces)
        assert len(four) == 20 and set(four.values()) == {1}
    pi_low, pi_high = pi_bound(16), pi_bound(17)
    assert Q(314159, 100000) < pi_low < pi_high < Q(314160, 100000)
    assert pi_high * Q(49, 80) < 2
    assert 12 * pi_high**2 / 11 < 12
    for weights, lam, h, lower in [
            ([Q(w, 24) for w in units.values()], Q(21, 10), Q(1, 100), Q(9, 1000)),
            ([Q(1, 4)]*20, Q(11, 5), Q(9, 50), Q(6, 1000))]:
        remainder = (2 - h*h/2 + lam*(pi_low-h) - 6*pi_high**2 / 11
                     - sum(upper_legendre(lam*w) for w in weights))
        assert remainder > lower
        print(f"{len(weights)} face coefficients: angle clearance {h}, "
              f"rational slack > {lower}.")


def reflection_and_flow():
    for m in range(1, 32):
        for length in range(2*m+4, 256, 2):
            width, sites = m, set(range(m+1))
            copies = 1
            while 2*width + 2 <= length - 1:
                reflected = {2*width + 2 - i for i in sites}
                assert not sites.intersection(reflected)
                sites.update(reflected)
                copies *= 2
                width = 2*width + 2
            assert max(sites) < length and len(sites) == copies*(m+1)
            assert copies*2*(m+2) >= length
    step = Q(1, 100)
    # e^-x >= 1-x and e^x <= 1/(1-x) for 0<x<1.
    assert step*(1-12*step) - 12*step*step/(1-12*step) > Q(1, 200)
    print("Reflection: all tested lengths disjoint. Force exponent 1/200 verified.")


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def qmul(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def conj(q):
    return q[0], -q[1], -q[2], -q[3]


def weitzenbock():
    n = 4
    vertices = tuple(product(range(n), repeat=3))
    directions = range(3)
    units = [tuple(1 if j == i else 0 for j in range(4)) for i in range(4)]
    def shift(v, i, k):
        return tuple(a % n for a in move(v, i, k))
    def transport(v, i, z, inverse):
        x, y, t = v
        a = units[(3*x+y*t+2*i+1) % 4]
        b = units[(x*t+2*y+3*i+t) % 4]
        if inverse:
            return qmul(qmul(conj(a), z), b)
        return qmul(qmul(a, z), conj(b))
    def d(h, i, adj=False):
        out = {}
        for v in vertices:
            w = shift(v, i, -1 if adj else 1)
            out[v] = sub(transport(w if adj else v, i, h[w], adj), h[v])
        return out
    def inner(h, k):
        return sum(dot(h[v], k[v]) for v in vertices)
    def difference(h, k):
        return {v: sub(h[v], k[v]) for v in vertices}
    def norm2(h):
        return inner(h, h)
    b = [{v: (i + v[0], v[1]*v[2]-i, 2*v[i]-3, 1 + v[0]*v[i])
          for v in vertices} for i in directions]
    db = [[d(b[j], i) for j in directions] for i in directions]
    rough = sum(norm2(db[i][j]) for i, j in product(directions, repeat=2))
    rot = sum(norm2(difference(db[i][j], db[j][i]))
              for i in directions for j in range(i+1, 3))
    div = {v: (0,)*4 for v in vertices}
    for i in directions:
        term = d(b[i], i, True)
        div = {v: add(div[v], term[v]) for v in vertices}
    bracket = 0
    for i, j in product(directions, repeat=2):
        t = difference(d(d(b[i], j), i, True), d(d(b[i], i, True), j))
        bracket += inner(b[j], t)
        assert inner(d(b[i], j), b[j]) == inner(b[i], d(b[j], j, True))
    assert bracket != 0 and rough == rot + norm2(div) + bracket
    print(f"Covariant identity: {rough} = {rot} + {norm2(div)} + ({bracket}).")


def pin_and_fourier():
    samples = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, -1, 0), (0, 0, 0, 1),
               (Q(3, 5), Q(4, 5), 0, 0)]
    def norm2(v):
        return dot(v, v)
    def energy(a, b):
        return Q(norm2(sub(a, b)), 2)
    for x, y, z in product(samples, repeat=3):
        assert energy(x, z) + energy(y, z) == 2-dot(add(x, y), z)
        v, w = sub(y, x), sub(z, y)
        assert energy(x, z) - energy(x, y) - energy(y, z) == dot(v, w)
        assert dot(sub(w, v), y) == -energy(x, y) - energy(y, z)
    steps = list(map(lambda a, b: sub(a, b), samples[1:], samples))
    k = Q(sum(norm2(x) for x in steps), 2)
    pair = sum(dot(v, w) for v, w in zip(steps, steps[1:]))
    loss = sum(norm2(sub(v, w)) for v, w in zip(steps, steps[1:]))
    assert pair == 2*k - Q(norm2(steps[0])+norm2(steps[-1])+loss, 2)
    print("Pinning and temporal second-difference identities passed.")


if __name__ == "__main__":
    reflection_and_flow()
    weitzenbock()
    pin_and_fourier()
    half_space_faces()
