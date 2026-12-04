"""Read-only exact checks for the buffered Wilson-cube handoff."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def bernstein_checks():
    rows = 0
    for n in range(1, 21):
        for k in range(1, n + 1):
            coeff = [(-1) ** (j - k) * comb(n, j) * comb(j - 1, k - 1)
                     for j in range(k, n + 1)]
            assert sum(coeff) == 1 and sum(map(abs, coeff)) <= 3**n
            for r in range(1, 17):
                s = F(r, 16)
                tail = sum(comb(n, j) * s**j * (1-s)**(n-j)
                           for j in range(k, n + 1))
                assert sum(c * s**j for j, c in enumerate(coeff, k)) == tail
                bound = F(k * n, (n+1)*(n-k+1)) * (1/s - s)
                assert 0 <= tail <= 1 and (1-tail)**2 <= bound
                rows += 1
    return rows


def constants():
    assert F(216) < 15**2 and F(25, 4) == F(5, 2)**2
    assert 32 + 64//2 + 64//4 == 80
    assert 15 + 8 * F(5, 2) + 80 == 115
    c = 4 * 115**2
    assert c == 52900 and 4 * c * 1296 == 274233600
    assert 1296 * 432 == 559872
    assert 4 * 1296 * 432 == 2239488
    # Single-face distinct-edge ordered derivatives, divided by j!.
    assert tuple(comb(4, j) * 4**(j-1) for j in (2, 3, 4)) == (24, 64, 64)
    assert 4 * 4 / 2 == 8   # four on-edge Hessians -I_4


def cube_geometry():
    # Four-dimensional sites in (x,y,z,t). Two disjoint cubes in the same band.
    L = 6

    def shift(v, i):
        a = list(v)
        a[i] = (a[i] + 1) % L
        return tuple(a)

    def face(v, i, j):
        return {(v, i), (shift(v, i), j), (shift(v, j), i), (v, j)}

    def cube(v):
        u = face(v, 0, 2)
        up = face(shift(v, 1), 0, 2)
        w = face(v, 1, 2)
        wp = face(shift(v, 0), 1, 2)
        pair = {(v, 0), (shift(shift(v, 1), 2), 0)}
        assert not (u & up or w & wp or (w | wp) & pair)
        assert len(u & pair) == len(up & pair) == 1
        return u | up | w | wp, pair

    c, e = cube((0, 0, 1, 0))
    d, h = cube((3, 0, 1, 0))
    assert not c & d
    for v in product(range(L), repeat=4):
        for i, j in combinations(range(4), 2):
            assert len(face(v, i, j) & (e | h)) <= 1


def bridge_checks():
    # A reversible positive four-state kernel with three different eigenvalues.
    states = list(product((-1, 1), repeat=2))
    persists = (F(1, 4), F(2, 5))
    m = 4

    def q(x, y):
        return ((1 + persists[0]**m * x[0] * y[0])
                * (1 + persists[1]**m * x[1] * y[1]))

    paths = list(product(states, repeat=3))
    weights = [q(x, y) * q(y, z) / 64 for x, y, z in paths]
    assert sum(weights) == 1
    delta = max(abs(q(x, y)-1) for x, y in product(states, repeat=2))
    err = min(2*delta-delta**2, ((2*delta+delta**2)/(1-delta))**2)

    def cond(vals, keys):
        weights_by_key, sums = {}, {}
        for w, v, key in zip(weights, vals, keys):
            weights_by_key[key] = weights_by_key.get(key, 0) + w
            sums[key] = sums.get(key, 0) + w*v
        return [sums[key]/weights_by_key[key] for key in keys]

    def norm(vals):
        return sum(w*v*v for w, v in zip(weights, vals))

    def diff(a, b):
        return [x-y for x, y in zip(a, b)]

    rows = 0
    for a, b, c in product(range(-2, 3), repeat=3):
        vals = [a*y[0]+b*y[1]+c*y[0]*y[1] for x, y, z in paths]
        for get_old, get_new in (
            (lambda y: (), lambda y: y[0]),
            (lambda y: y[0]*y[1], lambda y: y),
            (lambda y: (), lambda y: (y[0] + y[1])**2),
        ):
            old = [get_old(y) for x, y, z in paths]
            new = [get_new(y) for x, y, z in paths]
            old_e = [(x, z, key) for (x, y, z), key in zip(paths, old)]
            new_e = [(x, z, key) for (x, y, z), key in zip(paths, new)]
            r_old = norm(diff(vals, cond(vals, old)))
            r_new = norm(diff(vals, cond(vals, new)))
            gain = norm(diff(cond(vals, new_e), cond(vals, old_e)))
            assert r_old-r_new-err*r_old <= gain <= r_old-r_new+err*r_new
            rows += 1
    # Reflect the first bit. Old field is pointwise fixed, full endpoints move.
    old_e = [(x, z, y[1]) for x, y, z in paths]
    word = [y[0]+2*y[1]+y[0]*y[1] for x, y, z in paths]
    odd = [2*y[0]*(1+y[1]) for x, y, z in paths]
    far = [2*persists[0]**3*y[0]*(1+persists[1]**3*y[1]) for x, y, z in paths]
    pred = cond(word, old_e)
    reflected = {key: val for key, val in zip(old_e, pred)}
    pred_diff = [val - reflected[((-x[0], x[1]), (-z[0], z[1]), a)]
                 for (x, z, a), val in zip(old_e, pred)]
    assert pred_diff == cond(odd, old_e)
    assert (2 * sum(w*f*g for w, f, g in zip(weights, far, diff(word, pred)))
            == sum(w*f*g for w, f, g in zip(weights, far, diff(odd, pred_diff))))
    return rows


def counterexample():
    # The exact small root is (11-sqrt(57))/128. Represent pairs a+b*sqrt(57).
    r = (F(11, 128), F(-1, 128))
    a, b = r
    assert (a*a+57*b*b-F(11, 64)*a+F(1, 256), 2*a*b-F(11, 64)*b) == (0, 0)
    assert 7**2 < 57 < 8**2 and F(11-8, 128) > 0 and F(11-7, 128) < F(1, 2)
    p = lambda s: s*s-F(11, 64)*s+F(1, 256)
    assert p(F(1, 2)) == F(43, 256)
    for k in range(1, 16):
        # Rational instance of the one-pure-translate decay comparison.
        fast, slow = F(1, 8), F(1, 2)
        bridge_gain = 1-(2*F(1, 4)**2/(1+F(1, 4)**2))*(2*F(1, 2)**2/(1+F(1, 2)**2))
        ratio = bridge_gain*fast**(2*k)/(slow**(2*k)+fast**(2*k))
        assert 0 < ratio <= (fast/slow)**(2*k)


def angle_checks():
    rows = 0
    weights = (F(7, 10), F(1, 3), F(1, 11))
    values = (F(1, 8), F(1, 3), F(2, 3))
    top_weight = weights[-1]
    for d in range(1, 36):
        powers = [s**d for s in values]
        w1 = sum(a*x for a, x in zip(weights, powers))
        w2 = sum(a*x*x for a, x in zip(weights, powers))
        assert w1**2 >= top_weight*w2
        if powers[-1] <= F(1, 88):
            poly = [F(1, 256)-F(11, 64)*x+x*x for x in powers]
            assert all(F(1, 512) <= p <= F(1, 256) for p in poly)
            amplitudes = [p*x for p, x in zip(poly, powers)]
            overlap = sum(a*h for a, h in zip(weights, amplitudes))
            denominator = sum(a*h*h for a, h in zip(weights, amplitudes))
            assert 4*overlap**2 >= top_weight*denominator
            rows += 1
    return rows


if __name__ == "__main__":
    constants()
    cube_geometry()
    counterexample()
    print("Bernstein polynomial and spectral defect rows", bernstein_checks())
    print("Joint endpoint projection comparisons", bridge_checks())
    print("Original three-time source angular bounds", angle_checks())
    print("Cube geometry, derivative constants, mirror response and exact blind source passed")
