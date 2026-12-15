"""Finite checks for TH1–TH20. Only Python's standard library is used."""

from fractions import Fraction
from itertools import product
from math import prod, sqrt
from random import Random


def check_geometry():
    q = Fraction(4, 3)
    order = ("A0", "A1", "A2", "B2'", "B1'", "B0'",
             "B0", "B1", "B2", "A2'", "A1'", "A0'")
    n = 0
    for m in range(1, 5):
        for T in (16 * (12 * m + 4), 16 * (12 * m + 8), 16 * (12 * m + 16)):
            centers = sorted(16 * (1 + 2 * r + 6 * ell + e) - q * r
                             for r in range(3) for ell in range(m) for e in (0, 1))
            assert centers[0] == 16 and centers[-1] == 96 * m - 2 * q
            assert min(b - a for a, b in zip(centers, centers[1:])) >= 16 - q
            assert q / 2 + 1 < centers[0] and centers[-1] < (T + q) / 2 - 1
            assert (T + q) / 2 < 3 * T / 4 < 3 * T / 4 + 1 < T
            words = {}
            for r, ell, side, reflected in product(range(3), range(m), "AB", (0, 1)):
                x = 8 * (side == "B")
                name = side + str(r) + "'" * reflected
                lifts = []
                for e in (0, 1):
                    t = 16 * (1 + 2 * r + 6 * ell + e) - q * r
                    if reflected:
                        t = (q - t) % T
                        assert (T + q) / 2 < t < T
                    u = (x - t) % 16
                    assert u / q == order.index(name)
                    v = (u + 2 * t) % (2 * T)
                    assert ((u + v) / 2 - x) % 16 == 0
                    assert ((v - u) / 2 - t) % T == 0
                    lifts.append(v)
                    words.setdefault((name, e), set()).add(v)
                    n += 1
                assert (lifts[1] - lifts[0] - 32 * (-1) ** reflected) % (2 * T) == 0
            assert all(len(xs) == m for xs in words.values())
            for half in (order[:6], order[6:]):
                assert sorted(w.rstrip("'") for w in half) == ["A0", "A1", "A2", "B0", "B1", "B2"]
            for w in (0, Fraction(1, 2), Fraction(13, 20)):
                rho = (q / 2 + w) / 2
                assert q - 2 * rho > 0 and rho > w
    print("TH5–TH7 lifted positions", n)


def check_sectors():
    eliminated, joint_a, joint_b, tail, double_e = 0, 0, 0, 0, 0
    for cuts in product("EDH", repeat=12):
        if "H" in cuts:
            tail += 1
            double_e += int(cuts[5] == cuts[11] == "E")
            continue
        if any(cuts[i - 1] == cuts[i] for i in range(12)):
            eliminated += 1
        elif cuts[11] + cuts[0] + cuts[1] == "DED":
            joint_a += 1
        elif cuts[6:9] == ("D", "E", "D"):
            joint_b += 1
        else:
            raise AssertionError(cuts)
    assert (eliminated, joint_a, joint_b) == (4094, 1, 1)
    assert tail == 3**12 - 2**12 and double_e == 3**10 - 2**10
    print("TH12–TH14 sectors", eliminated, joint_a, joint_b, tail, "two E ends", double_e)


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in columns)
                 for row in left)


def chain(*factors):
    value = factors[0]
    for right in factors[1:]:
        value = multiply(value, right)
    return value


def plus(left, right, scale=1):
    return tuple(tuple(x + scale * y for x, y in zip(r, s)) for r, s in zip(left, right))


def diagonal(values):
    return tuple(tuple(x if i == j else 0 for j in range(len(values)))
                 for i, x in enumerate(values))


def trace_product(left, right):
    return sum(x * y for r, c in zip(left, transpose(right)) for x, y in zip(r, c))


def check_positive_seams():
    # Character coordinates are (constant, order two, cosine, sine).
    fourier = ((1, 1, 1, -1), (1, -1, 1, 1), (1, 1, -1, 1), (1, -1, -1, -1))
    step = ((1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
    assert multiply(fourier, step) == (fourier[-1], *fourier[:-1])
    assert multiply(transpose(fourier), fourier) == diagonal((4,) * 4)
    heat = diagonal((500, 30, 40, 40))
    assert min(min(row) for row in chain(fourier, heat, transpose(fourier))) > 0
    # The true positive record kernels have total mass 5 * heat.
    def function(index, z):
        return int(z == index) - int(z == 4)

    def before_sign(z, mirror):
        f, p, q, r = [function(i, z) for i in range(4)]
        left, right = (p, r) if mirror else (r, p)
        t = 2 * int(mirror)
        return plus(heat, ((0, q, right, t * right), (q, 0, r, 0),
                           (left, r, f, 0), (t * left, 0, 0, 0)))

    def after_sign(mirror):
        action = transpose(step) if mirror else step
        kernels = [before_sign(z, mirror) for z in range(5)]
        assert all(min(map(min, chain(fourier, g, transpose(fourier)))) > 0
                   for g in kernels)
        assert all(sum(row[i][j] for row in kernels) == 5 * heat[i][j]
                   for i, j in product(range(4), repeat=2))
        signed = [plus(g, chain(action, g, transpose(action)), -1) for g in kernels]
        assert all(g[0][0] == 0 for g in signed)
        assert any(g[2][2] for g in signed)
        post = [plus(g, signed[0], -function(0, z)) for z, g in enumerate(signed)]
        assert all(g[i][j] == 0 for g in post for i, j in product((2, 3), repeat=2))
        return post

    direct = after_sign(False)
    mirror = after_sign(True)
    low = diagonal((500**2, 0, 40**2, 40**2))
    full = multiply(heat, heat)
    # Each pair is processed after its two one-letter projections.
    def projected_pairs(kernels, gap, use):
        i, j = (1, 3) if kernels is mirror else (3, 1)
        fixed = chain(kernels[i], gap, kernels[j])
        return {(x, y): plus(chain(kernels[x], gap, kernels[y]), fixed,
                              -use * function(i, x) * function(j, y))
                for x, y in product(range(5), repeat=2)}

    def evaluate(gap, use_a, use_b):
        pairs = [projected_pairs(gs, gap, use) for gs, use in
                 ((direct, use_a), (mirror, use_a), (direct, use_b), (mirror, use_b))]
        a_left, a_right, b_left, b_right = ({} for _ in range(4))
        for x, y, z in product(range(5), repeat=3):
            a_left[x, y, z] = chain(pairs[0][x, y], gap, direct[z], gap)
            a_right[x, y, z] = chain(mirror[z], gap, pairs[1][y, x], gap, step)
            b_left[x, y, z] = chain(direct[x], gap, pairs[2][y, z], gap)
            b_right[x, y, z] = chain(pairs[3][z, y], gap, mirror[x], gap)
        # Cyclically regroup on the A and B clocks, keeping the physical seam.
        left = [multiply(a_right[a], a_left[a]) for a in a_left]
        right = [multiply(b_right[b], b_left[b]) for b in b_left]
        return sum(trace_product(l, r) != 0 for l, r in product(left, right))

    counts = [evaluate(low, ua, ub) for ua, ub in product((0, 1), repeat=2)]
    high = evaluate(full, 1, 1)
    print("TH10–TH14 four-state positive seam, nonzero cells", counts, "with tail", high)
    assert min(counts[:-1]) > 0 and counts[-1] == 0 and high > 0


def check_mirror_maps():
    rng = Random(4354124)
    words = range(8)
    letters = list(product(words, repeat=2))
    n = 0
    for _ in range(5):
        def square():
            return tuple(tuple(rng.randrange(-2, 3) for _ in words) for _ in words)

        first, second = square(), square()
        left, right = square(), square()
        # u = A, v = B. The first slant arm uses u,v' and the second v,u'.
        for a, b in letters:
            direct = sum(left[a][u] * right[b][v] * left[a][uu] * right[b][vv]
                         * first[u][vv] * second[v][uu]
                         for (u, v), (uu, vv) in product(letters, repeat=2))
            arm_1 = sum(left[a][u] * right[b][vv] * first[u][vv] for u, vv in letters)
            arm_2 = sum(right[b][v] * left[a][uu] * second[v][uu] for v, uu in letters)
            assert direct == arm_1 * arm_2
            n += 1
    print("TH14 independent half-bridge and crossed-arm sums", n)


def hs(matrix):
    return sqrt(sum(x * x for row in matrix for x in row))


def check_integral_bound():
    rng = Random(314159)
    n = 0
    for width, alphabet in product(range(1, 6), range(2, 7)):
        def square():
            return tuple(tuple(rng.randrange(-6, 7) for _ in range(width)) for _ in range(width))

        for _ in range(7):
            a, b = square(), square()
            events = [square() for _ in range(alphabet)]
            absolute = tuple(tuple(sum(abs(f[i][j]) for f in events) for j in range(width))
                             for i in range(width))
            col = [sqrt(sum(v * v for v in row)) for row in transpose(a)]
            row = [sqrt(sum(v * v for v in r)) for r in b]
            outer = sum(col[i] * absolute[i][j] * row[j]
                        for i, j in product(range(width), repeat=2))
            assert sum(hs(chain(a, f, b)) for f in events) <= outer + 1e-8
            n += 1
    print("TH16 outer-product integral bounds", n)


def check_conditional_table():
    count = 0
    for m, cell in product((1, 2), (((4, 1), (2, 5)), ((1, 2), (3, 6)), ((1, 0), (0, 1)))):
        alphabet = tuple(product(range(2), repeat=m))
        weights = dict()
        for a, b in product(alphabet, repeat=2):
            joint = prod(cell[i][j] for i, j in zip(a, b)) * sum(map(sum, cell))**m
            independent = prod(sum(cell[i]) * sum(row[j] for row in cell)
                               for i, j in zip(a, b))
            weights[a, b] = (joint, independent)
        signed = [(1 if sum(s) % 2 == 0 else -1, s[0] ^ s[1], s[2] ^ s[3], s[4] ^ s[5])
                  for s in product((0, 1), repeat=6)]
        for c0, c1, c2 in product(weights.values(), repeat=3):
            value = sum(sign * c0[i] * c1[j] * c2[k] for sign, i, j, k in signed)
            assert value == 8 * prod(a - b for a, b in (c0, c1, c2))
            count += 1
    print("TH20 complete signed cells", count)


if __name__ == "__main__":
    check_geometry()
    check_sectors()
    check_positive_seams()
    check_mirror_maps()
    check_integral_bound()
    check_conditional_table()
