"""Independent finite checks for FJ1--9. Python standard library only."""
from fractions import Fraction as F
from itertools import product

delta, h = F(1, 200), F(1, 1000)
rho = delta / (2 * (1 + delta))


def constants():
    k = F(1, 3) + F(1, 11) + F(1, 10)
    err = h * (F(2, 3) + F(8, 11) + F(1, 5))
    m = min(1 - r + k * (1 - r*r) - err for r in (-1, delta))
    assert m == F(20032787, 13200000) > F(3, 2)
    assert -2*h*h/(64*3) + h*h/(16*3) == h*h/96
    assert F(3, 2) * 112 == 168
    for q, width, denominator in [(4, 96, 768), (6, 144, 1728)]:
        u = delta / width
        gain = u * delta / q - 12*u*u
        assert gain == delta*delta/denominator
        if q == 4:
            assert gain == F(1, 30720000)
        else:
            assert gain / 8 == delta*delta / 13824
    assert rho == F(1, 402)
    print("exact constants", m, rho, "FJ7 gain per R", gain / 8)


def move(x, axis, s=1):
    return tuple(a + (s if i == axis else 0) for i, a in enumerate(x))


def square(x, a, b, step=1):
    # The first side is positive a, the other is a signed b.
    return frozenset([x, move(x, a), move(x, b, step),
                      move(move(x, a), b, step)])


def incident(x):
    for a, s in product((2, 3), (1, -1)):
        y = move(x, a, s)
        yield y, (x if s > 0 else y, a)


def cluster(root, a):
    base = (root, a)
    first = set()
    second = []
    points = set()
    for p in [root, move(root, a)]:
        points.add(p)
        for y, edge in incident(p):
            if edge == base:
                continue
            first.add(edge)
            points.add(y)
            second.extend(e for _, e in incident(y) if e != edge)
    assert len(points) == 8 and len(first) == 6
    assert sorted(second.count(e) for e in set(second)) == [1]*14 + [2]*2
    assert not first.intersection(second)
    total = set()
    for b, s in product((0, 1), (1, -1)):
        planes = {square(p, c, b, s) for p, c in first | set(second) | {base}}
        stars = {square(move(root, b, s), a, c, sign)
                 for c, sign in product(range(4), (1, -1)) if c != a}
        assert len(planes) == 23 and len(stars) == 6
        assert planes & stars == {square(root, a, b, s)}
        assert not total.intersection(planes | stars)
        total.update(planes | stars)
    assert len(total) == 112
    for face in total:
        assert len({p[2:] for p in face}) > 1
        for p in face:
            assert max(abs(p[j] - root[j]) for j in (2, 3)) <= 3
    return total, points


def translate(cluster_data, y, z):
    def shift(p):
        return (p[0], p[1], p[2] + y, p[3] + z)
    return ({frozenset(shift(p) for p in f) for f in cluster_data[0]},
            {shift(p) for p in cluster_data[1]})


def geometry():
    clusters = [cluster((0, 0, 0, 0), a) for a in (2, 3)]
    count = 0
    for c1, c2 in product(clusters, repeat=2):
        for y, z in product(range(-10, 11), repeat=2):
            if max(abs(y), abs(z)) < 8:
                continue
            faces, points = translate(c2, y, z)
            assert not c1[0] & faces
            assert not (c1[1] | {p for v in c1[1] for p, _ in incident(v)}) & points
            count += 1
    print("four-direction face clusters", len(clusters), "separated pairs", count)


def sampling():
    # Test exact crowding thresholds, including R/(2 beta) just above and
    # below a boundary. Only the most recent removal needs checking.
    M = 2 * len(list(product(range(-7, 8), repeat=2)))
    assert M == 450
    trials = 0
    for i, offset, extra in product(range(1, 201), (-1, 0, 1), (0, 1, 31)):
        low = i*8*M/rho + F(offset, 37)
        n = low + extra
        mass = rho * low / (8*M)
        m = -(-mass.numerator // mass.denominator)
        assert m == i + (offset > 0)
        removed = (m-1)*4*M / n
        assert removed < rho/2
        assert (rho-removed)/(1-removed) >= rho/2
        assert ((m+1)//2 + 1)//2 >= F(m, 4)
        trials += 1
    print("packing boundaries", trials)


def step_pow(d):
    a = [[1, 0], [0, 1]]
    for _ in range(d):
        a = [[x*5+y*2, x*2+y*3] for x, y in a]
    return a


def trace(d):
    a = step_pow(d)
    return a[0][0] + a[1][1]


def local_weight(y, m, z, g):
    # A positive substitute for exp(2 eta Z) in FJ9.
    return (2 + y + g) if (m ^ y) == g and z == 1 else 1


def records(lengths, gaps):
    # Two active two-step records and one independent exterior record.
    n = sum(lengths) + sum(gaps)
    t = step_pow(1)
    zall = trace(n)
    zref = trace(4)**2 * trace(2*lengths[2])
    gamma_sq = F(zref * trace(2*gaps[0])*trace(2*gaps[1])*trace(2*gaps[2]),
                 zall*zall)
    sums = [F(0) for _ in range(5)]
    for y, m, z, a, b, c, u, v in product((0, 1), repeat=8):
        inside = t[y][m]*t[m][z]*t[a][b]*t[b][c]*step_pow(lengths[2])[u][v]
        gaps_w = step_pow(gaps[0])[z][a]*step_pow(gaps[1])[c][u]*step_pow(gaps[2])[v][y]
        close_w = step_pow(2)[z][y]*step_pow(2)[c][a]*step_pow(lengths[2])[v][u]
        p = F(inside * gaps_w, zall)
        q = F(inside * close_w, zref)
        # Both local choices depend on the other record and remote fields.
        w = local_weight(y, m, z, a ^ u)*local_weight(a, b, c, y ^ v)
        values = (p, q, p*p/q, p*w, q*w*w)
        sums = [s + value for s, value in zip(sums, values)]
    assert sums[:3] == [1, 1, gamma_sq]
    assert sums[3]**2 <= gamma_sq * sums[4]
    mean_envelope = 0
    for y in (0, 1):
        mean_envelope += max(sum(F(t[y][m]*t[m][z]*step_pow(2)[z][y], trace(4))
                                 * local_weight(y, m, z, g)**2
                                 for m, z in product((0, 1), repeat=2))
                             for g in (0, 1))
    assert sums[4] <= mean_envelope**2
    return n % 2


def record_trials():
    tests = [records((2, 2, l), g) for l in range(1, 5)
             for g in product(range(1, 4), repeat=3)]
    print("SC5 and FJ9 positive two-state records", len(tests),
          "odd lengths", sum(tests), "histories", 256*len(tests))


if __name__ == "__main__":
    constants()
    geometry()
    sampling()
    record_trials()
