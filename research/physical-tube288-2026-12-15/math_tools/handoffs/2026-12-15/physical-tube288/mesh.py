"""Finite checks for Sharp and Reset. Uses only Python's standard library."""
from collections import Counter
from itertools import product
from math import dist, isqrt, prod, sqrt
from random import Random


rng = Random(288)
corners = list(product((0, 1), repeat=4))
pairs = [(i, i ^ (1 << k)) for i in range(16) for k in range(4) if not (i >> k) & 1]


def norm(v):
    return sqrt(sum(x * x for x in v))


def unit(v):
    n = norm(v)
    return tuple(x / n for x in v)


def frame(t, values):
    weights = [prod(y if e else 1 - y for e, y in zip(i, t)) for i in corners]
    z = tuple(sum(w * v for w, v in zip(weights, band)) for band in zip(*values))
    w = tuple(p * f for p, value in zip(weights, values) for f in value)
    eta = max(0, min(1, 2 - 4 * norm(z)))
    g = z + tuple(eta * a for a in w)
    assert norm(g) >= 0.25 - 1e-13
    return unit(g)


def verify_interpolation():
    v = [(2 * i[0] - 1, 0, 0, 0) for i in corners]
    centre = frame([0.5] * 4, v)
    assert norm(centre[:4]) == 0 and norm(centre) == 1
    for scale in (1e-7, 1e-4, 0.002, 0.05, 1.0):
        for _ in range(128):
            v = [unit([1 + scale * rng.gauss(0, 1)] + [scale * rng.gauss(0, 1)
                                                      for _ in range(3)]) for _ in corners]
            a = max(dist(v[i], v[j]) for i, j in pairs)
            t = [rng.random() for _ in range(4)]
            k = rng.randrange(4)
            t[k] *= 0.9
            step = 0.01 + 0.08 * rng.random()
            u = t.copy()
            u[k] += step
            lhs = dist(frame(t, v), frame(u, v))
            assert lhs <= step * (a + 100 * a**3) + 1e-13
    for c in (1, 8, 1024, 1_000_000):
        q = 1 + 4 * c
        d = 1 + isqrt(2 * q**3)
        for i in range(2049):
            # Psi((a+Ca^3)/D) <= Psi(a)/D at a=i/1024, cleared denominators.
            m = 1024
            assert 2 * (m**2 + c * i**2)**3 <= d**2 * m**6
    print("B1-B4: 1 cancellation, 640 edge samples, 8196 integer inequalities")


def axis_route(x, end):
    path = [x]
    for axis, target in enumerate(end):
        while x[axis] != target:
            delta = 1 if target > x[axis] else -1
            x = x[:axis] + (x[axis] + delta,) + x[axis + 1:]
            path.append(x)
    return path


def connectors(n, old, new, cut):
    x = (0,) + old
    result = axis_route(x, (cut,) + new)
    result += axis_route(result[-1], (n,) + new)[1:]
    return [tuple(sorted((x, y))) for x, y in zip(result, result[1:])]


def verify_reset():
    for n in (3, 5, 7, 9):
        edges = Counter()
        for i, j, u, v, cut in product(range(n), range(n), range(n), range(n), range(1, n + 1)):
            path = connectors(n, (i, j), (u, v), cut)
            assert len(set(path)) == len(path) <= 3 * n
            assert path[0] == ((0, i, j), (1, i, j))
            edges.update(path)
        total = n**5
        assert max(edges.values()) * n**2 == total
        assert n * sum(f**2 for f in edges.values()) <= 3 * total**2
        print("C2: n=%d paths=%d n*energy=%.8f" %
              (n, total, n * sum(f**2 for f in edges.values()) / total**2))


def multiply(a, b):
    w, x, y, z = a
    s, u, v, t = b
    return (w*s - x*u - y*v - z*t, w*u + x*s + y*t - z*v,
            w*v - x*t + y*s + z*u, w*t + x*v - y*u + z*s)


def inv(a):
    return (a[0], -a[1], -a[2], -a[3])


one = (1, 0, 0, 0)
group = [tuple(s * int(j == k) for j in range(4)) for k in range(4) for s in (-1, 1)]


def total_vec(values):
    return tuple(sum(col) for col in zip(*values))


def transport_value(path, labels):
    q = one
    for x, y in zip(path, path[1:]):
        edge = tuple(sorted((x, y)))
        if x != y:
            if edge not in labels:
                labels[edge] = rng.choice(group)
            v = labels[edge]
            q = multiply(q, v if x < y else inv(v))
    return q


def verify_independence_and_signs():
    labels = {}
    offsets = list(product(range(-1, 2), repeat=2))
    tails = {new: transport_value(axis_route((0, 0, 0), (4,) + new), labels)
             for new in offsets}
    counts = Counter()
    indicators = {}
    for old in offsets:
        path = axis_route((0, 0, 0), (1,) + old)
        for edge in zip(path, path[1:]):
            counts[edge] += 1
            indicators.setdefault(edge, []).append(old)
    for edge, count in counts.items():
        table = total_vec(tails[new] for old in indicators[edge] for new in offsets)
        assert table == tuple(count * a for a in total_vec(tails.values()))
    assert any(total_vec(tails[old] for old in indicators[edge]) !=
               tuple(count * a / len(offsets) for a in total_vec(tails.values()))
               for edge, count in counts.items())
    for _ in range(100):
        a, b, left, right = [rng.choice(group) for _ in range(4)]

        def transport(l, r):
            return multiply(multiply(l, b), inv(r))

        # Each auxiliary group element has expectation 2/3.
        noise = [one] * 16 + group
        table = total_vec(transport(multiply(left, u), multiply(right, v))
                          for u in noise for v in noise)
        assert table == tuple(16**2 * x for x in transport(left, right))
        m = transport(left, right)
        assert sum((x-y)**2 for x, y in zip(a, m)) == 2 - 2 * multiply(inv(a), m)[0]
    print("C4/C7: %d indicator factorizations, dependent control fails, 100 signed products" %
          len(counts))


def verify_fold():
    def fold_point(x):
        return tuple(0 if n == 0 else n - abs(n - t % (2*n))
                     for n, t in zip((0, 1, 3, 8), x))

    labels = {}
    for _ in range(1024):
        x = tuple(rng.randrange(40) for _ in range(4))
        i, j = rng.sample(range(4), k=2)
        y = tuple(rng.randrange(40) if k in (i, j) else a for k, a in enumerate(x))
        corners4 = [x, x[:i] + (y[i],) + x[i+1:], y, x[:j] + (y[j],) + x[j+1:], x]
        direct, unfolded = [fold_point(x)], [fold_point(x)]
        for v, w in zip(corners4, corners4[1:]):
            direct += axis_route(fold_point(v), fold_point(w))[1:]
            unfolded += [fold_point(a) for a in axis_route(v, w)[1:]]
        assert transport_value(direct, labels) == transport_value(unfolded, labels)
    print("Open box: 1024 folded rectangle identities in Q8")


if __name__ == "__main__":
    verify_interpolation()
    verify_reset()
    verify_independence_and_signs()
    verify_fold()
