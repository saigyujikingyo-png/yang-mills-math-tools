"""Exact local plaquette and cubic tests. No I/O beyond stdout."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod

origin = (0, 0, 0, 0)


def step(x, i):
    y = list(x)
    y[abs(i)-1] += 1 if i > 0 else -1
    return tuple(y)


def walk(start, word):
    x = start
    for i in word:
        y = step(x, i)
        yield (x if i > 0 else y, abs(i)), 1 if i > 0 else -1
        x = y


def signed_cycle(start, word):
    field = defaultdict(int)
    for e, s in walk(start, word):
        field[e] += s
    return dict(field)


def divergence(field):
    out = defaultdict(int)
    for (x, i), t in field.items():
        out[x] += t
        out[step(x, i)] -= t
    return dict(out)


def make_fields():
    return (
        signed_cycle(origin, (1, 3, -1, -3)),
        signed_cycle(step(origin, 1), (2, 4, -2, -4)),
        signed_cycle(step(step(origin, 1), 2), (-1, -3, 1, 3)),
    )


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k*x for x in a)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    r, s, t = b
    return y*t-z*s, z*r-x*t, x*s-y*r


def determinant(rows):
    return dot(rows[0], cross(rows[1], rows[2]))


def collect_faces(fields):
    faces = set()
    for field in fields:
        for x, i in field:
            for j in range(1, 5):
                if i == j:
                    continue
                a, b = sorted((i, j))
                for base in (x, step(x, -j)):
                    faces.add((base, a, b))
    return sorted(faces)


def word_vectors(fields, base, word):
    return [tuple(s*field.get(e, 0) for field in fields)
            for e, s in walk(base, word)]


def area(word):
    c = (0,)*3
    signed = (0,)*3
    for d in word:
        signed = plus(signed, cross(c, d))
        c = plus(c, d)
    return c, signed


def geometry():
    fields = make_fields()
    for field in fields:
        if any(divergence(field).values()):
            raise ArithmeticError("divergence")
    gram = [[0]*3 for _ in fields]
    cubic_faces = []
    mixed_faces = []
    touched = set()
    for base, i, j in collect_faces(fields):
        word = (i, j, -i, -j)
        increments = word_vectors(fields, base, word)
        c, a = area(increments)
        if all(any(d[t] for d in increments) for t in range(3)):
            mixed_faces.append((base, i, j))
        if dot(c, a):
            cubic_faces.append((base, i, j, dot(c, a)))
        for r, s in product(range(3), repeat=2):
            gram[r][s] += c[r]*c[s]
        if not any(c):
            continue
        for order in permutations(range(1, 5)):
            root = tuple(axis if base[axis-1] >= 0 else -axis
                         for axis in order for _ in range(abs(base[axis-1])))
            longword = root + word + tuple(-h for h in reversed(root))
            root_c, root_a = area(word_vectors(fields, origin, longword))
            if root_c != c or dot(c, root_a) != dot(c, a):
                raise ArithmeticError("root-path dependence")
            if order == (1, 2, 3, 4):
                touched.update(e for e, s in walk(origin, longword))
    print("mixed", mixed_faces, "cubic", cubic_faces)
    print("Gram", gram, "det", determinant(gram), "positive edges", len(touched))
    if mixed_faces != [(origin, 1, 2)] or cubic_faces != [(origin, 1, 2, 1)]:
        raise ArithmeticError("wrong probe support")
    if gram != [[36, 0, 1], [0, 36, 0], [1, 0, 36]] or len(touched) != 109:
        raise ArithmeticError("Gram or edge count")
    return fields, gram


def polynomial_mul(a, b):
    # Three commuting parameters s,t,u with squares zero.
    out = defaultdict(Fraction)
    for i, x in a.items():
        for j, y in b.items():
            if i & j == 0:
                out[i | j] += x*y
    return dict(out)


def linear_combination(*terms):
    out = defaultdict(Fraction)
    for sign, a in terms:
        for j, v in a.items():
            out[j] += sign*v
    return dict(out)


def quaternion_mul(a, b):
    # Basis i, j, k with bracket [i,j]=2k, real normalized trace.
    def term(i, j):
        return polynomial_mul(a[i], b[j])

    scalar = linear_combination((1, term(0, 0)), *[(-1, term(j, j))
                                                    for j in range(1, 4)])
    vector = []
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        vector.append(linear_combination((1, term(0, i)), (1, term(i, 0)),
                                         (1, term(j, k)), (-1, term(k, j))))
    return [scalar] + vector


def path_quaternion(word):
    value = [{0: 1}, {}, {}, {}]
    for x, y, z in word:
        # exp(s*x*i + t*y*j + u*z*k) truncates after degree one.
        single = [{0: 1}, {1: x}, {2: y}, {4: z}]
        value = quaternion_mul(value, single)
    return value


def probe_test(fields, gram):
    third = Fraction()
    bias = Fraction()
    for base, i, j in collect_faces(fields):
        short = (i, j, -i, -j)
        w = word_vectors(fields, base, short)
        c, _ = area(w)
        third -= path_quaternion(w)[0].get(7, 0)
        if not any(c):
            continue
        root = tuple(axis if base[axis-1] >= 0 else -axis
                     for axis in range(1, 5) for _ in range(abs(base[axis-1])))
        longword = root + short + tuple(-h for h in reversed(root))
        g = path_quaternion(word_vectors(fields, origin, longword))
        bias += sum(c[a]*g[1+a].get(7 ^ (1 << a), 0) for a in range(3))
    # For one fixed ordered set (i,j,k), Theta=2 and both mixed
    # derivatives above equal one.  Permutations give six copies.
    if third != 1 or bias != 1:
        raise ArithmeticError(("SU(2) coefficient", third, bias))
    center = 6*2*bias
    velocity = -6*2*third
    covariance = 0
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for p, q in product(permutations(range(3)), repeat=2):
        f = 2*determinant([basis[j] for j in p])
        g = 2*determinant([basis[j] for j in q])
        covariance += f*g*prod(gram[j][q.index(p[j])] for j in range(3))
    if covariance != 24*determinant(gram) or covariance != 1118880:
        raise ArithmeticError("SU(2) covariance")
    print("SU(2) nonlinearity / velocity / variance", center, velocity, covariance)


if __name__ == "__main__":
    probe_test(*geometry())
