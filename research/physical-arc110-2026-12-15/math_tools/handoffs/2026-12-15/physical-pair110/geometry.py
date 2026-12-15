"""Integer incidence checks on Z^4. Only standard-library imports."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


origin = (0, 0, 0, 0)
directions = tuple(i for a in (1, 2, 3, 4) for i in (a, -a))
space = directions[:-2]
pairs = [(i, j) for i, j in combinations(space, 2) if abs(i) != abs(j)]
oriented = pairs + [(j, i) for i, j in pairs]


def move(x, *steps):
    y = list(x)
    for step in steps:
        y[abs(step)-1] += 1 if step > 0 else -1
    return tuple(y)


def face(x, i, j):
    assert abs(i) != abs(j)
    return frozenset((x, move(x, i), move(x, j), move(x, i, j)))


def cell(x, *steps):
    assert len(set(map(abs, steps))) == len(steps) == 3
    return {face(y, i, j) for i, j in combinations(steps, 2)
            for k in steps if k not in (i, j) for y in (x, move(x, k))}


def add_layer(old):
    """Take exactly one old face in a cube, distributing each new face once."""
    usable = {}
    for q in old:
        x = min(q)
        i, j = [d+1 for d in range(4) if any(t[d] != x[d] for t in q)]
        adjacent = [cell(x, i, j, k) for k in directions if abs(k) not in (i, j)]
        assert len(adjacent) == 4 and all(q in c for c in adjacent)
        usable[q] = [c-{q} for c in adjacent if len(c & old) == 1]
    counts = Counter(z for paths in usable.values() for p in paths for z in p)
    w = {q: 1 + sum(F(1, sum(counts[z] for z in path)) for path in paths)
         for q, paths in usable.items()}
    assert old.isdisjoint(counts)
    complete = old.union(counts)
    for axis in range(4):
        xs = {v[axis] for q in complete for v in q}
        assert max(xs)-min(xs) < 10
    return w, complete


def ring(x, axis):
    trans = [k for k in directions if abs(k) != abs(axis)]
    centre = {face(x, axis, i) for i in trans}
    groups = [cell(x, axis, i, j) for i, j in combinations(trans, 2)
              if abs(i) != abs(j)]
    assert len(centre) == 6 and len(groups) == 12
    assert len(set.union(*groups)) == 54
    return centre, groups


def check_abc():
    core, groups = ring(origin, 4)
    old = set.union(*groups)
    a, b, d, spokes = [], [], [], set()
    for x, t in [(origin, -4), (move(origin, 4), 4)]:
        spokes.update(face(x, t, i) for i in space)
        for i, j in pairs:
            a.append(cell(x, t, i, j)-{face(x, i, j), face(x, t, i), face(x, t, j)})
    for i, j in oriented:
        x = move(origin, i)
        spokes.add(face(x, 4, i))
        b.append(cell(x, 4, i, j)-{face(x, 4, i), face(x, 4, j)})
    for i, (j, k) in product(space, pairs):
        if abs(i) in (abs(j), abs(k)):
            continue
        x = move(origin, i)
        d.append(cell(x, 4, j, k)-{face(x, 4, j), face(x, 4, k)})
    both = old | spokes | set.union(*(a+b+d))
    assert len(core) == 6 and len(spokes) == 18 and len(both) == 312
    hits = Counter(q for p in a+b+d for q in p)
    assert set(hits).isdisjoint(old | spokes)
    assert Counter(hits.values()) == {1: 216, 2: 24}
    w, all_faces = add_layer(both)
    assert len(all_faces) == 498 and all(w[q] == 1 for q in old | spokes)
    for paths, weights in [(a, [1, 1, F(12, 11)]), (b, [1, 1, 1, F(9, 8)]),
                           (d, [F(1, 2), F(1, 2), 1, 1])]:
        assert len(paths) == 24
        assert all(sorted(F(w[q], hits[q]) for q in p) == weights for p in paths)
    print("shells     54 + 258 + 186 = 498, A/B/D each 24 weighted paths")
    return all_faces


def check_two(parallel):
    base = move(origin, 1) if parallel else origin
    t = 4 if parallel else 1
    common = face(origin, 1, 4)
    c1, g1 = ring(origin, 4)
    c2, g2 = ring(base, t)
    assert c1 & c2 == {common}
    centres = c1 | c2
    shared = [c for c in g1 if common in c]
    assert len(shared) == 4 and all(c in g2 for c in shared)
    old = set.union(*(g1+g2))
    hits = Counter(q for c in g1+g2 for q in c-centres if common not in c)
    assert set(hits).isdisjoint(set.union(*shared))
    assert max(hits.values()) <= 2
    assert sum(n == 2 for n in hits.values()) == (0 if parallel else 4)
    w, all_faces = add_layer(old)
    assert (len(old), len(all_faces)) == ((87, 371) if parallel else (83, 309))
    for c in shared:
        assert len(c-centres) == 3 and min(w[q] for q in c-centres) >= F(15, 14)
    for cubes, opposite, part in [(g1, face(origin, -1, 4), F(3, 5)),
                                  (g2, face(base, 1, t) if parallel else
                                   face(base, -4, t), F(2, 5))]:
        kinds = Counter()
        for c in cubes:
            if common in c:
                continue
            a = opposite in c
            kinds[a] += 1
            expect = [1, F(12, 11), F(9, 8), F(9, 8)] if a else [
                part, F(12, 11), F(10, 9), F(10, 9)]
            actual = sorted(w[q]*(part if hits[q] == 2 else 1) for q in c-centres)
            assert len(actual) == 4 and all(r >= s for r, s in zip(actual, expect))
        assert kinds == {False: 4, True: 4}
    print("two rings ", "parallel" if parallel else "perpendicular", len(old),
          "expanded", len(all_faces), "overlaps", sum(n == 2 for n in hits.values()))


def check_projection():
    """Exact quadratic identities by polarization of symbolic Gram matrices."""
    for i in space:
        mask = [(j, k) for j, k in oriented if i not in (j, k)]
        assert len(mask) == 16
        serial = lambda j, k: int(j == k)
        # Coefficients of each p_a . p_b obtained with the formal substitution
        # P_jk . P_jh = p_k . p_h, valid by orthogonality of left multiplication.
        for a, b in combinations(space, 2):
            coeff = sum(-F(2, len(row)) for j in space
                        for row in [[k for v, k in mask if v == j]]
                        if a in row and b in row)
            li = int({a, b} == {i, -i})
            t = serial(i, a) + serial(i, b)
            v = serial(-i, a) + serial(-i, b)
            assert coeff == (-F(1, 2)-F(4, 3)*int(a == -b)+F(13, 6)*li
                             + F(t, 2)-F(5*v, 6))
        assert sum(max(0, sum(v == j for v, k in mask)-1) for j in space) == (
            F(44, 3)-F(6, 4)-4+F(13, 6)+F(1, 2)-F(5, 6))
    print("projection 6 orientations, all 15 Gram coefficients and diagonal terms")


def check():
    check_abc()
    check_two(True)
    check_two(False)
    check_projection()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
