"""Cartan reflections, center cosets and metric checks for ORBITS."""
from fractions import Fraction as F
from itertools import product


def cartan(kind, n):
    """Use A_ij = alpha_i(alpha_j^vee) and long roots of squared length two."""
    length = [F(2)]*n
    edges = [(i, i+1) for i in range(n-1)]
    if kind == "B":
        length[-1] = F(1)
    elif kind == "C":
        length[:-1] = [F(1)]*(n-1)
    elif kind == "D":
        edges[-1] = (n-3, n-1)
    elif kind == "E":
        edges = [(0, 2), (1, 3)] + [(i, i+1) for i in range(2, n-1)]
    elif kind == "F":
        length = [F(2), F(2), F(1), F(1)]
    elif kind == "G":
        length = [F(2, 3), F(2)]
    else:
        assert kind == "A"
    a = [[2*int(i == j) for j in range(n)] for i in range(n)]
    for i, j in edges:
        a[i][j] = -int(max(1, length[i]/length[j]))
        a[j][i] = -int(max(1, length[j]/length[i]))
    return a, length


def inverse(a):
    n = len(a)
    m = [[F(v) for v in row]+[F(i == j) for j in range(n)]
         for i, row in enumerate(a)]
    det = F(1)
    for j in range(n):
        pivot = m[j][j]
        assert pivot > 0
        det *= pivot
        m[j] = [x/pivot for x in m[j]]
        for i in range(n):
            if i != j:
                m[i] = [x-m[i][j]*y for x, y in zip(m[i], m[j])]
    return det, [row[n:] for row in m]


def reflected(a, length):
    n = len(a)
    todo = [(tuple(int(i == j) for j in range(n)), length[i]) for i in range(n)]
    roots = {}
    while todo:
        c, ell = todo.pop()
        if c in roots:
            assert roots[c] == ell
            continue
        roots[c] = ell
        for j in range(n):
            step = sum(c[i]*a[i][j] for i in range(n))
            if step:
                d = list(c)
                d[j] -= step
                todo.append((tuple(d), ell))
    return roots


def factors(a, roots, deleted):
    """Rank, total roots and largest ambient squared length for each factor."""
    unseen = set(range(len(a)))-{deleted}
    out = []
    while unseen:
        comp = {unseen.pop()}
        while True:
            more = {i for i in unseen if any(a[i][j] for j in comp)}
            if not more:
                break
            comp.update(more)
            unseen.difference_update(more)
        points = [ell for c, ell in roots.items()
                  if all(x == 0 or j in comp for j, x in enumerate(c))]
        out.append((len(comp), len(points), max(points)))
    return sorted(out)


def expected(kind, n):
    if kind == "A":
        return n*(n+1), 2*(n+1), {j: 2*j*(n+1-j) for j in range(1, n+1)}
    if kind == "B":
        return 2*n*n, 4*n-2, {1: 4*n-2}
    if kind == "C":
        return 2*n*n, 2*n+2, {n: n*(n+1)}
    if kind == "D":
        return 2*n*(n-1), 4*n-4, {1: 4*n-4, n-1: n*(n-1), n: n*(n-1)}
    return {("E", 6): (72, 24, {1: 32, 6: 32}), ("E", 7): (126, 36, {7: 54}),
            ("E", 8): (240, 60, {}), ("F", 4): (48, 18, {}),
            ("G", 2): (12, 8, {})}[kind, n]


def expected_factors(kind, n, j):
    if kind == "A":
        return sorted((r-1, r*(r-1), 2) for r in [j, n+1-j] if r > 1)
    if kind == "B":
        return [(n-1, 2*(n-1)**2, 1 if n == 2 else 2)]
    if kind == "C":
        return [(n-1, (n-1)*n, 1)]
    if kind == "D":
        return [(n-1, 2*(n-1)*(n-2) if j == 1 else (n-1)*n, 2)]
    assert kind == "E"
    return [(5, 40, 2)] if n == 6 else [(6, 72, 2)]


def add(x, y):
    return tuple((a+b) % 1 for a, b in zip(x, y))


def subgroup(generators, zero):
    s, todo = {zero}, [zero]
    while todo:
        x = todo.pop()
        for y in generators:
            z = add(x, y)
            if z not in s:
                s.add(z)
                todo.append(z)
    return frozenset(s)


def centers(kind, n, elements, nodes):
    zero = elements[0]
    classes = set(elements)
    assert len(elements) == len(classes)
    assert all(add(x, y) in classes for x, y in product(elements, repeat=2))
    if kind == "D":
        v, s, c = elements[1:]
        assert add(v, s) == c
        assert add(c, c) == add(s, s) == (v if n % 2 else zero)
    elif len(elements) > 1:
        assert subgroup([elements[1]], zero) == classes
    chars = subgroup(list(zip(*elements)), (F(0),)*len(elements))
    assert len(chars) == len(elements)
    subgroups = {subgroup([x], zero) for x in elements}
    subgroups.add(frozenset(classes))
    count = 0
    charge = {zero: 0, **dict(zip(elements[1:], nodes.values()))}
    for deck in subgroups:
        # Compare all quotient increments, even if no character detects
        # their individual cost as its lowest action.
        minimum = {x: min(charge[add(x, y)] for y in deck) for x in elements}
        for x, y in product(elements, repeat=2):
            if minimum[x] and minimum[y]:
                assert minimum[x] + minimum[y] > minimum[add(x, y)]
        for chi in chars:
            if not any(chi) or any(y and x in deck for x, y in zip(elements, chi)):
                continue
            # Only the least-norm lifts of each deck coset are admissible.
            candidates = {}
            for j, x, y in zip(nodes, elements[1:], chi[1:]):
                if y:
                    coset = frozenset(add(x, z) for z in deck)
                    candidates[coset] = min(candidates.get(coset, 10**6), nodes[j])
            want = min(nodes.values())
            if kind == "D" and chi[1] == 0:
                want = n*(n-1)
            assert min(candidates.values()) == want
            count += 1
    return count


def check():
    families = [(k, n) for k, low in [("A", 1), ("B", 2), ("C", 2), ("D", 4)]
                for n in range(low, 11)]
    families += [("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2)]
    choices = 0
    for kind, n in families:
        a, lengths = cartan(kind, n)
        det, inv = inverse(a)
        roots = reflected(a, lengths)
        count, cas, nodes = expected(kind, n)
        assert len(roots) == count and sum(roots.values()) == n*cas
        found = {j+1: sum(c[j] != 0 for c in roots)
                 for j in range(n) if max(c[j] for c in roots) == 1}
        assert nodes == found and det == len(nodes)+1
        elements = [(F(0),)*n]
        for j, q in nodes.items():
            idx = j-1
            assert q == cas*2*inv[idx][idx]/lengths[idx]
            assert factors(a, roots, idx) == expected_factors(kind, n, j)
            elements.append(tuple(row[idx] % 1 for row in inv))
        choices += centers(kind, n, elements, nodes)
    print("exact Cartan and center tests, diagrams / quotient characters",
          len(families), choices)


if __name__ == "__main__":
    check()

