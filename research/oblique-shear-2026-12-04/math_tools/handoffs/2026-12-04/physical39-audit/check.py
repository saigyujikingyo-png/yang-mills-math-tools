"""Reproduce the finite probability models and original Wilson two-column bounds."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product

from sympy import I, Matrix, Rational as Q, diag, eye, zeros

from wilson import threshold


def conditional(population, labels):
    groups = defaultdict(list)
    for i, label in enumerate(labels):
        groups[label].append(i)
    means = {
        label: sum((population[i, :] for i in group), zeros(1, population.cols)) / len(group)
        for label, group in groups.items()
    }
    return Matrix.vstack(*(means[label] for label in labels))


def gram(a):
    return a.H * a / a.rows


def moments(records):
    old, added, trials, sources = zip(*records)
    g, m = Matrix(trials), Matrix(sources)
    return (g.H * m / g.rows, gram(m), gram(g), gram(conditional(g, old)),
            gram(conditional(m, added) - conditional(m, old)))


def semidefinite(a):
    for size in range(1, a.rows + 1):
        for indices in combinations(range(a.rows), size):
            if a.extract(indices, indices).det() < 0:
                return False
    return a == a.H


def verify_weighted(values, s):
    r, d, w, h, v = values
    assert semidefinite(d + s*v - (1+s)*r.H*(w+s*h).inv()*r)


def three_interval_test():
    # W and D are bounded by I, H by I/25, and s is 10.
    diagonal = (Q(3, 5), Q(7, 10))
    cross = (-Q(1, 20), Q(1, 20))
    determinants = []
    vertices = []
    for a, b, c, d, e, f in product(diagonal, cross, cross, cross, diagonal, cross):
        r = Matrix([[a, b, c], [d, e, f], [0, 0, Q(3, 5)]])
        determinants.append(r.det())
        vertices.append(r)
        assert semidefinite(11*r.T*r - 2*Q(7, 5)*eye(3))
    assert len(vertices) == 64 and min(determinants) > 0
    # Equal barycentric weights interpolate the midpoint. The determinant-weighted
    # inverse interpolation is exact even though the unweighted inverse is nonlinear.
    middle = sum(vertices, zeros(3)) / len(vertices)
    adj_sum = sum((v.det()*v.inv() for v in vertices), zeros(3))
    assert middle.inv() == adj_sum / sum(determinants)
    records = []
    for signs in product((-1, 1), repeat=6):
        x, z = signs[:3], signs[3:]
        m = tuple((3*a + 4*b)*Q(1, 5) for a, b in zip(x, z))
        records.append(((), x, x, m))
    values = moments(records)
    assert values == (Q(3, 5)*eye(3), eye(3), eye(3), zeros(3), Q(9, 25)*eye(3))
    verify_weighted(values, 10)
    return min(determinants), max(determinants)


def frozen_ray():
    e = Q(1, 16)
    records = []
    for x, y, z, t in product((-1, 1), repeat=4):
        records.append(((), (x, y, t), (x+t, y, x-t), (x-e*z, y, e*x+z)))
    values = moments(records)
    r, d, w, h, v = values
    c = Matrix([-e, 0, 1])
    assert r == Matrix([[1, 0, e], [0, 1, 0], [1, 0, e]])
    assert v[2, 2]/d[2, 2] == Q(1, 257)
    assert r*c == zeros(3, 1) and (c.T*v*c)[0] == 0 and (c.T*d*c)[0] > 0
    assert w == diag(2, 1, 2) and h == zeros(3)
    assert {Matrix([[1, 0, u], [0, a, 0], [1, 0, e]]).det()
            for u, a in product((0, 2*e), (1, 2))} == {-2*e, -e, e, 2*e}
    verify_weighted(values, 12)


def field_coefficients():
    records = []
    for s, x, y in product((-1, 1), repeat=3):
        records.append(((s,), (s, x, y), (x, y), (x, y, s*x)))
    values = moments(records)
    assert values[0] == Matrix([[1, 0, 0], [0, 1, 0]]) and values[4] == eye(3)
    by_field = [moments([r for r in records if r[0] == (sign,)])[0] for sign in (-1, 1)]
    assert all(r.rank() == 2 for r in by_field)
    assert sum((r.T*r for r in by_field), zeros(3))/2 == eye(3)
    weighted = moments([(a, j, (*g, a[0]*g[0]), m) for a, j, g, m in records])
    assert weighted == (eye(3), eye(3), eye(3), zeros(3), eye(3))
    verify_weighted(weighted, 5)

    # K draws X again conditional on S. With the J-measurable f=S*X, f*Kg=0
    # while K(f*g)=S. The source and weighted trial both equal S.
    ordinary = moments([((s,), (s, x), (x,), (s,)) for s, x in product((-1, 1), repeat=2)])
    wrong_pullout = moments([((s,), (s, x), (s*x*x,), (s,))
                             for s, x in product((-1, 1), repeat=2)])
    assert ordinary[3] == zeros(1)
    assert wrong_pullout == (eye(1), eye(1), eye(1), eye(1), zeros(1))


def other_obstructions():
    # Invertible raw response with all three sources already in A.
    old = []
    for signs in product((-1, 1), repeat=4):
        x = signs[:3]
        old.append((x, signs, x, x))
    values = moments(old)
    assert values == (eye(3), eye(3), eye(3), eye(3), zeros(3))
    verify_weighted(values, 17)

    # Positive lower endpoints of a response segment with a common parameter
    # across two rows do not certify its interior.
    dependent = lambda t: Matrix([[t, 1, 0], [1, t, 0], [0, 0, 1]])
    assert dependent(-2).det() == dependent(2).det() == 3 and dependent(1).det() == 0
    complex_min = [min(abs(t+I)**2, 4) for t in (-1, 0, 1)]
    assert complex_min == [2, 1, 2]

    # The third source remains unit-normalized as the only visible coefficient goes to zero.
    for n in (2, 5, 10, 40):
        visible, hidden = Q(2*n, n*n+1), Q(n*n-1, n*n+1)
        rows = []
        for x, y, z, t in product((-1, 1), repeat=4):
            rows.append(((), (x, y, z), (x, y, z), (x, y, visible*z+hidden*t)))
        values = moments(rows)
        assert values[0] == diag(1, 1, visible) and values[1] == eye(3)
        assert values[4] == diag(1, 1, visible**2)
        verify_weighted(values, 9)


def main():
    print("Three real rows, 64 vertices, determinant interval and V/D >= 1/10:",
          three_interval_test())
    frozen_ray()
    field_coefficients()
    other_obstructions()
    print("Frozen-ray, conditional weight, sign, cost and scale controls passed.")
    for box, t, s, expected in [(4, F(1, 5), 23000, 29159), (6, F(1, 5), 23000, 29241),
                                (4, F(7, 8), 14000, 43144), (6, F(0), 25000, 37226)]:
        checks, cutoff = threshold(box, t, s)
        assert (checks, cutoff) == (96, expected)
        print(f"Wilson L={box}, t={t}, s={s}, {checks} corners, V/D >= {cutoff}/10^9")


if __name__ == "__main__":
    main()
