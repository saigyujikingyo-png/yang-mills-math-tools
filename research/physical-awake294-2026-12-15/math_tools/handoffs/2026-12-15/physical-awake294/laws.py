"""Deterministic algebra checks. The assertions do not simulate Wilson fields."""

from itertools import product
from math import dist, exp, fsum, isclose, prod, sqrt
from random import Random

rng = Random(294)
one = (1.0, 0.0, 0.0, 0.0)


def unit():
    v = [rng.gauss(0, 1) for _ in range(4)]
    length = sqrt(sum(x * x for x in v))
    return tuple(x / length for x in v)


def mul(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(q):
    return q[0], -q[1], -q[2], -q[3]


def word(*q):
    result = one
    for item in q:
        result = mul(result, item)
    return result


# Two adjacent squares have no vertex of degree above three.
# Uniform signed coordinate vectors integrate degrees 0..3 on S^3 exactly.
q8 = tuple(tuple(sign * int(i == j) for i in range(4))
           for j in range(4) for sign in (-1, 1))
edges = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
cycles = [(1, 6, -3, -5), (2, 7, -4, -6), (1, 2, 7, -4, -3, -5)]
Y = [unit() for _ in edges]
M = [unit() for _ in edges]
rho = [.12 + .012 * i for i in range(len(edges))]


def loop(values, cycle):
    return word(*(values[i-1] if i > 0 else inv(values[-1-i]) for i in cycle))


def projection():
    # One-link densities 1 + 4 rho Re(Y M^-1), with general noncommuting M.
    table = [[[1 + 4*rho[e]*word(inv(x), Y[e], y, inv(M[e]))[0]
               for y in q8] for x in q8] for e in range(len(edges))]
    projected = fsum(prod(table[e][h[i]][h[j]] for e, (i, j) in enumerate(edges))
                     for h in product(range(8), repeat=6)) / 8**6
    # The two small cycles can never be multiplied as disjoint supports.
    coeff = [4*prod(rho[abs(i)-1] for i in C)*loop(M, C)[0] for C in cycles]
    expected = 1 + fsum(a * loop(Y, C)[0] for a, C in zip(coeff, cycles))
    assert isclose(projected, expected, abs_tol=2e-14, rel_tol=0)
    # Gauge fix Y to a tree. The two remaining Haar links have degree <= 2.
    # Change of variables from tree to loop coordinates preserves Haar.
    terms = [(x[0], y[0], mul(x, y)[0]) for x in q8 for y in q8]
    for i, j in product(range(3), repeat=2):
        assert fsum(t[i]*t[j] for t in terms)/64 == (i == j)/4
    second = fsum((1 + sum(a*b for a, b in zip(coeff, t)))**2 for t in terms)/64
    assert isclose(second, 1 + sum(a*a for a in coeff)/4, abs_tol=1e-14, rel_tol=0)
    assert second <= exp(sum(a*a for a in coeff)/4)
    print(f"Two-square Haar integration, discrepancy {abs(projected-expected):.3g}")
    print(f"Second moment {second:.14f}")


def swap_check():
    # At every swap both common transports stay in the same ordered product.
    rows, cols = 5, 7
    A = [[unit() for _ in range(cols)] for _ in range(rows+1)]
    B = [[unit() for _ in range(cols+1)] for _ in range(rows)]

    def path(p):
        i = j = 0
        v = one
        for t in p:
            v = mul(v, A[i][j] if t == "x" else B[i][j])
            i += t == "y"
            j += t == "x"
        return v

    p = "x"*cols + "y"*rows
    start = path(p)
    used = set()
    cost = 0
    error = 0
    while "xy" in p:
        r = p.index("xy")
        i, j = p[:r].count("y"), p[:r].count("x")
        assert (i, j) not in used
        used.add((i, j))
        new = p[:r] + "yx" + p[r+2:]
        gap = dist(one, word(A[i][j], B[i][j+1], inv(A[i+1][j]), inv(B[i][j])))
        error = max(error, abs(gap - dist(path(p), path(new))))
        cost += gap
        p = new
    assert len(used) == rows * cols
    assert error < 1e-13 and dist(start, path(p)) <= cost + 1e-13
    print(f"Ordered swaps {len(used)}, largest discrepancy {error:.3g}")


if __name__ == "__main__":
    projection()
    swap_check()
