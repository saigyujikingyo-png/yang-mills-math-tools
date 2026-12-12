"""Finite arithmetic and algebra checks for the round 53 double seams.

Run from the project root with python3 -B math_tools/handoffs/2026-12-12/pair53/check.py.
No files are written. This does not test an infinite-volume or continuum conclusion.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


def exp_bound(x):
    """Positive exponential series, summing degrees zero and one explicitly."""
    assert 0 <= x < 3
    return 1+x+x*x/(2*(1-x/3))


def local_bounds():
    # Tilted single sphere and two-link partition.
    for a in [Q(1, 5), Q(2, 5)]:
        for s in [-1, 1]:
            c = a+Q(s, 10)
            assert c*(1-c) >= Q(9, 100)
    assert 4*Q(1, 4)-9*Q(1, 4)**2-3*Q(1, 16) == Q(1, 4)
    assert 9*(1+Q(1, 16)) == Q(153, 16)
    assert Q(17*1024*163841, 10**10) < Q(29, 100)
    assert Q(1, 2)+20*(2+10**20//2) < 10**22
    assert (1+Q(1, 4))**4 < 3
    # Periodic columns. The extrema are on m=8 and beta_s=1/(50 m).
    q = Q(1, 32)
    tail = (1+q)/(1-q)**3-1
    assert tail == Q(4001, 29791)
    ratio = exp_bound(Q(8, 50))*(1+tail)/(1-tail)
    assert ratio < Q(31, 20)
    assert (ratio-1)/(ratio+1) < Q(11, 50)
    er = Q(64, 63)
    slope = (Q(1, 8)+2*er)/(1-2*Q(11, 50)*er)
    alpha = Q(12, 50)*slope
    assert alpha < Q(94, 100)
    assert slope*(1+er)+er < 20
    assert 40/(1-alpha) < 800
    assert Q(31, 20)**4*exp_bound(Q(32, 400)) < 7
    assert 14/(1-alpha) < 250
    print("columns rational bounds", "R <=", ratio, "alpha <=", alpha)


def scales():
    # FULL and SCALE. All quantities below denote powers of beta.
    shell = Q(1, 200)
    angle = 8*shell+Q(1, 100)
    assert angle == Q(1, 20)
    assert 4*shell+3*angle-Q(1, 2) == -Q(33, 100)
    assert 4*shell+5*angle-Q(1, 2) == -Q(23, 100)
    maximal = Q(1, 512)+Q(4, 8192)
    assert maximal == Q(5, 2048) < shell
    assert 8*maximal == Q(5, 256)
    assert 2*maximal-Q(1, 160) < -Q(1, 8192)
    short = Q(1, 1024)
    assert 4*short-Q(1, 100) < 0
    assert 4*short+4*angle-1 < 0
    assert 2*short+2*angle-Q(33, 100) < 0
    assert Q(3*1, 8*16) == Q(3, 128)
    assert 3*(Q(1, 6)/4)**2 == Q(1, 192)
    assert Q(22, 3*9) < 2
    # FULL interpolation coverage probability is bounded uniformly in R.
    assert Q(8, 1000)*(1-Q(7**3, 1000)) >= Q(1, 250)
    for k in range(1, 12):
        c = [0, 1]
        for j in range(2, k+1):
            c.append(4*(2+sum(comb(j, i)*c[i] for i in range(1, j))))
        assert c[k] <= 2**(k*k+5*k)
    print("scale windows", maximal, short, "covariance anchors", Q(3, 128), Q(1, 192))


def projection():
    # A degree-two coarse graph with two fine cells per vertex.
    vertices = range(4)
    edges = [(i, (i+1)%4) for i in vertices]
    orientations = list(product((0, 1), repeat=4))
    for occupied in product((0, 1), repeat=8):
        selected = [i for i, q in enumerate(occupied) if q]
        coarse = {i//2 for i in selected}
        hits = 0
        for bits in orientations:
            kept = set(vertices)
            for edge, bit in zip(edges, bits):
                kept.discard(edge[bit])
            hits += int(coarse <= kept)
        adjacent = any(a in coarse and b in coarse for a, b in edges)
        keep_prob = Q(hits, len(orientations))
        assert keep_prob == (0 if adjacent else Q(1, 4)**len(coarse))
        # Extract the diagonal coefficient in the two independent masks.
        restored = keep_prob * 4**len(coarse) if len(coarse) == len(selected) else 0
        assert restored == int(not adjacent and len(coarse) == len(selected))
    for d in range(1, 10):
        z = Q(217, 2)
        nodes = [Q(i, d) for i in range(d+1)]
        weights = [prod((z-u)/(v-u) for u in nodes if u != v) for v in nodes]
        for degree in range(d+1):
            assert sum(w*v**degree for w, v in zip(weights, nodes)) == z**degree
    print("256 support masks and exact signed interpolation through degree 9")


def quaternion_product(a, b):
    r, x, y, z = a
    s, u, v, w = b
    return (r*s-x*u-y*v-z*w, r*u+x*s+y*w-z*v,
            r*v+y*s+z*u-x*w, r*w+z*s+x*v-y*u)


def ring_value(qs):
    r = (1, 0, 0, 0)
    for q in qs:
        r = quaternion_product(r, q)
    return r[0]


def mixture():
    # Directed edge variables, so reverse-edge conjugations are already absorbed.
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    x = [basis[0], basis[1], basis[3], (Q(1, 2),)*4]
    y = [basis[2], basis[0], basis[3], basis[1]]
    midpoint = [tuple(Q(u+v, 2) for u, v in zip(a, b)) for a, b in zip(x, y)]
    values = [ring_value([y[i] if s[i] else x[i] for i in range(4)])
              for s in product((0, 1), repeat=4)]
    assert ring_value(midpoint) == Q(sum(values), 16)
    for number in range(1, 5):
        for subset in combinations(range(4), number):
            squared = 0
            for axes in product(range(4), repeat=number):
                factors = midpoint.copy()
                for index, axis in zip(subset, axes):
                    factors[index] = tuple(Q(a, 2) for a in basis[axis])
                squared += ring_value(factors)**2
            assert squared <= 1
    # Independent artificial blocks. Check the centered Bernoulli expansion
    # against direct finite summation of the threshold law, including cross terms.
    n, mu, threshold = 6, Q(5, 8), 3
    moment = sum(comb(n, i)*mu**i*(1-mu)**(n-i) for i in range(threshold, n+1))
    coeff = []
    for k in range(n+1):
        vals = [sum(comb(n-k, j)*mu**j*(1-mu)**(n-k-j)
                    for j in range(n-k+1) if j+i >= threshold) for i in range(k+1)]
        coeff.append(sum((-1)**(k-i)*comb(k, i)*vals[i] for i in range(k+1)))
    assert coeff[0] == moment
    assert sum(comb(n, k)*coeff[k]**2*(mu*(1-mu))**k
               for k in range(1, n+1)) == moment*(1-moment)
    print("16 loop choices, 15 derivative subsets, threshold mean", moment)


def dyadic():
    # At each scale the 3D trilinear interpolant gives a convex combination
    # of the eight corners. Check orthogonal-corner noncollapse exactly.
    for node in product(range(9), repeat=3):
        weights = [prod(Q(i if bit else 8-i, 8) for bit, i in zip(corner, node))
                   for corner in product((0, 1), repeat=3)]
        assert sum(weights) == 1
        assert sum(t*t for t in weights) >= Q(1, 8)
    for depth in range(1, 20):
        # Convolution r/s has l2 norm at most 2 as an operator.
        w = [Q((-2)**(i%3), 1+i) for i in range(depth)]
        result = [sum(q*Q(1, 2**(j-i)) for j, q in enumerate(w) if j >= i)
                  for i in range(depth)]
        assert sum(t*t for t in result) <= 4*sum(t*t for t in w)
    print("729 dyadic vertices and 19 weighted finite sums")


def integrity():
    folder = Path(__file__).resolve().parent
    for name, sections in [("FULL", 7), ("COLUMNS", 4), ("PAIR", 4),
                           ("NEAR", 6), ("MIXTURE", 3), ("SCALE", 4)]:
        source = (folder/(name+".md")).read_text(encoding="utf8")
        assert source.startswith("# ")
        assert source.count("\n## ") == sections, name
        for n in range(1, sections+1):
            assert "\n## "+str(n)+"　" in source, (name, n)
        assert source.count(r"\[") == source.count(r"\]"), name
        assert source.count(r"\(") == source.count(r"\)"), name
    print("all 28 sections present")


if __name__ == "__main__":
    local_bounds()
    scales()
    projection()
    mixture()
    dyadic()
    integrity()

