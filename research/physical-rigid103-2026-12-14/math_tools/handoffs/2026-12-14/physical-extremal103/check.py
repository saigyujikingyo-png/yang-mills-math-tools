"""Exact read-only checks for the diagonal comparison and the two criteria."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
DOC = (HERE / "README.md").read_text(encoding="utf-8")
TABLES = [block.strip().splitlines() for block in DOC.split("\n\n")
          if block.startswith("| ")]
assert len(TABLES) == 3


def cells(row):
    return [x.strip().replace("−", "-") for x in row.strip("|").split("|")]


def coeffs(rows):
    keys, values = cells(rows[0])[1:], cells(rows[2])[1:]
    assert len(set(keys)) == len(keys) == len(values)
    return {key: int(value) for key, value in zip(keys, values)}


W = coeffs(TABLES[0])
C = coeffs(TABLES[1])
D = {"04": 18, "14": 3, "35": 18}
PAIRS = [(a, b, int(k), int(m)) for a, b, k, m in
         map(cells, TABLES[2][2:])]


def geometry():
    # Physical periods are measured in units of t. Diagonal area pays 1/2.
    def det(a, b):
        return a[0]*b[1]-a[1]*b[0]

    def original(u, v):
        assert (u-v) % 2 == 0
        return (u-v)//2, (u+v)//2

    a, b, c = (2, 2), (0, 4), (2, 0)
    assert abs(det(a, b)) == abs(det(c, b)) == 8
    assert original(*a) == (0, 2)
    assert original(*b) == (-2, 2)
    assert original(*c) == (1, 1)
    assert abs(det(original(*c), original(*b))) == 4
    assert Q(a[1], b[1]) == Q(1, 2)
    assert tuple(i+2*j for i, j in zip(original(*b), original(*c))) == (0, 4)
    assert Q(original(*c)[1], 4) == Q(1, 4)
    for t in (8, 16, 24):
        pieces = {(i, j) for i in range(2*t) for j in range(4*t)
                  if (i-j) % 2 == 0}
        assert len(pieces) == 4*t*t
        assert {(x % (2*t), y % (2*t)) for x, y in
                (original(*p) for p in pieces)} == set(product(range(2*t), repeat=2))
        # In the untilted coordinates the unseamed diagonal rectangle
        # has generator (t,t). Reduce first by that vector, then by (0,4t).
        assert {(x % t, (y - (x//t)*t) % (4*t)) for x, y in
                (original(*p) for p in pieces)} == set(product(range(t), range(4*t)))

    def dual(*x):
        v = sorted(x)[2]
        m = v.bit_length()-1
        z = tuple(Q(i, 2**m) for i in x)
        return m+1+sum(Q((-1)**(j+1), 2**j-1)*sum(map(prod, combinations(z, j)))
                       for j in range(1, 5))

    assert dual(1, 4, 8, 32)-dual(2, 2, 8, 32) == -Q(1, 84)
    print("diagonal lattice, half and quarter twists, old dual defect -1/84")


def finite_wilson():
    # On X x T x 1 x 1 for Z_2 gauge theory, the two spectator link fields
    # are independent Ising spins.  The pure two-dimensional gauge and
    # spectator plaquette factors at fixed area are common to all three boxes.
    def spin_sum(t, x, shift):
        def site(i, j):
            return (i % t)*x+(j+(i//t)*shift) % x

        edges = [(site(i, j), site(i+p, j+q))
                 for i, j in product(range(t), range(x))
                 for p, q in ((1, 0), (0, 1))]
        # Each oriented positive link contributes its own weight, also when
        # distinct periodic links have the same unordered pair of endpoints.
        weights = [5**(len(edges)-k)*3**k for k in range(len(edges)+1)]
        total = 0
        for mask in range(1 << (t*x)):
            cuts = sum(((mask >> u) ^ (mask >> v)) & 1 for u, v in edges)
            total += weights[cuts]
        return total

    sums = [spin_sum(*args) for args in ((4, 4, 0), (2, 8, 2), (2, 8, 0))]
    assert sums == [1381419103819182842642432,
                    1439055226292450042642432,
                    2204485446798597104402432]
    assert sums[0] < sums[1] < sums[2]
    print("finite Z2 Wilson test, 3 spin sums", *sums)



def dual_extension():
    raw = (HERE / "DUAL.md").read_text(encoding="utf-8").split("~~~text")[1].split("~~~")[0]
    nums = list(map(int, raw.split()))
    triples = list(combinations_with_replacement(range(6), 3))
    assert len(nums) == len(triples) == 56
    table = dict(zip(triples, nums))

    def H(*indices):
        m = min(indices)
        _, a, b, c = sorted(i-m for i in indices)
        extra = table[a, b, c] if c <= 5 else 33000*4**(c-6)
        return 330*m+extra

    assert H(0, 2, 3, 5)-H(1, 2, 3, 4) == 450
    assert Q(450, 330) == Q(15, 11)
    cv, sch = 0, 0
    for triple in combinations_with_replacement(range(8), 3):
        for j in range(6):
            assert 2*H(*triple, j)-3*H(*triple, j+1)+H(*triple, j+2) >= 0
            cv += 1
        for i in range(8):
            values = (*triple, i)
            assert H(*(x+1 for x in values))-H(*values) == 330
            for a, b in combinations(range(4), 2):
                left, right = sorted((a, b), key=lambda q: values[q])
                if values[left] == values[right]:
                    continue
                changed = list(values)
                changed[left] += 1
                changed[right] -= 1
                assert H(*values) >= H(*changed)
                sch += 1
    print("finite-certificate dual, width <= 7,", cv, "convexity and",
          sch, "balancing tests, exact ratio 15/11")



def add(*terms):
    out = Counter()
    for a, values in terms:
        for key, x in values.items():
            out[key] += Q(a)*x
    return {k: x for k, x in out.items() if x}


def U(code, n=0):
    return {tuple(sorted(n+int(x) for x in code)): Q(1)}


def cr(code, n=0):
    abc, j = code[:3], int(code[3])
    return add(*[(v, U(abc+str(j+i), n)) for i, v in enumerate((2, -3, 1))])


def dr(code, n=0):
    return add((1, U("02"+code, n)), (-1, U("11"+code, n)))


def pot(n):
    return add(*[(v, U(k, n)) for k, v in W.items()])


def ordinary(n):
    return add((1, U("0235", n)), (-1, U("0123", n+1)))


def identity():
    assert len(C) == 17 and min(C.values()) > 0
    assert len(W) == 14 and sum(W.values()) == 60
    assert sum(C.values()) == 240
    assert sum(v*2**sum(map(int, i)) for i, v in W.items()) == 0
    assert not add((44, ordinary(0)), (1, pot(0)), (-1, pot(1)),
                   *[(-v, cr(k)) for k, v in C.items()],
                   *[(-v, dr(k)) for k, v in D.items()])
    assert Q(44, 60) == Q(11, 15)
    print("identity (3), 14 potential terms, 17 curvatures, 3 diagonal comparisons")


def local():
    # Each pivot row is a rational combination of local O(v) residuals.
    pivots = {}

    def reduce_vec(vec):
        while vec and (t := min(vec)) in pivots:
            vec = add((1, vec), (-vec[t], pivots[t]))
        return vec

    for n in range(-3, 4):
        for row in [ordinary(n)] + [cr(k, n) for k in C] + [dr(k, n) for k in D]:
            row = reduce_vec(row)
            if row:
                t = min(row)
                pivots[t] = add((1/row[t], row))

    def Y(n):
        return add((2, U("0011", n)), (-1, U("0111", n)))

    def c(n):
        return add((1, U("0111", n)), (-1, U("0011", n)))

    def defect(code):
        vol = 2**sum(map(int, code))
        return add((1, U(code)), (-1, Y(0)), (-Q(vol, 4), c(0)))

    assert not reduce_vec(add((1, Y(1)), (-1, Y(0))))
    assert not reduce_vec(add((1, c(1)), (-16, c(0))))
    assert not reduce_vec(add((1, pot(0)), (-60, Y(0))))
    vertices = {"".join(z) for z in combinations_with_replacement("012", 4)}
    missing = {"0022", "0222"}
    for code in (vertices - missing) | set(W) | {"0235", "0123", "1234", "1235"}:
        assert not reduce_vec(defect(code)), code
    assert 2**(sum(map(int, "0235"))-2) == 256
    assert 2**(sum(map(int, "1235"))-2) == 512
    # Both missing lower bounds follow from (2).
    for code, pair in (("0022", "02"), ("0222", "22")):
        assert not reduce_vec(add((1, defect(code)), (-1, dr(pair))))
    # The upper bounds are positive combinations of ordinary convexity.
    upper = {
        "0022": [("0021", Q(3, 7)), ("0022", Q(1, 7))],
        "0222": [("0221", Q(1, 3)), ("0231", Q(7, 45)),
                 ("0232", Q(1, 15)), ("0233", Q(1, 45))]
    }
    for code, rows in upper.items():
        assert all(v > 0 for _, v in rows)
        assert not reduce_vec(add((1, defect(code)), *[(v, cr(k)) for k, v in rows]))
    print("local recovery (5), rank", len(pivots), "all", len(vertices),
          "symmetric grid vertices and the factor 16")


def matching():
    use = Counter()
    for r, s, k, m in PAIRS:
        assert m > 0
        use[r] += m
        use[s] += m
        a, b, c, j = map(int, r)
        d, e, f, g = map(int, s)
        delta = (d+k-a, e+k-b, f+k-c)
        assert min(delta) >= -1 and max(delta) <= 2
        assert sum(delta)-(g+k-j) == 1
        assert sum(x+1 for x in delta)-(g+k-j+1) == 3
        assert sum(2-x for x in delta)-(j+2-k-g) == 3

        def corr(n):
            return {n+t: (1 if k > 0 else -1)
                    for t in range(min(0, k), max(0, k))}
        assert not add((1, corr(1)), (-1, corr(0)), (-1, {k: 1}), (1, {0: 1}))
    assert use == C
    h = 1+Q(sum(p[3] for p in PAIRS), 60)
    assert h == 3 and Q(11, 15)/h == Q(11, 45)
    print("pairing (12), 120 pairs, all row counts, shifts, and 11/45")


def scalar():
    p = {1: 1, 2: -3, 4: 6, 8: -4}
    assert not add((1, p), (-1, {1: 1, 2: -1}), (1, {2: 2, 4: -2}),
                   (-1, {4: 4, 8: -4}))
    coefficients = [sum(a*comb(11-j, k+1-j) for j, a in p.items() if j <= k+1)
                    for k in range(11)]
    assert coefficients == [1, 7, 18, 18, 0, 0, 42, 74, 51, 13, 0]
    cases = []
    for i, j, k in product(range(2), repeat=3):
        # i, j, 1-k indicate omega < v_(n-1), v_n, v_(n+1).
        if i <= j <= 1-k:
            cases.append(add((1, {0: 1}), (j, {1: 1, 0: -1}),
                             (i, {3: 1, 2: -1}), (-k, {-1: 1, -2: -1})))
    assert cases == [{0: 1}, {0: 1, -1: -1, -2: 1},
                     {1: 1}, {1: 1, 2: -1, 3: 1}]
    # Relaxing the allowed shift by a second step can give a negative density.
    z = Q(7, 8)
    assert sum((-1)**i*r*(z**r-z**(2*r))
               for i, r in enumerate((2, 4, 8, 16, 32))) < 0
    V = lambda z: 2*z-z*z
    F = lambda z: V(z)-V(z*z)
    for z in (Q(1, 2), Q(7, 8), Q(99, 100)):
        assert F(z**2)+F(z) == V(z)-V(z**4)
    print("scalar (8), all four cut orders, ideal equality, wider-shift control fails")


def local_pair_controls():
    # Direct rational evaluation of (10) and (19). Each of the four cut
    # orders occurs, including a plateau, an earlier and a later crossing.
    total = [0, 0]
    for q in (Q(16, 17), Q(63, 64), Q(1, 2)):
        grid = (0, 1, 2, 3, 5, 8)
        v = {j: 2*q**j-q**(2*j) for j in range(32*max(grid)+1)}
        f = {j: v[j]-v[2*j] for j in range(16*max(grid)+1)}

        def height(x, y, ym):
            lo = f[y]-f[x//2] if y < x//2 else 0
            hi = f[ym]-f[2*x] if ym > 2*x else 0
            h = v[2*x]-lo+hi
            return h, 4*v[2*x]+f[2*x]-5*lo+5*hi

        for a, b in combinations_with_replacement(grid, 2):
            for c, d, e in combinations_with_replacement(grid, 3):
                if c > b or e < a:
                    continue
                x, x1, ym, y, y1 = 8*a, 2*b, 16*c, 4*d, e
                h, j = height(x, y, ym)
                hp, jp = height(x1, y1, y)
                assert hp-h <= f[x]+f[y]
                assert jp-j <= 4*f[x]-f[2*x]+5*f[y]
                total[0] += 1
                if a == b == c == d == e:
                    assert hp-h == f[x]+f[y]
                    assert jp-j == 4*f[x]-f[2*x]+5*f[y]
                    total[1] += 1
    print("direct rational checks (10) and (19),", total[0],
          "windows,", total[1], "specified equalities")



def signed():
    doc = (HERE / "SIGNED.md").read_text(encoding="utf-8")
    table = [cells(row) for row in doc.splitlines() if row.startswith("|")][2:]
    weights = [(r, s, int(k), int(v)) for r, s, k, v in table]
    M, P = 3368671875, 4805343750
    assert sum(m for _, _, _, m in weights)*2 == P
    assert Q(M, 3*P) == Q(23955, 102514) < Q(4, 17)
    potential = {code: int(v) for v, code in re.findall(r"([+-]?\d+)\[(\d{4})\]", doc)}
    assert len(potential) == 12 and sum(potential.values()) == P
    assert sum(v*2**sum(map(int, code)) for code, v in potential.items()) == 0
    rows = [(M, ordinary(0))]
    for code, v in potential.items():
        rows.extend(((v, U(code)), (-v, U(code, 1))))
    for lm, v in (("04", 1165734375), ("15", 375187500), ("35", 1165734375)):
        rows.append((-v, dr(lm)))
    for r, s, k, m in weights:
        assert r in C and m > 0
        a, b, c, j = map(int, r)
        d, e, f, g = map(int, s)
        delta = (d+k-a, e+k-b, f+k-c)
        assert min(delta) >= -1 and max(delta) <= 2
        assert sum(delta)-(g+k-j) == 1
        nxt = r[:3]+str(j+1)
        rows.extend(((-4*m, cr(r)), (m, cr(nxt)), (-5*m, cr(s))))
    assert not add(*rows)
    # Signed density in (19), after dividing by 2*x*exp(-x).
    for degree, group in ((28, (4, -5, 5)), (15, (5, -5, 5, -1))):
        poly = Counter()
        for i, coeff in enumerate(group):
            j = 2**i
            poly[j-1] += coeff*j
            poly[2*j-1] -= coeff*j
        bern = [sum(v*comb(degree-j, k-j) for j, v in poly.items() if k >= j)
                for k in range(degree+1)]
        assert min(bern[:-1]) > 0 and bern[-1] == 0
    # Signed exponential conversion (21).
    assert add((4, {1: 2, 2: -3, 4: 1}), (-1, {2: 2, 4: -3, 8: 1})) == {
        1: 8, 2: -14, 4: 7, 8: -1}
    heat = lambda t: 1+Q(2**18, 16**t)
    assert heat(1)**8*heat(4)**7 < heat(2)**14*heat(8)
    print("signed differences, 15 pairs, both density polynomials, 23955/102514")



def sparse():
    l1, l2 = Q(23955, 102514), Q(11, 15)
    r = Q(357221, 2304987)
    assert (1-r)*l1+r*l2 == Q(14, 45)
    assert Q(15, 100) < r < Q(16, 100)
    assert sum(Q(4, t)**2 for t in (4, 8, 32)) == Q(81, 64)
    for k in range(20):
        assert 16**k*sum(Q(4, t*2**k)**2 for t in (4, 8, 32)) == Q(81, 64)*4**k
    for radius in range(4, 12):
        for length in range(1, 12):
            density = Q(length, 2*radius+1)
            assert Q(length+1, 4*(2*radius+1)) <= density/2
            assert Q(length+1, 8*(2*radius+1)) <= density/4
    print("sparse exceptions, exact 45/14 fraction", r, "and pressure factor 81/64")



if __name__ == "__main__":
    for name in ("README.md", "DUAL.md", "SIGNED.md", "SPARSE.md"):
        doc = (HERE / name).read_text(encoding="utf-8")
        for link in re.findall(r"\]\(([^)]+)\)", doc):
            assert (HERE / link.split("#")[0]).is_file(), link
        assert doc.count(r"\[") == doc.count(r"\]")
        assert doc.count(r"\(") == doc.count(r"\)")
    geometry()
    finite_wilson()
    dual_extension()
    identity()
    local()
    scalar()
    matching()
    local_pair_controls()
    signed()
    sparse()

