"""Run the integer bounds and separate consistency checks for K1--K23."""
from fractions import Fraction as F
from itertools import permutations, product
from math import cos, exp, prod, sin, sqrt, pi, log2
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
import box


def heat(length, r, angle):
    return sum(exp(-r*(2-2*cos((2*pi*j + angle)/length))) for j in range(length))


def thermal_forms():
    # K14. Compare the derivative of the full product to the partial fractions.
    count = 0
    for n, a, s in product([4, 5, 8, 11, 16], [.17, .81, 1.9, 2.7], [.03, .43, 1.2]):
        angles = [(2*pi*j+a)/n for j in range(n)]
        p = [s+2-2*cos(x) for x in angles]
        num = prod(p)*sum(2*sin(x)/n/y for x, y in zip(angles, p))
        assert abs(num-2*sin(a)) < 2e-6
        count += 1
    # K7, K11. Nonnegative heat gains and strict synchronized-axis bounds.
    for r in [2.5, 9., 31.]:
        dims = [4, 6, 7]
        def value(u):
            return prod(heat(N, r, a) for N, a in zip(dims, u))
        F0 = value((0.,)*3)
        for x, y in [((1., 0., .7), (0., 2., .8)), ((.6, .7, 0.), (.6, -.9, 0.))]:
            plus = [a+b for a, b in zip(x, y)]
            minus = [a-b for a, b in zip(x, y)]
            assert F0-value(x)-value(y)+(value(plus)+value(minus))/2 > 0
        for k in [2, 3]:
            v = heat(4, r, .64)/heat(4, r, 0.)
            assert 1-v < 1-v**k < k*(1-v)
    print("K7, K11, K14 heat factor checks, determinant derivatives", count)


def common_orbit():
    # A_3. Shifted eigenangles on each axis can use a *common* Weyl
    # permutation. The averaged kinetic cross term vanishes exactly.
    a = [[-3, 1, 1, 1], [1, -1, 1, -1], [0]*4]
    b = [[1, 1, -3, 1], [0]*4, [1, 1, -1, -1]]
    P = list(permutations(range(4)))
    assert not sum(x[k]*y[p[k]] for p in P for x, y in zip(a, b) for k in range(4))
    assert any(any(x[0] != x[1] for x in a)
               and any(y[p[0]] != y[p[1]] for y in b) for p in P)
    # K12. Check that no two distinct minuscule lines share their zero roots.
    for family, n in [('A', 4), ('B', 4), ('C', 4), ('D', 4), ('D', 6), ('E', 6), ('E', 7)]:
        a, lengths = roots.cartan(family, n)
        sigma = roots.reflected(a, lengths)
        nodes = roots.expected(family, n)[2]
        support = [frozenset(c for c in sigma if c[j-1]) for j in nodes]
        assert all(not u.issubset(v) for j, u in enumerate(support)
                   for k, v in enumerate(support) if j != k)
        for j in nodes:
            assert sum(c[j-1] != 0 for c in sigma) == nodes[j]
    print("common Weyl action, kinetic cancellation and minuscule support OK")


def shapes():
    cases = 0
    for l, M, L in product([4, 5, 12, 31, 200, 10000], repeat=3):
        if not l <= M <= L:
            continue
        V = L*M*l
        def B(s):
            return prod(max(1, F(k, s)) for k in (l, M, L))
        for s, t in product([l, M, L], repeat=2):
            tau2 = F(V, s)/B(s)
            assert tau2 == (l*l if s == l else M*l)
            S2 = F(V, s**3)*B(s)
            assert F(V, L**3) <= S2 <= F(L*M, l**2)**2
            if s <= t:
                assert tau2*B(t)**2/t**2 >= F(l, L)**2
            cases += 1
        assert sqrt(M*l)*(1+log2(L/M)) <= 3*L
    a = F(1, 6)
    q = F(2, 3)
    # Exponents at the excluded limiting powers. In the open range
    # 4a < q < 2/3 each of the tested error exponents is strictly positive.
    assert min(1-3*a, q-4*a, 1-q-2*a, 2-q-3*a,
               2-3*q, 2-2*q-4*a, F(2, 3)-4*a) == 0
    assert F(2, 3)-6*F(1, 9) == 0
    print("K1, K7 shape and K9 extension checks", cases)


def documents():
    tags = []
    docs = sorted(BASE.glob("*.md"))
    for doc in docs:
        text = doc.read_text()
        for left, right in [(r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{", r"\end{")]:
            assert text.count(left) == text.count(right), (doc, left, right)
        for uri in re.findall(r"\]\(([^()\s]+)\)", text):
            if not uri.startswith(("http://", "https://", "#")):
                assert (BASE/uri.split("#", 1)[0]).is_file(), (doc, uri)
        tags.extend(re.findall(r"\\tag\{([^}]+)\}", text))
    assert sorted(tags) == sorted("K"+str(i) for i in range(1, 24))
    print("local documents and tags", len(docs), len(tags))


BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent/"small-bridge79"))
import roots

if __name__ == "__main__":
    thermal_forms()
    common_orbit()
    shapes()
    box.check()
    documents()

