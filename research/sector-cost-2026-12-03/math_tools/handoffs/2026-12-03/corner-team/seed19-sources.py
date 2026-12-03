"""Small offline checks for the axial wall argument and the Ising obstruction."""
from fractions import Fraction as Q
from itertools import product
from math import log


def kernel():
    # Eight unit quaternions, beta = log 2.
    pts = [(i, s) for i in range(4) for s in (-1, 1)]
    mat = [[Q(2)**(s*t*(i == j)) for j, t in pts] for i, s in pts]
    n = len(pts)
    a = [row[:] + [Q(i == j) for j in range(n)] for i, row in enumerate(mat)]
    pivots = []
    for j in range(n):
        d = a[j][j]
        assert d > 0
        pivots.append(d)
        a[j] = [x/d for x in a[j]]
        for i in range(n):
            if i != j:
                z = a[i][j]
                a[i] = [x - z*y for x, y in zip(a[i], a[j])]
    inv = [r[n:] for r in a]
    z = [[Q(1+i*i+2*j+3*i*j, 997) for j in range(n)] for i in range(n)]

    def mul(m, p):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*p)] for row in m]

    assert mul(mul(inv, mul(mul(mat, z), mat)), inv) == z
    det = Q(1)
    for d in pivots:
        det *= d
    assert det == Q(17, 2) * Q(1, 2)**3 * Q(3, 2)**4
    for i, s in pts:
        assert {mat[pts.index((i, s))][2*j]*mat[pts.index((i, s))][2*j+1]
                for j in range(4)} == {Q(1)}
    print("two-link inversion exact, one-link determinant", det)


def entropy():
    # The four sites have stationary cyclic weights, with asymmetric pair law.
    words = list(product(range(3), repeat=4))
    weights = {a: 1+sum((a[i-1]-a[i]) % 3 for i in range(4))**2 for a in words}
    tot = sum(weights.values())
    p = {a: Q(v, tot) for a, v in weights.items()}

    def marg(law, i):
        return {(x, y): sum(v for a, v in law.items() if a[i:i+2] == (x, y))
                for x, y in product(range(3), repeat=2)}

    pair = marg(p, 0)
    assert pair == marg(p, 1) == marg(p, 2)
    rev = {(j, i): v for (i, j), v in pair.items()}
    assert rev != pair
    one = [sum(pair[i, j] for j in range(3)) for i in range(3)]
    q = {(a, b, c, d): pair[a,b]*rev[b,c]*pair[c,d]/(one[b]*one[c])
         for a, b, c, d in words}
    assert sum(q.values()) == 1
    assert [marg(q, i) for i in range(3)] == [pair, rev, pair]

    def gibbs_energy(a):
        return sum(x*x for x in a) + sum(a[i]*a[i+1] for i in range(3))

    assert sum((p[a]-q[a])*gibbs_energy(a) for a in words) == 0
    loss = sum(float(p[a])*log(float(p[a])) - float(q[a])*log(float(q[a]))
               for a in words)
    assert loss > 0
    print("alternating chain entropy gain", format(loss, ".12f"))


def israel():
    # exp(J)=8. Fix four neighbouring sigma to minus and average their s signs.
    signs = (-1, 1)
    q = Q(8)
    r = (q**2 + q**(-2))/2
    assert r == Q(4097, 128)
    w = {t: [Q(0)]*4 for t in product(signs, repeat=4)}
    for s, u in product(signs, repeat=2):
        total = Q(0)
        for neighbours in product(signs, repeat=4):
            for t, sums in w.items():
                term = q**sum(b*v*(s-u) for b, v in zip(neighbours, t))
                total += term
                for k, v in enumerate((1, s, u, s*u)):
                    sums[k] += v*term
        assert total == 16*16*r**(4*(s != u))
    assert all(a == b == 0 for _, a, b, _ in w.values())
    gram = sum(x[3] for x in w.values()) / sum(x[0] for x in w.values())
    assert gram == (1-r**4)/(1+r**4) < 0
    # Crude Peierls upper bound sum_{n>=4} 4 n (3/r)^n.
    a = 3/r
    tail = 4*a**4*(4-3*a)/(1-a)**2
    assert 0 < tail < Q(1, 500)
    print("minus boundary cell Gram", gram)
    print("Peierls wrong-spin upper", tail, "< 1/500")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    kernel()
    entropy()
    israel()
