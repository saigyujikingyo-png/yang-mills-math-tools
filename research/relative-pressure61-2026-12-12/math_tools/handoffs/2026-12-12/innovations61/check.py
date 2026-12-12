"""Independent finite checks for skew cuts and low-entropy labels."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import fsum, log, sqrt


def transpose(a):
    return list(zip(*a))


def matmul(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def power(a, n):
    assert n > 0
    if n == 1:
        return a
    b = power(a, n//2)
    c = matmul(b, b)
    return matmul(c, a) if n % 2 else c


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


@lru_cache(None)
def torus(s, length, skew):
    """Ferromagnetic Ising weights 2 for an equal pair and 1 otherwise."""
    rows = list(product((0, 1), repeat=s))
    t = []
    for x in rows:
        row = []
        for y in rows:
            nxt = y if skew else x
            n = sum((x[i] == y[i])+(x[i] == nxt[(i+1) % s]) for i in range(s))
            row.append(2**n)
        t.append(row)
    if skew:
        t = matmul(t, transpose(t))
    return trace(power(t, length))


def direct_skew(s, length):
    """Diagonal time r=x-t modulo 2L. Closing subtracts L from x."""
    result = 0
    for spins in product((0, 1), repeat=2*s*length):
        n = 0
        for j in range(2*length):
            for i in range(s):
                for step in (0, 1):
                    q = (i+step-(length if j+1 == 2*length else 0)) % s
                    n += spins[j*s+i] == spins[((j+1) % (2*length))*s+q]
        result += 2**n
    return result


def shape():
    for s, l in ((2, 3), (3, 2)):
        assert direct_skew(s, l) == torus(s, l, True)
    count = 0
    for s in range(2, 6):
        for r in range(s, 14):
            m, rem = divmod(r, s)
            d = torus(s, r, True)
            lo, hi = torus(s, m*s, True), torus(s, (m+1)*s, True)
            assert d**s <= lo**(s-rem)*hi**rem
            for v in (m*s, (m+1)*s):
                assert torus(s, v, True) <= torus(s, 2*v, False)
                assert torus(s, 2*v, False)**r <= torus(s, r, False)**(2*v)
            assert d <= torus(s, r, False)**2
            count += int(bool(rem))
    print(f"Tangential interpolation checked at {count} nondividing pairs")


def angular():
    t = [[F(x, 24) for x in row] for row in
         ((18, 2, 1, 3), (2, 17, 3, 2), (1, 3, 18, 2), (3, 2, 2, 17))]
    states, n = range(4), 16
    rev = lambda x: (x+2) % 4
    for i in states:
        assert sum(t[i]) == 1 and t[i][i] > F(1, 2)
        for j in states:
            assert t[i][j] == t[j][i] == t[rev(i)][rev(j)]
    k = [None]+[power(t, j) for j in range(1, n+1)]
    z = sum(k[n][i][rev(i)] for i in states)
    pi = [k[n][i][rev(i)]/z for i in states]
    assert sum(pi) == 1 and z < trace(k[n])

    def pair(b, x, y):
        return k[b][x][y]*k[n-b][y][rev(x)]/z

    g = {}
    for b in range(1, n):
        assert sum(pair(b, x, y) for x, y in product(states, repeat=2)) == 1
        g[b] = fsum(float(pair(b, x, y))*log(
            float(k[b][x][y]/z)/sqrt(pi[x]*pi[y]))
            for x, y in product(states, repeat=2))
        assert -1e-13 <= g[b] <= log(trace(k[b])/z)+1e-13
    for b in range(1, n-1):
        assert g[b] >= g[b+1]-1e-13
        for l in range(1, n-b):
            terms = []
            for y, x, xp in product(states, repeat=3):
                p = k[l][y][x]*k[b][x][xp]*k[n-l-b][xp][rev(y)]/z
                ratio = p*pi[y]/(pair(l, y, x)*pair(l+b, y, xp))
                terms.append(float(p)*log(ratio))
            assert abs(fsum(terms)-(g[b]-g[b+l]-g[n-l])) < 1e-13
    hell, cmi, shifts = [], [], []
    for l in range(n//4, 3*n//4):
        def law(i, j, y):
            return k[l][y][i]*k[1][i][j]*k[n-l-1][j][rev(y)]/z
        for i, j, y in product(states, repeat=3):
            p = law(i, j, y)
            nu = pair(1, i, j)
            assert nu == pair(1, j, i)
            hell.append((sqrt(p)-sqrt(law(j, i, y)))**2)
            cmi.append(float(p)*log(p*pi[i]/(pair(l, y, i)*nu)))
            cmi.append(float(p)*log(p*pi[j]/(pair(l+1, y, j)*nu)))
        for i, y in product(states, repeat=2):
            shifts.append((sqrt(pair(l, y, i))-sqrt(pair(l+1, y, i)))**2)
    assert fsum(cmi) <= 2*g[n//4]+1e-13
    assert fsum(hell) <= 4*fsum(cmi)+2*fsum(shifts)+1e-13
    print(f"Twisted g_4={g[4]:.9g}  H^2 sum={fsum(hell):.9g}  "
          f"CMI sum={fsum(cmi):.9g}")


def negative_adjacent():
    # A positive definite lazy walk conditioned to close at the antipode.
    n = 6
    m = 2*n
    t = [[(4000000 if i == j else 1000000 if (i-j) % m in (1, m-1)
           else 0)+1 for j in range(m)] for i in range(m)]
    # Subtracting row means is unnecessary. Strict diagonal dominance gives PD.
    k = power(t, n-1)
    weights = [t[0][j]*k[j][n] for j in range(m)]
    eig = F(sum((-1)**j*q for j, q in enumerate(weights)), sum(weights))
    assert eig < F(-9, 10)
    print(f"Antipodally conditioned adjacent parity eigenvalue={float(eig):.9f}")


def codes():
    # Exact one-bit moments on all subsets of a 2 x 2 x 2 grid.
    triples = list(product((0, 1), repeat=3))
    signs = []
    for v in product((0, 1), repeat=6):
        signs.append([(-1)**(v[i]*v[2+j]*v[4+k]) for i, j, k in triples])
    for mask in range(1, 1 << len(triples)):
        expectation = F(0)
        for values in signs:
            x = 1
            for p, val in enumerate(values):
                if mask & (1 << p):
                    x *= val
            expectation += F(x, len(signs))
        assert abs(expectation) <= F(3, 4)
    for a, b, expected in ((0, 1, F(3, 4)), (0, 3, F(5, 8))):
        assert F(sum(row[a]*row[b] for row in signs), len(signs)) == expected
    for m, n in ((1, 5), (2, 3)):
        choices = range(1 << m)
        r = F(1, 3)
        total = F(0)
        for a, ap, b in product(choices, repeat=3):
            for line in product(choices, repeat=n):
                out = F(1)
                for c in line:
                    out *= 1+r*(-1)**(((a ^ ap) & b & c).bit_count())
                total += out
        assert total / (1 << (m*(n+3))) == 1+F(3, 4)**m*((1+r)**n-1)
    print("255 nonconstant one-bit moments and two exact line collisions checked")


if __name__ == "__main__":
    shape()
    angular()
    negative_adjacent()
    codes()
