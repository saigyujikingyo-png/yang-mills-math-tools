"""Finite checks for Runs, Band, Exterior and Overlap. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import log, prod


def circular_words():
    p, records = 2, 0  # two-edge analogues, with two colors and an outside symbol
    for n in range(5, 10):
        for a in product(range(3), repeat=n):
            y = [a[i] if a[i] < 2 and a[i] == a[(i+1) % n] else 2 for i in range(n)]
            starts = [i for i in range(n) if y[i] < 2 and y[i-1] != y[i]]
            assert len(starts) == sum(y[i-1] < 2 and y[i-1] != y[i] for i in range(n))
            aa, yy = a+a, y+y
            for i in starts:
                length = next(j for j in range(p, n) if aa[i+j] != aa[i])
                assert yy[i:i+length-p+1] == [a[i]] * (length-p+1)
                assert yy[i-1] == yy[i+length-p+1] == 2
                assert (length >= 2*p) == (len(set(aa[i:i+2*p])) == 1)
            records += 1
    return records


def circle():
    # Symmetric positive semigroup after conjugation by the stationary weights.
    n, z, states = 8, F(3, 4), range(3)
    pi = (F(1, 9), F(2, 9), F(6, 9))

    def power(i, j, r):
        return z**r * (i == j) + (1-z**r)*pi[j]

    h, starts, exact, seen = (Counter() for _ in range(4))
    for x in product(states, repeat=n):
        mass = prod(power(x[k-1], x[k], 1) for k in range(n))
        constant, i = len(set(x)) == 1, x[0]
        for r in range(n):
            seen[constant, x[:r+1]] += mass
            if not constant and len(set(x[:r+1])) == 1:
                h[i, r] += mass
                if x[-1] != i:
                    starts[i, r] += mass
                    if x[(r+1) % n] != i:
                        exact[i, r] += mass
    full = [power(i, i, 1)**n for i in states]
    plus, empty = sum(full), 1+2*z**n-sum(full)
    assert sum(h[i, 0] for i in states) == empty
    for r in range(n):
        for i in states:
            assert h[i, r] == power(i, i, 1)**r * power(i, i, n-r) - full[i]
            assert starts[i, r] == h[i, r]-h[i, r+1]
            assert exact[i, r] == h[i, r]-2*h[i, r+1]+h[i, r+2]
        common = sum(min(seen[True, w]/plus, seen[False, w]/empty)
                     for w in product(states, repeat=r+1))
        assert common == sum(min(full[i]/plus, h[i, r]/empty) for i in states)
    return len(states)**n


def exterior():
    # A positive definite six-state kernel with three two-state diagonal blocks.
    # Each block has eigenvalues 80, 30 and principal vector (1,2)/sqrt(5).
    states, colors, bits = range(6), range(3), range(2)
    w = [[((40, 20), (20, 70))[x % 2][y % 2] if x//2 == y//2 else
          1+((x+y+x*y) % 4) for y in states] for x in states]
    assert all(2*w[i][i] > sum(w[i]) for i in states)

    def block(x, y, top):
        assert x//2 == y//2
        first = (1+x % 2)*(1+y % 2)*80**2//5
        tail = (2-3*(x % 2))*(2-3*(y % 2))*30**2//5
        assert first+tail == sum(w[x][2*(x//2)+k]*w[2*(x//2)+k][y] for k in bits)
        return first if top else first+tail

    # Two neighbouring length-two blocks, two one-edge gaps and a length-four
    # target. Keep the central slice and every exterior slice, including endpoints.
    paths, failures = 0, []
    for top in (False, True):
        joint, row, col, tot = (Counter() for _ in range(4))
        for i, j, k in product(colors, repeat=3):
            if i in (j, k):
                continue
            for a, b, c, d, f, g, t in product(bits, repeat=7):
                x, y = 2*j+a, 2*j+b
                u, v = 2*k+c, 2*k+d
                l, mid, r = 2*i+f, 2*i+t, 2*i+g
                inside = block(x, y, top)*w[y][l]*block(l, mid, False)
                inside *= block(mid, r, False)*w[r][u]*block(u, v, top)
                for z in states:
                    mass = inside*w[v][z]*w[z][x]
                    key, obs = (j, k), (v, z, x)
                    joint[key, i, t, obs] += mass
                    row[key, i, t] += mass
                    col[key, obs] += mass
                    tot[key] += mass
                    paths += 1
        failures.append(sum(mass*tot[key] != row[key, i, t]*col[key, obs]
                            for (key, i, t, obs), mass in joint.items()))
    assert failures[0] > 0 and failures[1] == 0
    return paths, failures


def information():
    # A noisy channel simulated independently from a bit on a periodic field.
    records = []
    for x in product(range(2), repeat=6):
        weight = 2**sum(x[j] == x[j-1] for j in range(6))
        f = int(sum(x) > 2)
        for a, b in product(range(2), repeat=2):
            records.append((x+(f, a, b), weight*(1+2*(a == f))*(1+2*(b == f))))
    total = sum(m for _, m in records)

    def entropy(columns):
        counts = Counter()
        for x, m in records:
            counts[tuple(x[i] for i in columns)] += m
        return sum(v/total*log(total/v) for v in counts.values())

    def info(a, b, c=()):
        return entropy(a+c)+entropy(b+c)-entropy(c)-entropy(a+b+c)

    f, a, b = (6,), (7,), (8,)
    err = abs(info(a, b)-2*info(a, f)+info(a+b, f))
    assert 0 < info(a, tuple(range(6))) < entropy(a)
    values = [info(a, tuple(range(j))) for j in range(1, 7)]
    for j in range(1, 5):
        c = tuple(range(1, j+1))
        lhs = 2*values[j]-values[j-1]-values[j+1]
        rhs = info((0,), (j+1,), c)-info((0,), (j+1,), c+a)
        err = max(err, abs(lhs-rhs))
    assert err < 1e-12
    return len(records), err


if __name__ == "__main__":
    print("Cyclic words", circular_words(), "weighted paths", circle())
    print("Exterior paths and failed factorisations before/after projection", exterior())
    print("Information records and maximum residual", information())
