"""Local finite identities for Review.md. No imports from the draft."""
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, lcm, prod
from random import Random


def reflections():
    # Store queried rows of the high table only. Level one is a full table.
    rng = Random(297013)
    d, b = 4, 2
    ps = tuple(permutations(range(d)))

    def inv(p):
        return tuple(p.index(i) for i in range(d))

    def row():
        return tuple(rng.choice(ps) for _ in range(b))

    def flip(row):
        return tuple(map(inv, row))

    def low(r):
        return tuple(map(flip, r))

    def high(r):
        return {low(k): flip(v) for k, v in r.items()}

    def entry(r, u, v):
        return 7*d*sum(p[u] == v for p in r) + b  # 8*d*b times P

    trials = 0
    for _ in range(200):
        left, right = [(row(), row()) for _ in range(2)]
        l2, r2 = [{k: row() for k in (left, right)} for _ in range(2)]
        assert low(low(left)) == left and high(high(l2)) == l2
        for j in range(2):
            def rows(l, r, t, s):
                return (l[j], r[j], t[r], s[l])
            r = rows(left, right, l2, r2)
            rx = rows(right, left, r2, l2)
            ry = rows(low(left), low(right), high(l2), high(r2))
            for i, u, v in product(range(4), range(d), range(d)):
                assert entry(r[i], u, v) == entry(rx[i ^ 1], u, v) == entry(ry[i], v, u)
                trials += 1
    print("reflection channel checks", trials)


def twists():
    n = (2, 4, 4, 2)
    points = list(product(*(range(k) for k in n)))
    checks = orbits = 0
    for a in range(4):
        for tau in points:
            if tau[a]:
                continue

            def step(v, u, sign):
                w = list(v)
                w[u] += sign
                k, w[a] = divmod(w[a], n[a])
                return tuple((v0+k*t) % m for v0, t, m in zip(w, tau, n))

            order = lcm(*(m//gcd(m, t) for t, m in zip(tau, n)))
            for x, y in permutations(range(4), 2):
                length = n[y]*(order if a == y else 1)
                seen, minus = set(), set()
                for v in points:
                    if v in seen:
                        continue
                    w = v
                    for _ in range(length):
                        p = step(w, x, -1)
                        assert step(p, x, 1) == w
                        assert step(p, y, 1) == step(step(w, y, 1), x, -1)
                        assert w not in seen and p not in minus
                        seen.add(w)
                        minus.add(p)
                        w = step(w, y, 1)
                        checks += 1
                    assert w == v
                    orbits += 1
                assert seen == minus == set(points)
    print("twist pairs", checks, "orbits", orbits)


def pair_moments():
    # D=B=2, epsilon=1/4. Individual step eigenvalue is 3*(s1+s2)/8.
    n = 3
    rows = tuple(product((-1, 1), repeat=4))
    keys = list(product(range(2), repeat=n))
    s = 8**n
    sums = [[0]*4 for _ in keys]
    count = 0
    for rs in product(rows, repeat=n):
        traces = [s+prod(3*sum(r[2*c:2*c+2]) for r, c in zip(rs, key)) for key in keys]
        f = traces[0]
        for i, g in enumerate(traces):
            sums[i][0] += g
            sums[i][1] += (g-s)**2
            sums[i][2] += f*g
            sums[i][3] += abs(f*g-s*s)
        count += 1
    var = F(9, 32)**n
    for i, (a, b, c, d) in enumerate(sums):
        assert a == count*s
        assert F(b, count*s*s) == var
        assert F(c, count*s*s) == 1 + (i == 0)*var
        assert F(d, count*s*s)**2 <= 6*var  # (1+sqrt(2))^2 < 6
    print("pair moments", count*len(keys), "variance", var)


def exchange():
    # Check the posterior identity without supposing V is deterministic from either view.
    rng = Random(297023)
    checks = 0
    for _ in range(30):
        states = list(product(range(2), range(3), range(2), range(3)))
        rows = {x: rng.randrange(1, 101) for x in states}
        for x in states:
            def m(*idx):
                return sum(w for y, w in rows.items() if all(y[i] == x[i] for i in idx))

            def r(*h):
                return F(m(*h, 1, 2)*m(*h), m(*h, 1)*m(*h, 2))

            def post(*h):
                return F(m(0, *h, 3), m(0, *h))

            assert r(0) == r(0, 3)*post(1)*post(2)/(post()*post(1, 2))
            checks += 1
    print("exchange posterior identities", checks)


def old_screen():
    # Non-invariant old colour. The circle weights are invariant under the shift.
    n = 6
    states = list(product(range(4), repeat=n))

    def shift(x):
        return tuple(i ^ 1 for i in x)

    def mass(x):
        return prod(1 + (i == j) + (i//2 == j//2) for i, j in zip(x, x[1:]+x[:1]))

    def empty(x):
        return not (set(x) <= {0, 2} or set(x) <= {1} or set(x) <= {3})

    diff = sum(mass(x) for x in states if empty(x) != empty(shift(x)))
    one = sum(mass(x) for x in states if empty(x) and not empty(shift(x)))
    assert diff == 2*one > 0
    print("screen words", len(states), "symmetric difference mass", diff)


if __name__ == "__main__":
    reflections()
    twists()
    pair_moments()
    exchange()
    old_screen()
