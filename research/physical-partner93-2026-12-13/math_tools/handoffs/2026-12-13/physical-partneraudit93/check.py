"""Exact checks for the two shared-return examples. Python standard library."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt, perm, prod


def multiset_pairs(m, j):
    """Count two j-tuples on m letters with the same multiplicities."""
    def partitions(n, cap):
        if not n:
            yield ()
        for r in range(1, min(n, cap) + 1):
            for tail in partitions(n - r, r):
                yield (r,) + tail

    total = 0
    for parts in partitions(j, j):
        labels = perm(m, len(parts)) // prod(factorial(v) for v in Counter(parts).values())
        order = factorial(j) // prod(map(factorial, parts))
        total += labels * order**2
    assert m**j <= total <= factorial(j) * m**j
    return total


def multiply(a, b):
    cols = tuple(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def project(alpha, r):
    """Inactive plus, active plus, minus. Check exact detailed balance and idempotence."""
    h = r / (alpha + r)
    weights = (1 - alpha, alpha, r)
    kernel = [[1, 0, 0], [0, 1 - h, h], [0, 1 - h, h]]
    assert multiply(kernel, kernel) == kernel
    for i, j in product(range(3), repeat=2):
        assert weights[i] * kernel[i][j] == weights[j] * kernel[j][i]
    return h


def explicit_support(q, z, h0, l0, sc):
    points = [tuple(pow(i, j, q) for j in range(1, 9)) for i in range(q)]
    zero = (0,) * 8
    counts = Counter(tuple((x - y) % q for x, y in zip(u, v))
                     for u in points for v in points)
    assert len(counts) == q * (q - 1) + 1
    b = {u: (q*q - 1) * n for u, n in counts.items()}
    b[zero] += q*q
    assert sum(b.values()) == q**4
    square = Counter()
    for u, i in b.items():
        for v, j in b.items():
            square[tuple((x + y) % q for x, y in zip(u, v))] += i*j
    n = q**8
    assert len(square) == h0 and sum(square.values()) == n
    assert Q(sum((x + 3)**2 for x in square.values()) + 9*(n-h0), 16*n) == z
    simple = set()
    for i, j, k, l in product(range(q), repeat=4):
        if len({i, j, k, l}) != 4:
            continue
        move = tuple((x+y-u-v) % q for x, y, u, v in zip(
            points[i], points[j], points[k], points[l]))
        simple.add(move)
    assert len(simple) == l0 and simple.isdisjoint(counts)
    assert all(Q(square[d] + 3, 4*n) == sc for d in simple)


def one_scale(q):
    assert q > 8 and all(q % h for h in range(2, isqrt(q)+1))
    n = q**8
    gram = [Q(n * multiset_pairs(q, j), q**(2*j)) for j in range(9)]

    def kj(j):
        trace_b = sum(comb(2*j, h) * gram[h] * (q*q-1)**h
                      for h in range(2*j+1)) / q**(4*j)
        return 1 + (trace_b-1) / 4**j

    z, k4 = kj(2), kj(4)
    p = k4 / z**2
    # After cancellation the positive and negative multisets have length 0, 1 or 2.
    h0 = 1 + q*(q-1) + q*comb(q, 2) + comb(q, 2)*comb(q-1, 2)
    l0 = perm(q, 4)//4
    assert l0 < h0 <= q**4 and 2*q*q + q**4 <= n
    sd = Q(3, 4*n)
    sc = (1 - Q(1, q*q))**2 / q**4 + sd
    if q <= 17:
        explicit_support(q, z, h0, l0, sc)
    pd = n*(n-h0)*sd**2 / z
    pc = n*l0*sc**2 / z
    assert 0 < pd+pc < 1
    a = Q(q**4, 4*n*n) / sd
    assert a == Q(1, 3*q**4)
    h = project(a, sd/sc)
    activation = pd*a
    conditional = pc * (1-Q(2*h0, n)) * h
    tl, th = 2*activation*conditional, 2*activation*pc*h
    wl = activation * conditional**2
    assert 0 < wl <= tl <= th <= p/2
    assert wl <= kj(1) / z**3
    if q >= 101:
        assert wl > k4 / z**3 and wl**2 > p**3
        assert tl > p / 10000
    if q >= 10007:
        assert abs(z / q**4 - Q(3, 2)) < Q(1, 500)
        assert abs(k4 / (1 + Q(factorial(8)-1, 256)) - 1) < Q(1, 300)
        assert abs(n*tl - Q(3, 104)) < Q(1, 10000)
        assert abs(n*wl - Q(9, 5408)) < Q(1, 100000)
    # Lower integer bounds on w/p_3 and 10^6 t/p, not estimates.
    return q, int(wl*z**3 / k4), int(10**6 * tl / p)


def hidden_midpoint():
    """Check bridge probabilities and the clipped projection for every 11-state endpoint."""
    f = 11
    a = [[(1-Q(1, f*f))/f + Q(i == j, f*f) for j in range(f)] for i in range(f)]
    s = multiply(a, a)
    bridges = {}
    for i, j in product(range(f), repeat=2):
        bridge = tuple(a[i][k] * a[k][j] / s[i][j] for k in range(f))
        assert sum(bridge) == 1 and min(bridge) >= Q(1, 2*f)
        bridges[i, j] = bridge
    cases = set()
    for x, y, u, v in product(range(f), repeat=4):
        factor = s[x][v]*s[u][y] / (s[x][y]*s[u][v])
        assert Q(1, 2) <= factor <= 2
        cases.add((factor, bridges[x, y]))
    tested = 0
    for factor, bridge in cases:
        for num, den in ((1, 1000), (1, 11), (1, 2), (8, 9), (1, 1), (3, 1)):
            r = Q(num, den) * factor
            for boost in (1, 2, 11, 97, 10000):
                count = min(f, -((-r*f*boost)//1))
                alpha = sum(bridge[:count])
                if r * boost < 1:
                    assert alpha >= r * boost/2
                else:
                    assert alpha == 1
                sw = alpha * project(alpha, r)
                assert Q(boost, boost+2)*r / (1+r) <= sw <= r/(1+r)
                tested += 1
    return tested


def nesting():
    """A small exact tensor product verifies the minimum-prefix trace and four-edge law."""
    heights = (0, 1, 4)
    b = heights[-1]
    n = 2**b
    def prefix(h, diag, off, uniform):
        return [[prod((off if (x^y) >> i & 1 else diag) if i < h else uniform
                      for i in range(b)) for y in range(n)] for x in range(n)]

    blocks = [prefix(h, 3, 1, 2) for h in heights]
    squares = [prefix(h, 5, 3, 4) for h in heights]
    t = [[sum(block[x][y] for block in blocks) for y in range(n)] for x in range(n)]
    s = multiply(t, t)
    scale = (len(blocks)*4**b)**2
    for i, j in product(range(3), repeat=2):
        p = multiply(blocks[i], blocks[j])
        for x, y in product(range(n), repeat=2):
            assert p[x][y] == 2**b*squares[min(i, j)][x][y]
    for h_tuple in product(range(3), repeat=4):
        p = squares[h_tuple[0]]
        for index in h_tuple[1:]:
            p = multiply(p, squares[index])
        assert Q(sum(p[x][x] for x in range(n)), 8**(4*b)) == (
            1 + Q(1, 4**4))**heights[min(h_tuple)]
    z = sum(x*x for row in s for x in row)
    s2 = multiply(s, s)
    k4 = sum(x*x for row in s2 for x in row)
    total = 0
    for x, y, u, v in product(range(n), repeat=4):
        a, c = s[x][y]*s[u][v], s[x][v]*s[u][y]
        total += a*c
    assert total == k4
    # Compute the exact discrete bad-root mass, rounding U downward.
    f = 113
    bad = sum(x*x * ((f*scale)//(7*n*x)) for row in s for x in row)
    assert Q(bad, f*z) <= Q(scale**2, 7*z)
    return n**4


def levels(l):
    c = 2**18
    heights = [0] + [4**i for i in range(l)]
    b = heights[-1]
    beta = Counter(min(i, j) for i, j in product(range(l+1), repeat=2))
    assert all(beta[i] == 2*(l-i)+1 for i in range(l+1))
    tied = 0
    for slots in product(range(l+1), repeat=4):
        k = max(slots)
        if slots.count(k) >= 2:
            tied += prod(beta[i] for i in slots)
            continue
        h = heights[k]
        assert h >= 1 and all(4 * heights[i] <= h for i in slots if i != k)
        # Upper exponents for the product of the two smaller edges divided by the largest.
        other = [heights[i] for i in slots if i != k]
        assert 20*sum(sorted(other)[-2:]) + 3 - 20*h <= -7
    assert Q(tied, (l+1)**8) <= 6*sum(Q(n, (l+1)**2)**2 for n in beta.values())
    assert Q(tied, (l+1)**8) <= Q(12, l+1)
    # One possible choice m=11^(200 b). Work with its tenth root only.
    u = 11**(20*b)
    assert (l+1)**2 * 2**b <= u
    assert 4 * c**(2*b) * (l+1)**2 <= u
    assert 2*c*b*(l+1)**2 <= u
    assert 2*u + 1 < u**2  # 2 m^(-6/10) + m^(-4b) < m^(-1/2)
    return (l+1)**4


def block_moments():
    c = 2**18
    checks = 0
    for m in (11, 121, 1331):
        for j in (4, 6, 8):
            match = multiset_pairs(m, j)
            excess = Q((m**6 - 1)*match, m**(2*j))
            assert excess <= factorial(j) * Q(m)**(6-j)
            upper = 1 + 4*excess + Q(j, m**4)
            assert upper <= {4: c*m*m, 6: c, 8: 1+Q(c, m*m)}[j]
            checks += 1
    return checks


def frequency():
    assert 1 + Q(1, 2)/(1-Q(1, 12)) < Q(8, 5)
    assert sum(Q(21, 10)**j / factorial(j) for j in range(8)) > 8
    assert Q(8, 5)*Q(26, 5) < 9 and 16*32**2 == 4*64**2
    cases = 0
    for k in range(12):
        w = Q(k, 11)
        for r in range(1, 17):
            val = sum(comb(r, i) * w**i * (1-w)**(r-i) * Q(4*i*(r-i), r*r)
                      for i in range(r+1))
            assert val == 4*(1-Q(1, r))*w*(1-w)
            if r == 1:
                assert val == 0
            else:
                assert val >= 2*w*(1-w)
            cases += 1
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for prime in (11, 13, 17, 101, 1009, 10007):
        print("q, floor(lower w/p3), floor(lower 10^6 t/p)", one_scale(prime))
    print("bridge and projection cases", hidden_midpoint())
    print("explicit ordered endpoint sets", nesting())
    print("moment comparisons", block_moments())
    print("four-level tuples", sum(levels(l) for l in range(2, 7)))
    print("frequency checks", frequency())
