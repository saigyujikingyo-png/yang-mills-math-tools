"""Exact finite tests for Cylinder415. Run with python3 -IB Sandbox/Cylinder415/check.py."""
from itertools import product
from math import gcd
from random import Random


def words(n, length):
    return list(product(range(n), repeat=length))


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    c = transpose(b)
    return [[sum(x*y for x, y in zip(r, t)) for t in c] for r in a]


def power(a, k):
    m = identity(len(a))
    while k:
        if k & 1:
            m = mul(m, a)
        k //= 2
        if k:
            a = mul(a, a)
    return m


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def dot(a, b):
    return sum(x*y for xs, ys in zip(a, b) for x, y in zip(xs, ys))


def zeros(n):
    return [[0]*n for _ in range(n)]


def add_kron(d, a):
    n = len(a)
    f = [(i, j, x) for i, row in enumerate(a) for j, x in enumerate(row) if x]
    for i, j, x in f:
        for k, l, y in f:
            d[n*i+k][n*j+l] += x*y


def realign(d, n):
    v = words(n, 2)
    return [[d[n*i+k][n*j+l] for k, l in v] for i, j in v]


def column(n, scale):
    def site(l, r, d, u):
        return ((scale-2)*int(l == r == d == u)
                + int(l == d and r == u) + int(l == u and r == d))
    for l, r, d, u in words(n, 4):
        a = site(l, r, d, u)
        assert a == site(r, l, d, u) == site(l, r, u, d) == site(u, d, l, r)
        assert a == ((scale-2)*int(l == r == d == u)
                     + int((l,d) == (u,r)) + int(l == d and u == r))
    return {(l, r): [[site(l, r, d, u) for d in range(n)]
                     for u in range(n)] for l, r in words(n, 2)}


def elementary(n, scale):
    b = column(n, scale)
    t = zeros(n*n)
    for v in b.values():
        add_kron(t, v)
    v = words(n, 2)
    assert t == [[(scale**2-4)*int(i == j == k == l)
                  + 2*int(i == j and k == l) + 2*int(i == l and k == j)
                  for k, l in v] for i, j in v]
    return b, t


def moments():
    tests = 0
    for n, s in product(range(2, 7), (3, 5, 11)):
        _, t = elementary(n, s)
        top = s*s+2*(n-1)
        for k in (2, 4, 8):
            d = power(t, k)
            z = top**k + (n-1)*(s*s-2)**k + n*(n-1)*2**k
            assert z == trace(d)
            c = realign(d, n)
            for i, j in words(n, 2):
                assert n*sum(c[n*i+j][n*r+r] for r in range(n)) == z*int(i == j)
                assert sum(d[n*i+j][n*r+r] for r in range(n)) == top**k*int(i == j)
            # C is symmetric nonnegative. Its maximum row sum equals Z/n.
            assert max(map(sum, c))*n == z
            tests += 1
    return tests


def tower(b, l, r, n):
    a = identity(n)
    for i, j in zip(l, r, strict=True):
        a = mul(b[i, j], a)
    return a


def layer(n, b, d, v):
    x = words(n, d)
    jset = words(n, v)
    ix = words(n, 2)
    states = [(u, z, j) for u, z in ix for j in jset]
    pos = {a:i for i, a in enumerate(states)}
    m = zeros(len(states))
    dp, dq = zeros(n*n), zeros(n*n)
    for l in x:
        for r in x:
            p = tower(b, l, r, n)
            add_kron(dp, p)
            for J in jset:
                for j in jset:
                    q = tower(b, r+J, j+l, n)
                    add_kron(dq, q)
                    for U, y in ix:
                        if p[U][y]:
                            for V, z in ix:
                                m[pos[U, V, J]][pos[z, y, j]] += p[U][y]*q[V][z]
    return m, dp, dq, states, pos


def row2(n, b, states, pos):
    # A=(2,v). The oldest left edge of the second column is needed
    # as the right input of the first. Directly update both sites.
    m = zeros(len(states))
    for y, z, j in states:
        for u, w, a, l in words(n, 4):
            m[pos[u, w, j[1:]+(a,)]][pos[y, z, j]] += b[l, j[0]][u][y]*b[a, l][w][z]
    return m


def horizontal(n, b, width):
    lines = words(n, width)
    row = []
    for u in lines:
        r = []
        for d in lines:
            r.append(trace(tower(b, d, u, n)))
        row.append(r)
    return row, lines


def tilted():
    comparisons = twists = 0
    for n, s, d, v in ((2, 3, 1, 1), (2, 4, 2, 2), (2, 5, 4, 2),
                        (2, 3, 1, 4), (3, 5, 1, 1), (3, 3, 2, 2)):
        e = d+v
        b, t = elementary(n, s)
        m, dp, dq, states, pos = layer(n, b, d, v)
        assert dp == power(t, d) and dq == power(t, e)
        assert dot(realign(dp, n), realign(dq, n)) == trace(power(t, d+e))
        if d % 2 == 0 and e % 2 == 0:
            assert dot(m, m) <= trace(dp)*(s*s+2*(n-1))**e
        w = row2(n, b, states, pos)
        for k in (1, 2, 3):
            h = (d+e)*k
            a = trace(power(m, 2*k))
            assert a == trace(power(w, h))
            comparisons += 1
            g = gcd(v, h)
            p, q = v//g, h//g
            if n**(2*q) <= 64:
                rr, lines = horizontal(n, b, 2*q)
                z = pow(p, -1, q)
                zz = 2*z
                rp = power(rr, g)
                assert a == sum(rp[i][lines.index(x[zz:]+x[:zz])]
                                for i, x in enumerate(lines))
                twists += 1
    return comparisons, twists


def transport():
    # Raw P is diagonal in the two flattened indices and commutes with
    # the swap. The two different weights change this symmetry.
    rng = Random(415)
    wrong = tests = 0
    for n in (2, 3):
        pairs = words(n, 2)
        for _ in range(30):
            a = [rng.randrange(1, 6) for i in range(n)]
            b = [rng.randrange(1, 6) for i in range(n)]
            v = [[rng.randrange(0, 5) for _ in range(n)] for _ in range(n)]
            p = [(v[u][y]+v[y][u])*b[u]*a[y] for u, y in pairs]
            raw = [p[i]*a[u]*b[y] for i, (u, y) in enumerate(pairs)]
            assert all(raw[n*i+j] == raw[n*j+i] for i, j in pairs)
            weights = [x*x for x in p]
            q = [[[rng.randrange(-3, 4) for i in pairs] for i in pairs]
                 for k in range(4)]
            hs = ordinary = diff = false_diff = 0
            for r in q:
                for i, (u, y) in enumerate(pairs):
                    for j, (w, z) in enumerate(pairs):
                        q2 = r[j][i]**2
                        scaled = (b[w]*a[z])**2*q2
                        hs += weights[i]*scaled
                        ordinary += raw[j]**2*q2
                        diff += (weights[i]-weights[z*n+w])*scaled
                        false_diff += (weights[i]-weights[j])*scaled
            assert hs-ordinary == diff
            wrong += hs-ordinary != false_diff
            tests += 1
    assert wrong
    return tests, wrong


def residual():
    # Construct R = (I+C/k)(I-C/k)^(-1), S C S=-C, C^3=2C.
    # All arithmetic uses (k*k-2) times R and its inverse.
    n, v, d = 2, 2, 4
    labels = words(n, v)
    flip = [labels.index(x[::-1]) for x in labels]
    c = zeros(4)
    c[0][1] = c[1][0] = 1
    c[0][2] = c[2][0] = -1
    cc = mul(c, c)
    checks = matches = 0
    for scale in (3, 5, 7):
        b, t = elementary(n, scale)
        u = {r: [tower(b, r, j, n) for j in labels] for r in labels}
        h = [[sum(dot(y[i], y[j]) for y in u.values()) for j in range(4)]
             for i in range(4)]
        assert h == [[h[i][j] for j in flip] for i in flip]
        assert trace(h) == n*(scale**2+2)**v
        qblocks = []
        for l, r in product(words(n,d), repeat=2):
            q = [[tower(b, r+J, j+l, n) for j in labels] for J in labels]
            for i, J in enumerate(labels):
                for j, a in enumerate(labels):
                    assert list(map(list, transpose(q[i][j]))) == tower(
                        b, l[::-1]+a[::-1], J[::-1]+r[::-1], n)
                    matches += 1
            qblocks.extend([[[q[i][j][z][y] for j in range(4)]
                             for i in range(4)] for z, y in words(n,2)])
        for k in (2, 3, 5):
            f = k*k-2
            r = [[f*int(i==j)+2*k*c[i][j]+2*cc[i][j]
                  for j in range(4)] for i in range(4)]
            inv = [[r[i][j] for j in flip] for i in flip]
            assert inv != r and mul(r, inv) == [[f*f*x for x in row]
                                                  for row in identity(4)]
            w = zeros(n)
            for z in u.values():
                for i, j in words(4,2):
                    a = mul(z[i], transpose(z[j]))
                    for x, y in words(n,2):
                        w[x][y] += inv[i][j]*a[x][y]
            assert trace(w) == dot(inv,h) == dot(r,h) >= f*trace(h)
            lw = [[x for row in w for x in row]]
            left = sum(dot(a, mul(mul(r,a),inv)) for a in qblocks)
            right = dot(lw, mul(lw,power(t,d-v)))
            assert left == right >= f*f*n*(scale**2+2)**(d+v)
            checks += 1
    return checks, matches


def wide_steps():
    count = 0
    for s in (3, 5):
        b = column(2, s)
        for width in (3, 4, 5, 6):
            row, _ = horizontal(2, b, width)
            for i, z in enumerate(row):
                for j, x in enumerate(z):
                    if i in (0, len(z)-1) and j in (0, len(z)-1):
                        assert x == (s**width if i==j else 2*int(width%2==0))
                    else:
                        # A nonconstant horizontal cyclic row has >=2 changes.
                        assert 0 <= x <= 2**width*s**(width-2)
                    count += 1
    return count


def halfperiod():
    # The tangential involution flips a binary entry in addition to reversing
    # the exposed word. The left and right columns are not interchangeable
    # without flipping both top and bottom.
    n, d, v = 2, 4, 2
    rng = Random(60415)
    labels = words(n,v)
    flip = [labels.index(tuple(1-y for y in x[::-1])) for x in labels]
    c = zeros(4)
    c[1][0] = c[0][1] = 1
    c[1][3] = c[3][1] = -1
    cc = mul(c, c)
    r = [[7*int(i==j)+6*c[i][j]+2*cc[i][j] for j in range(4)]
         for i in range(4)]
    inv = [[r[i][j] for j in flip] for i in flip]
    assert mul(r, inv) == [[49*x for x in row] for row in identity(4)]
    def turn(g):
        return [z[::-1] for z in g[::-1]]
    def flat(g):
        return [[x for line in g for x in line]]
    wrong = checks = 0
    for _ in range(4):
        raw = {x:rng.randrange(-3, 7) for x in words(2,4)}
        def site(l, r, d, u):
            return (raw[l,r,d,u]+raw[r,l,1-d,1-u]
                    +raw[1-l,1-r,u,d]+raw[1-r,1-l,1-u,1-d])
        b = {(l,r):[[site(l,r,y,x) for y in range(n)]
                    for x in range(n)] for l,r in labels}
        t = zeros(4)
        for (l,a), m in b.items():
            assert turn(m) == b[a,l]
            assert list(map(list,transpose(m))) == b[1-l,1-a]
            add_kron(t,m)
        g = [[9,3],[3,11]]
        w = zeros(n)
        for a in labels:
            z = [tower(b,a,j,n) for j in labels]
            for i, j in words(4,2):
                x = mul(mul(z[i],g),transpose(z[j]))
                for u, y in labels:
                    w[u][y] += inv[i][j]*x[u][y]
        # In this test G is left unscaled. Multiplying G by any large
        # scalar enforces feasibility without changing the identity.
        tgt = mul(flat(w),power(t,d-v))
        right = dot(flat(turn(w)),tgt)
        wrong += right != dot(flat(w),tgt)
        left = 0
        for l, a in product(words(n,d),repeat=2):
            q = [[tower(b,a+J,j+l,n) for j in labels] for J in labels]
            rows = [[[q[i][j][z][y] for j in range(4)] for i in range(4)]
                    for z,y in labels]
            maps = [mul(mul(r,z),inv) for z in rows]
            for i,(z,y) in enumerate(labels):
                for j,(Z,Y) in enumerate(labels):
                    left += g[1-Z][1-z]*g[y][Y]*dot(rows[i],maps[j])
        assert left == right
        checks += 1
    assert wrong
    return checks, wrong


if __name__ == '__main__':
    print('exact circular channels', moments())
    print('tilted row closures and gcd twists', tilted())
    print('signed transport and wrong transposes detected', transport())
    print('memory metrics and reversed block matches', residual())
    print('ordinary wide-row entries', wide_steps())
    print('half-period checks and missing twist detected', halfperiod())
