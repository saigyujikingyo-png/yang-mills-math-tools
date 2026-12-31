"""Finite algebra and angular integrals for ThickCharge298, standard library only."""
from fractions import Fraction as F
from itertools import product
from math import cos, exp, pi, sin
from random import Random


def plus(*args):
    return tuple(sum(col) for col in zip(*args))


def scale(v, c):
    return tuple(c * x for x in v)


def bar(v):
    return (v[0], -v[1], -v[2], -v[3])


def im(v):
    return (0, *v[1:])


def mul(a, b):
    x, y, z, w = a
    p, q, r, s = b
    return (x*p-y*q-z*r-w*s, x*q+y*p+z*s-w*r,
            x*r-y*s+z*p+w*q, x*s+y*r-z*q+w*p)


def word(*seq):
    p = one
    for u in seq:
        p = mul(p, u)
    return p


def norm(v):
    return sum(x*x for x in v)


def rotate(a, v):
    return word(a, v, bar(a))


def dist(a, b):
    return norm(plus(a, scale(b, -1)))


def w(v):
    assert v[0] == 0 and norm(v) <= 1
    u = norm(v)
    z = scale(plus(one, v), 1-u*F(1, 2))
    assert norm(z) == 1-3*u*u*F(1, 4)+u**3*F(1, 4)
    return z


def loss(y1, y2, r):
    v = dist(word(y1, bar(r), y2), word(y2, bar(r), y1))*F(1, 4)
    a, b = mul(y1, bar(r)), mul(y2, bar(r))
    assert v == dist(mul(a, b), mul(b, a))*F(1, 4)
    assert 0 <= v <= 1
    return v


one = (1, 0, 0, 0)
axes = [tuple(sign*int(i == j) for i in range(4))
        for j in range(4) for sign in (-1, 1)]
directions = axes[2:]
units = axes + list(product((F(-1, 2), F(1, 2)), repeat=4))
rng = Random(298933)
shape = tuple(product(range(4), repeat=4))
ref = (1, 1, 1)
cloud = (((0, 0, 0), (2, 0, 0)), ((0, 2, 0), (2, 2, 0)))


def move(v, j, s):
    return tuple((x+s*int(i == j)) % 4 for i, x in enumerate(v))


def read(U, v, path):
    p = one
    for j, s in path:
        dest = move(v, j, s)
        p = mul(p, U[v, j] if s == 1 else bar(U[dest, j]))
        v = dest
    return p


def force(U, v):
    links = [read(U, v, [(j, s), (0, 1), (j, -s)])
             for j in range(1, 4) for s in (-1, 1)]
    faces = [mul(U[v, 0], bar(q)) for q in links]
    f = im(mul(U[v, 0], bar(scale(plus(*links), F(1, 6)))))
    assert f == scale(plus(*(plus(q, scale(bar(q), -1)) for q in faces)),
                      F(1, 12))
    return f


def measure(U):
    r = one
    y, a = [one, one], [one, one]
    for t in range(3):
        vertex = (t, *ref)
        rt = U[vertex, 0]
        for i, group in enumerate(cloud):
            values = []
            for x in group:
                path = [(j+1, x[j]-1) for j in range(3)]
                values.append(rotate(read(U, vertex, path), force(U, (t, *x))))
            wt = w(scale(plus(*values), F(1, 2)))
            y[i] = word(y[i], wt, rt)
            a[i] = mul(a[i], rotate(r, wt))
        r = mul(r, rt)
    for i in (0, 1):
        assert a[i] == mul(y[i], bar(r))
    return y[0], y[1], r, loss(*y, r)


def frames():
    wrong = 0
    for _ in range(24):
        U = {(v, j): rng.choice(units) for v in shape for j in range(4)}
        g = {v: rng.choice(units) for v in shape}
        V = {(v, j): word(u0, edge, bar(g[move(v, j, 1)]))
             for (v, j), edge in U.items() for u0 in [g[v]]}
        p = measure(U)
        q = measure(V)
        assert p[-1] == q[-1]
        for x, y in zip(p[:3], q[:3]):
            assert y == word(g[(0, *ref)], x, bar(g[(3, *ref)]))
        wrong += loss(p[0], p[1], one) != loss(q[0], q[1], one)
    assert wrong
    print("4^4 gauge transformations=24  prefix and reversal exact  "
          f"missing connector detected={wrong}")


def directions_law():
    # Independent signed coordinate axes have the needed exact second moments.
    test = directions[0]
    laws = []
    for radius in (F(2, 3), F(1, 3)):
        z = [w(scale(plus(x, y), radius/2)) for x in directions for y in directions]
        a = sum(map(norm, z))/len(z)
        b = sum(rotate(v, test)[1]*test[1] for v in z)/len(z)
        u = [norm(scale(plus(x, y), radius/2))
             for x in directions for y in directions]
        assert b == sum((1-x/2)**2*(1-x/3) for x in u)/len(u)
        assert a == sum((1-x/2)**2*(1+x) for x in u)/len(u)
        laws.append((z, a, b))
    (p, a, b), (q, c, d) = laws
    direct = sum(loss(x, y, one) for x in p for y in q)/(len(p)*len(q))
    assert direct == F(3, 8)*(a-b)*(c-d)
    for k in (one, units[-1], units[10]):
        two = [mul(x, rotate(k, y)) for x in p for y in q]
        assert sum(norm(x) for x in two)/len(two) == a*c
        assert sum(rotate(x, test)[1]*test[1] for x in two)/len(two) == b*d
        assert sum(loss(x, test, one) for x in two)/len(two) == (a*c-b*d)/2
    print("second moments  m=2  pairs=1296  frames=3  "
          f"exact loss={direct}  endpoint={(a*c-b*d)/2}")
    result = sum(loss(x, y, one) for x in units for y in units)/len(units)**2
    assert result == F(3, 8)
    print(f"separate lines  isotropic second moments  pairs=576  loss={result}")


def angles():
    n = 16384
    theta = [(sin(pi*(i+0.5)/n), cos(pi*(i+0.5)/n)) for i in range(n)]
    residual = 0.0
    for b in (0., 0.125, 1., 4., 15., 60., 500.):
        weights = [s*s*exp(b*(c-1)) for s, c in theta]
        total = sum(weights)
        lhs = sum(freq*b*s*s/3 for freq, (s, c) in zip(weights, theta))/total
        rhs = sum(freq*c for freq, (s, c) in zip(weights, theta))/total
        residual = max(residual, abs(lhs-rhs))
    assert residual < 2e-12
    print(f"six-staple radial identity  grids=7x{n}  max residual={residual:.2e}")


def scale_check():
    # A spherical quadrature model with c_e=1, not Wilson samples.
    for beta in (8, 16, 32, 64):
        m = beta
        d = F(1, 6*beta*m)
        u = 3*d
        a = (1-u/2)**2*(1+u)
        b = (1-u/2)**2*(1-u/3)
        for tau in (F(1, 4), F(1), F(3)):
            q = tau/d
            assert q.denominator == 1
            got = 3/8*(float(a)**int(q)-float(b)**int(q))**2
            expected = 3/8*(1-exp(-4*float(tau)))**2
            assert abs(got-expected) < 20*float(d)
    print("polynomial vs heat scale checks=12  model only")


if __name__ == "__main__":
    frames()
    directions_law()
    angles()
    scale_check()
