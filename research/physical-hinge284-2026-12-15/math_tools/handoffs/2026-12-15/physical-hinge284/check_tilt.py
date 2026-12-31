"""HC5–10. Exact quaternion identities and finite density changes."""
from fractions import Fraction as F
from itertools import product
from random import Random


def qprod(a, b):
    w, x, y, z = a
    t, u, v, r = b
    return (w*t-x*u-y*v-z*r, w*u+x*t+y*r-z*v,
            w*v+y*t+z*u-x*r, w*r+z*t+x*v-y*u)


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def diff(x, y):
    return tuple(a-b for a, b in zip(x, y))


def norm2(x):
    return dot(x, x)


def stereographic(x):
    t = norm2(x)
    return tuple(F(z, 1+t) for z in [1-t, *(2*a for a in x)])


def inverse(pair):
    return tuple(map(conj, pair))


def trans(pair, y):
    return qprod(qprod(conj(pair[0]), y), pair[1])


def signed(pair):
    return [tuple(-z for z in q) for q in pair]


def edge(g, h, x, y):
    # The two inputs V and Y have norm one. Target Y is g_i Y g_j^{-1}.
    d = diff(trans(h, x), x)
    dn = diff(trans(inverse(h), x), x)
    r = lambda v: diff(trans(g, v), trans(h, v))
    a = dot(d, y)
    yp = trans(inverse(g), y)
    ap = dot(dn, yp)
    assert norm2(dn) == norm2(d) <= 4
    assert a + ap == dot(r(dn), y)
    assert dot(yp, x) - dot(y, trans(h, x)) == dot(r(x), y)
    assert dot(yp, trans(inverse(h), x)) - dot(y, x) == dot(
        r(trans(inverse(h), x)), y)
    assert trans(signed(h), y) == trans(h, y)
    assert norm2(diff(trans(g, x), x)) <= 2*(norm2(r(x)) + norm2(d))
    return a + ap


def exact_hc():
    # When the two actions coincide on V alone their action on the
    # inverse difference can still disagree (HC6).
    unit = (1, 0, 0, 0)
    i = (0, 1, 0, 0)
    j = (0, 0, 1, 0)
    h, g = (unit, i), (j, qprod(j, i))
    assert trans(g, unit) == trans(h, unit)
    assert edge(g, h, unit, unit) == -2
    rng = Random(2844112)
    sets = 0
    for k in range(1024):
        v = [stereographic([rng.randrange(-7, 8) for _ in range(3)])
             for _ in range(6)]
        assert all(norm2(a) == 1 for a in v)
        g = v[:2]
        h = v[2:4]
        edge(g, h, v[4], v[5])
        almost = stereographic([F(x, 10**13) for x in (k-512, 3, -1)])
        edge([qprod(almost, a) for a in h], h, v[4], v[5])
        sets += 2
    d = F(1, 200)
    kappa = d*d/50000
    assert 2*kappa + 4*kappa**2 < d/6
    assert d*d/6912 > kappa/2
    print("HC6 exact edge identities", sets, "missed inverse witness", 1)


def probability(rng, n):
    a = [rng.randrange(1, 16) for _ in range(n)]
    return [F(t, sum(a)) for t in a]


def permutation_budget(rng, n, m, l, singular):
    # The full label c is discrete. c0 forgets it. For each c,g, S_g
    # is a permutation in a. Gamma can correlate h and g freely.
    # B(q,h), B'(q,h) are specified as integer powers of two, playing
    # the role of exp(epsilon Z/2). We test the exact products before
    # imposing the pointwise geometric estimate HC5.
    pc = probability(rng, n)
    rho = [probability(rng, m) for _ in range(n)]
    joint = [probability(rng, m*l) for _ in range(n)]
    gamma = [[row[g*l:g*l+l] for g in range(m)] for row in joint]
    sigma = probability(rng, l)
    if singular:
        sigma[1] += sigma[0]
        sigma[0] = 0
    src = [[[2**rng.randrange(5) for _ in range(l)] for _ in range(m)] for _ in range(n)]
    dst = [[[2**rng.randrange(5) for _ in range(l)] for _ in range(m)] for _ in range(n)]
    d = [[sum(row[g*l+j] for g in range(m)) / sigma[j] if sigma[j] else None
          for j in range(l)] for row in joint]
    perm = []
    for _ in range(n):
        p = [list(range(m)) for _ in range(m)]
        for row in p:
            rng.shuffle(row)
        perm.append(p)
    # Independent reference law in HC10; compensated law in HC7a.
    x = sum(pc[c]*rho[c][a]*sigma[j]*src[c][a][j]**2
            for c,a,j in product(range(n),range(m),range(l)))
    y = sum(pc[c]*rho[c][a]*sigma[j]*dst[c][a][j]**2
            for c,a,j in product(range(n),range(m),range(l)))
    for posterior in (False, True):
        s = t = F(0)
        for c,a,g,j in product(range(n), range(m), range(m), range(l)):
            if not sigma[j]:
                continue
            last = perm[c][g][a]
            w = (gamma[c][g][j] / d[c][j] if posterior else
                 sum(gamma[c][g]) * sigma[j]) * pc[c]
            s += w * rho[c][a] * src[c][a][j]**2
            t += w * rho[c][last] * dst[c][last][j]**2
        assert s == x and t == y
    # Gibbs price against a fixed reference and coverage by a small ball.
    for row in gamma:
        for g in range(m):
            q = [rng.randrange(1, 31) for _ in range(l)]
            z = sum(s*F(1, 2**a) for s, a in zip(sigma, q))
            posterior = [s*F(1, 2**a)/z for s, a in zip(sigma, q)]
            assert sum(posterior) == 1
            for p, s, a in zip(posterior, sigma, q):
                if s:
                    assert p * 2**a * z == s
            for r in (3, 7, 20):
                assert z*2**r >= sum(s for a, s in zip(q, sigma) if a <= r)


def pricing():
    rng = Random(2844009)
    n = 0
    for a, b, c in product(range(1,5), range(2,8), range(2,6)):
        for singular in (0,1):
            permutation_budget(rng,a,b,c,singular)
            n += 1
    print("HC7a and HC10, finite conditional tables", n)


if __name__ == "__main__":
    exact_hc()
    pricing()
