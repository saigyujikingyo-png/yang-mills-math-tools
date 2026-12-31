"""Finite checks for the local calculations, without Wilson sampling."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod


def powers():
    a, R, s, r, D = F(1, 12), F(63, 500), F(17, 100), F(7, 40), F(19, 100)
    b, eps, d, e1 = F(1, 1000), -F(1, 2), -F(11, 50), -F(43, 100)
    e = eps + b
    d0 = e + 2*r - a
    direct, direct_e = -F(141, 1000) - a, -F(89, 200)
    audit = (
        r-3*a, 2*e1+4*r, 8*r - r - 3*a - 1, 3*b + d0 - d,
        6*b + r + d0, 3*b + r + d, 2*d - e1, e1 + 2*r,
        3*b+d0-direct, 2*direct-direct_e, direct_e+direct+2*r+(a+3*r)/2,
    )
    assert audit == (-F(3, 40), -F(4, 25), -F(1, 40), -F(7, 750),
                     -F(77, 1500), -F(21, 500), -F(1, 100), -F(2, 25),
                     -F(1, 200), -F(11, 3000), -F(91, 6000))
    assert D > r > s > R > a and r - s > 2*b
    m, B, smooth = R - a, R - a/2, -(R + 3*a)/2
    L = max(-2*a, eps+3*a/2, eps+R, eps+2*B)
    margins = {
        'smooth product': 2*smooth-R-eps, 'angle divergence': m+R-s,
        'odd coefficient': -4*a-s-eps, 'commutator': R-3*a,
        'nonlinear smoothed face': eps+2*B-smooth,
        'Gram same side': eps+B-smooth, 'vector derivative': eps+B+m,
        'd*psi derivative': B+m-2*R, 'd*psi alias': -R-3*a-s-eps,
        'embedded projection': m+L, 'Q1 face tail': R/2-2*a,
        'Q1 gradient remainder': eps+R+2*m, 'Q1 tree tail': R-7*a/2,
        'boundary times Q1': smooth+B, 'Q1 times Q0': eps+R+2*B,
        'second order times Q1': 2*eps+R+3*B,
        'divergence times Q1': eps+R+(m+R-s)+B,
        'Q1 remainder': eps+2*B, 'Q0 times b1': smooth+B,
        'local history': R-5*a, 'block': R+eps,
    }
    assert margins['angle divergence'] == -F(1, 750)
    assert margins['smooth product'] == -F(1, 500)
    assert margins['odd coefficient'] == -F(1, 300)
    assert all(x < 0 for x in margins.values())
    # Two inadequate estimates, in exactly the same geometry.
    assert R - F(3, 2)*a > 0 and R - 3*a - 2*s > eps
    print('HT margins', len(audit), 'lift margins', len(margins),
          'least decay', -max(margins.values()))


def geometry():
    counted = 0
    for D in range(2, 17):
        s = D//2
        # Lists include odd lengths and lengths with uncovered remainders.
        values = [s, D+1, 4*D-1, 4*D, 4*D+1, 8*D-1, 9*D+3, 30*D+1]
        for three in product(values, repeat=3):
            volume, K, occupied = prod(three), 1, 1
            for length in three:
                if length < 4*D:
                    occupied *= length
                else:
                    k = 1 << ((length//(2*D)).bit_length()-1)
                    assert k >= 2 and length < 4*k*D <= 2*length
                    occupied *= k*D+1
                    K *= k
            assert 64*occupied >= volume
            assert volume >= K*prod(min(x, D) for x in three)
            counted += 1
    print('Nondivisible closed-band cases', counted)


one = (F(1), F(0), F(0), F(0))
zero = (F(0),)*4
colors = tuple(tuple(F(i == j) for i in range(4)) for j in range(1, 4))


def add(*quats):
    return tuple(sum(row) for row in zip(*quats))


def mul(p, q):
    a, b, c, d = p
    w, x, y, z = q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def scale(k, p):
    return tuple(k*x for x in p)


def bar(p):
    return p[0], -p[1], -p[2], -p[3]


def adj(p, q):
    return mul(mul(p, q), bar(p))


def shift(z, axis, step):
    return tuple(x+step*(i == axis) for i, x in enumerate(z))


# A finite family of deterministic rational connections. Noncommuting rotations
# make the signed-prefix and repeated-hit checks sensitive to orientation.
periods = (19, 3, 4, 5)
origin = (0, 0, 0, 0)


def physical(g):
    z, direction = g
    return tuple(x % n for x, n in zip(z, periods)), direction


@lru_cache(None)
def edge(e):
    z, direction = e
    seed = 1+direction+sum((2*i+1)*x for i, x in enumerate(z))
    q = add(scale(F(3, 5), one), scale(F(4*(-1)**seed, 5), colors[seed % 3]))
    assert mul(q, bar(q)) == one
    return q


@lru_cache(None)
def tree(z):
    y = origin
    out = []
    for axis, length in enumerate(z):
        sign = 1 if length >= 0 else -1
        for _ in range(abs(length)):
            nxt = shift(y, axis, sign)
            out.append(((y if sign == 1 else nxt, axis), sign))
            y = nxt
    assert y == z
    return tuple(out)


def inverse(path):
    return tuple((g, -sign) for g, sign in reversed(path))


def differentiate(path, velocity):
    value, deriv = one, zero
    for g, sign in path:
        e = physical(g)
        q = edge(e)
        tangent = mul(velocity.get(e, zero), q)
        if sign < 0:
            q, tangent = bar(q), bar(tangent)
        value, deriv = mul(value, q), add(mul(deriv, q), mul(value, tangent))
    return value, deriv


@lru_cache(None)
def T(z):
    return differentiate(tree(z), {})[0]


def lifted_velocity(weights, color):
    velocity = {}
    for g, coeff in weights.items():
        e = physical(g)
        velocity[e] = add(velocity.get(e, zero), scale(coeff, adj(bar(T(g[0])), color)))
    return velocity


def derivative_check():
    base = [((0, 0, 0, 0), 1), ((0, 1, 0, 0), 2), ((1, -1, 2, 0), 3),
            ((0, 0, 0, 0), 0), ((0, 0, 2, -2), 2)]
    offsets = [(0, 0, 0, 0), (0, 6, 0, 0), (0, -6, 4, -5),
               (0, 0, -8, 0), (0, -3, 4, 10), (0, 3, 0, -10)]
    weights = {(tuple(x+y for x, y in zip(z, delta)), i): F((j+1)*(k+1), 17)
               for j, (z, i) in enumerate(base) for k, delta in enumerate(offsets)}
    hits, checked = 0, 0
    for color in colors:
        Z = lifted_velocity(weights, color)

        def C(g):
            return adj(T(g[0]), Z.get(physical(g), zero))

        def P(z):
            value = zero
            for g, sign in tree(z):
                value = add(value, scale(sign, C(g)))
            return value

        for g in weights:
            z, i = g
            end = shift(z, i, 1)
            loop = tree(z) + ((g, 1),) + inverse(tree(end))
            q, tangent = differentiate(loop, Z)
            expected = add(mul(add(P(z), C(g)), q), scale(-1, mul(q, P(end))))
            assert expected == tangent
            checked += 1

        # Direct divergence in a fixed invariant frame versus summing all
        # physical occurrences, including hits before the last lifted edge.
        direct, by_hits = F(0), F(0)
        for g, coeff in weights.items():
            z, _ = g
            for index, direction in enumerate(colors, 1):
                q, dq = differentiate(tree(z), {physical(g): direction})
                dcolor = add(mul(mul(bar(dq), color), q), mul(mul(bar(q), color), dq))
                direct += coeff*dcolor[index]
                for h, sign in tree(z):
                    if physical(h) != physical(g):
                        continue
                    rel = mul(bar(q), T(h[0]))
                    v, w = adj(rel, direction), adj(bar(q), color)
                    by_hits -= sign*coeff*(mul(v, w)[index]-mul(w, v)[index])
                    hits += 1
        assert direct == by_hits
        assert direct != 0
    print('Exact lifted derivatives', checked, 'signed divergence contributions', hits)


if __name__ == '__main__':
    powers()
    geometry()
    derivative_check()
