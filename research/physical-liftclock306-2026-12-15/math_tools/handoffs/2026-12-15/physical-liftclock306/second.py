"""Exact finite checks for ExtendThin351. No Wilson-law sampling."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from random import Random


def powers():
    n, s, r, e = F(1, 12), F(17, 100), F(63, 500), -F(1, 2)
    q = r - n
    t = -2*r + 3*q/2
    mu = max(-2*n, e+2*r, e+3*n/2, e+q+n)
    assert q > 0 and r < F(1, 7)
    assert 2*t-r == e-F(1, 500)
    assert -s-4*n == e-F(1, 300)
    assert q+r-s == -F(1, 750)
    assert e+2*r-t == -F(3, 50)
    assert 3*q-s-4*r == e-F(23, 500)
    margins = {
        'E7': [e+r-t, e+2*r-t, e-t],
        'E9': [r-3*n],
        'E14': [r-3*n],
        'E19': [mu],
        'E20': [t, e+2*r, 2*e+4*r, e+2*r-3*n, q+r-s],
        'E21': [r+t, e+3*r, 2*e+5*r, e+r, e+3*r-3*n,
                q+mu, q+r-s, e+q+r, e+q+2*r],
        'E22': [3*(q-n)],
        'E23': [e+3*r, r-3*n, r-s, e+r, -s-4*n-e],
        'E24': [t+r, t+e+3*r, t-r, t+r-3*n, q-r, 3*q-s-4*r-e],
        'E25': [r-5*n, r+e],
    }
    for label, terms in margins.items():
        assert max(terms) <= -F(1, 750), (label, terms)
    print('Power checks', sum(map(len, margins.values())),
          'smallest gain', -max(max(terms) for terms in margins.values()))


one, zero = (1, 0, 0, 0), (0, 0, 0, 0)
colors = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
period = (7, 3, 2, 2)
nodes = list(product(*(range(p) for p in period)))


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def times(c, a):
    return tuple(c*x for x in a)


def mul(a, b):
    t, x, y, z = a
    u, i, j, k = b
    return (t*u-x*i-y*j-z*k, t*i+x*u+y*k-z*j,
            t*j-x*k+y*u+z*i, t*k+x*j-y*i+z*u)


def inv(a):
    r, x, y, z = a
    return (r, -x, -y, -z)


def ad(a, v):
    return mul(mul(a, v), inv(a))


def proj(z):
    return tuple(x % p for x, p in zip(z, period))


def step(z, axis, h=1):
    return tuple(x + (h if i == axis else 0) for i, x in enumerate(z))


def trace_path(z):
    cur = zero
    for i, x in enumerate(z):
        for _ in range(abs(x)):
            nxt = step(cur, i, 1 if x > 0 else -1)
            yield (cur, i, 1) if x > 0 else (nxt, i, -1)
            cur = nxt
    assert cur == z


def face(z, i, j):
    return ((z, i, 1), (step(z, i), j, 1), (step(z, j), i, -1),
            (z, j, -1))


rng = Random(351)
units = [tuple(F(c, 2) for c in v) for v in product((-1, 1), repeat=4)]
units += [plus(times(F(3, 5), one), times(F(4, 5), v)) for v in colors]
links = {(z, i): rng.choice(units) for z in nodes for i in range(4)}


def word(path, tangent):
    val, der = one, zero
    for z, i, sign in path:
        edge = proj(z), i
        u = links[edge]
        du = mul(tangent.get(edge, zero), u)
        if sign < 0:
            u, du = inv(u), inv(du)
        der = plus(mul(der, u), mul(val, du))
        val = mul(val, u)
    return val, der


@lru_cache(None)
def tree(z):
    return word(trace_path(z), {})[0]


def lifted_v(z, i):
    return mul(mul(tree(z), links[proj(z), i]), inv(tree(step(z, i))))


def source():
    # Multiple lifts hit the same edge, including negative and positive windings.
    coeff = defaultdict(list)
    for _ in range(95):
        z = tuple(rng.randint(-k, k) for k in (1, 7, 4, 4))
        i = rng.randrange(2)
        coeff[proj(z), i].append((z, rng.choice((-3, -2, 1, 2))))
    return coeff


def derivatives():
    aliases = source()
    assert max(map(len, aliases.values())) >= 2
    count = 0
    for color in colors:
        field = defaultdict(lambda: zero)
        for g, lifts in aliases.items():
            for z, w in lifts:
                field[g] = plus(field[g], times(w, ad(inv(tree(z)), color)))

        @lru_cache(None)
        def a(z, i):
            value = zero
            for zz, weight in aliases[proj(z), i]:
                p = mul(tree(z), inv(tree(zz)))
                value = plus(value, times(weight, ad(p, color)))
                pn = mul(tree(step(z, i)), inv(tree(step(zz, i))))
                assert pn == mul(mul(inv(lifted_v(z, i)), p), lifted_v(zz, i))
            assert value == ad(tree(z), field[proj(z), i])
            return value

        @lru_cache(None)
        def gamma(z):
            value = zero
            for start, i, sign in trace_path(z):
                value = plus(value, times(sign, a(start, i)))
            return value

        def lam(z, i):
            return plus(plus(a(z, i), gamma(z)), times(-1, gamma(step(z, i))))

        for _ in range(27):
            z = tuple(rng.randint(-k, k) for k in (1, 7, 4, 4))
            i, j = rng.choice(list(combinations(range(4), 2)))
            curl_a = curl_lam = zero
            for v, u, sign in face(z, i, j):
                end = step(v, u)
                path = list(trace_path(v)) + [(v, u, 1)]
                path += [(y, b, -s) for y, b, s in reversed(list(trace_path(end)))]
                val, direct = word(path, field)
                rhs = plus(mul(plus(a(v, u), gamma(v)), val),
                           times(-1, mul(val, gamma(end))))
                assert val == lifted_v(v, u) and direct == rhs
                curl_a = plus(curl_a, times(sign, a(v, u)))
                curl_lam = plus(curl_lam, times(sign, lam(v, u)))
                count += 1
            assert curl_a == curl_lam

        # Differentiate the action on the original torus. Compare with
        # individually lifted plaquette incidences, including inverse reads.
        direct = sum(-word(face(z, i, j), field)[1][0] for z in nodes
                     for i, j in combinations(range(4), 2))
        via_lifts = 0
        for (_, i), lifts in aliases.items():
            for z, w in lifts:
                for j in range(4):
                    if j == i:
                        continue
                    for root in (z, step(z, j, -1)):
                        path = face(root, min(i, j), max(i, j))
                        val = one
                        for y, b, sign in path:
                            u = lifted_v(y, b)
                            if sign < 0:
                                u = inv(u)
                            if (y, b) == (z, i):
                                u = (mul(color, u) if sign > 0
                                     else times(-1, mul(u, color)))
                            val = mul(val, u)
                        via_lifts -= w*val[0]
        assert direct == via_lifts
    print('Repeated-edge derivatives', count, 'action identities', len(colors))


def divergence():
    cases = 0
    nonzero = 0
    for z in [(0, -1, 0, 0), (0, 2, 0, 0), (0, -7, 0, 0),
              (0, -1, 2, 0), (0, -6, -4, 1), (1, 6, -4, 2)]:
        for color in colors:
            value = 0
            for k, v in enumerate(colors, 1):
                t, dt = word(trace_path(z), {(proj(z), 1): v})
                value += plus(mul(mul(inv(dt), color), t),
                              mul(mul(inv(t), color), dt))[k]
            if abs(z[1]) < period[1] and z[2:] == (0, 0):
                assert value == 0
            if proj(z)[2:] != (0, 0):
                assert value == 0
            nonzero += (value != 0)
            cases += 1
    assert nonzero
    print('Divergence cases', cases, 'nonzero lifted contributions', nonzero)


if __name__ == '__main__':
    powers()
    derivatives()
    divergence()
