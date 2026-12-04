"""Independent finite checks for the mirror-plane proof. Run with Python 3."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, expm1, hypot, log1p


def face(site, axis, normal, periods):
    def shifted(direction):
        values = list(site)
        values[direction] = (values[direction] + 1) % periods[direction]
        return tuple(values)
    return {(site, axis), (site, normal), (shifted(axis), normal), (shifted(normal), axis)}


def geometry(periods):
    plane = (0, 0, 0, 0)
    behind = (0, 0, periods[2] - 1, 0)
    words = [face(s, a, 2, periods) for s in (plane, behind) for a in (0, 1)]
    private = [((0, 0, z, 0), 0) for z in (1, periods[2] - 1)]
    assert [[i for i, word in enumerate(words) if e in word] for e in private] == [[0], [2]]
    for site in product(*(range(n) for n in periods)):
        for a, b in combinations(range(4), 2):
            assert not set(private) <= face(site, a, b, periods)
    for ell in range(1, periods[-1] // 2 + 1):
        for pos, axis in private:
            assert pos[-1] not in (ell, periods[-1] - ell) and pos[2] != 0


def conditional_identity():
    # Exchange the two interior signs and reverse the oriented endpoint.
    states = list(product((-1, 1), repeat=4))
    def rho(s):
        old, endpoint, left, right = s
        return old, -endpoint, right, left
    weight = {s: 9 + s[0]*s[2]*s[3] + 2*s[1]*(s[2]-s[3]) for s in states}
    assert all(weight[s] == weight[rho(s)] > 0 for s in states)
    def inner(u, v):
        return Q(sum(weight[s]*u[s]*v[s] for s in states), sum(weight.values()))
    def residual(v, key):
        groups = {}
        for s in states:
            groups.setdefault(key(s), []).append(s)
        return {s: v[s]-Q(sum(weight[x]*v[x] for x in group), sum(weight[x] for x in group))
                for group in groups.values() for s in group}
    g = {s: (2+s[0])*s[2] for s in states}
    odd = {s: g[s]-g[rho(s)] for s in states}
    assert residual(odd, lambda s: s[0]) == odd
    tagged = residual(odd, lambda s: s[:2])
    assert tagged != odd
    for a, b in product(range(-3, 4), repeat=2):
        f = {s: a*odd[s]+b*s[0]*s[1] for s in states}
        old = residual(f, lambda s: s[:2])
        new = residual(f, lambda s: s[:3])
        delta = {s: old[s]-new[s] for s in states}
        assert 2*inner(delta, g) == inner(old, tagged)
        assert inner(delta, g)**2 <= inner(delta, delta)*inner(g, g)


def chebyshev_pair(n, x):
    t, u = Q(1), Q(0)
    for _ in range(n):
        t, u = x*t - (1-x*x)*u, t+x*u
    assert t*t+(1-x*x)*u*u == 1
    return t, u


def verify_filter():
    for n in (3, 17, 87, 123):
        for x in map(Q, ('0', '1/20000', '1/729', '1/5', '1/2', '6/7', '1')):
            _, u = chebyshev_pair(n, 1-2*x)
            r = (1-x)*u/n
            assert abs(r) <= 1 and 4*n*n*x*r*r <= (1-x)
            v = 1-r*r
            for k in (1, 2, 4):
                gate = sum(comb(2*k-1, j)*v**j*(1-v)**(2*k-1-j) for j in range(k, 2*k))
                assert 0 <= gate <= 1 and (1-gate)**2 <= 2*r*r
                if k == 1:
                    assert gate == v
    assert Q(416, 4*87**2) <= Q(1, 72) and Q(416, 2*123**2) <= Q(1, 72)
    assert (Q(22, 7)/(2*123))**2 < Q(1, 6000)
    for b in map(Q, (2, 3, 17, 800)):
        assert 3*b*b/((4+6*b)*(3+12*b)) >= Q(1,36)
    assert Q(1,36)**2/(Q(25,2)*50) == Q(1,810000)
    assert Q(1,72)**2/(Q(25,2)*50) == Q(1,3240000)


def spectrum_control():
    # w(t) = exp(-mt) t^(-p), with an absolutely continuous threshold.
    # The massless p=8 example is also the conformal scalar shear.
    for mass in (0, .25, 2):
        previous = 10
        for t in (1, 8, 64, 512, 4096, 65536):
            length = hypot(t, 2)
            step = 4/(t+length)
            log_ratio = -mass*step-8*log1p(step/t)
            effective = -log_ratio/step
            assert mass <= effective <= mass+8/t
            assert effective < previous
            previous = effective
            odd = -expm1(log_ratio)
            assert odd > 0
        assert abs(t*odd/2-mass) < .001


if __name__ == '__main__':
    for sides in ((4,4,4,4), (4,6,4,6), (6,4,8,4)):
        geometry(sides)
    conditional_identity()
    verify_filter()
    spectrum_control()
    print("Mirror geometry, 49 endpoint identities, filter certificates and spectral controls passed.")
    from band import run
    run()
