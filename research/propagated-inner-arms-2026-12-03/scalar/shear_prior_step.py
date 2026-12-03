"""Check the adjacent-column comparison and disjoint, asymmetric corner rule."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, log, prod
import json

import numpy as np


def constants():
    assert Q(29, 120) >= Q(6, 25)
    assert (Q(29, 10)-Q(44, 25))**2 > Q(3*19**2, 4*264)
    assert Q(29, 20)+Q(1, 20) == Q(3, 2)
    assert 22*4800 == 105600
    assert 2*(2*105600+5)+4 < 500000
    assert 8*16 > 3*Q(22, 7)**3
    assert 512*500000**2 < Q(27, 10)**34
    e_lo = sum(Q(1, factorial(i)) for i in range(24))
    upper = (e_lo**2+1)/(2*e_lo*(e_lo**2-1))
    assert upper < Q("0.241519343534")
    assert Q(1, 4)-1/(2*e_lo) > Q("0.06606027")
    assert (Q(1, 4)-1/(2*e_lo))/(e_lo+2*Q(1, factorial(24))) > Q("0.02430")
    def improved(beta):
        return beta/2 > 46+log(2)+6*log(beta)
    first = next(b for b in range(1, 500) if improved(b))
    assert not any(improved(b) for b in [2.299188, 2.510363])
    return dict(first_integer_with_smaller_uncapped_scale=first,
                middle_m2_lower="0.008480656466", middle_growing_m_lower="0.06606027",
                production_scale_improved=False, exponent="3/2", polynomial_power=6)


def corner_weight(alpha, p, c):
    """r,b,untouched in the independently thinned comparison law."""
    r = [c*a for a in alpha]
    b = [c*p*(1-a) for a in alpha]
    return (1-prod(1-v for v in r)-prod(1-v for v in b)
            + prod(1-v-w for v, w in zip(r, b)))


def colors():
    count = 0
    for k in range(1, 6):
        for a in product((Q(0), Q(1, 5), Q(1, 2)), repeat=k):
            w = 1-prod(1-u for u in a)
            assert corner_weight(a, 1, 1) == w-prod(a)
            for p in (Q(1, 7), Q(1, 2), Q(1)):
                m = corner_weight(a, p, 1)
                for c in (Q(1, 4), Q(2, 3), Q(1)):
                    f = corner_weight(a, p, c)
                    assert c*c*m <= f <= m <= w
                    assert c*(1-(1-c*p*(1-max(a)))**(k-1))*w <= f
                    assert w-f <= (1-c)*w+max(a)/(p*(1-max(a)))
                    count += 1
    # Independently enumerate disjoint marks and all joint assignments
    # of three fair signs, checking a non-additive test function.
    a = [Q(1, 3), Q(2, 7), Q(1, 5)]
    p = Q(3, 8)
    def f(u):
        x, y, z = u
        return 4+x-3*y+2*x*y+5*y*z-7*x*y*z
    obs = Q(0)
    signs = list(product((-1, 1), repeat=3))
    for mark in product(range(3), repeat=3):
        mass = prod(((1-p)*(1-t), t, p*(1-t))[r] for r, t in zip(mark, a))
        for x, y in product(signs, repeat=2):
            def at(s):
                return f([v if r & s else u for u, v, r in zip(x, y, mark)])
            obs += mass*(at(0)-at(1)-at(2)+at(3))**2/256
    expected = 4*corner_weight(a[:2], p, 1)+25*corner_weight(a[1:], p, 1)
    expected += 49*corner_weight(a, p, 1)
    assert obs == expected
    # Replacing a pair independently is equivalent to conditioning on
    # all retained pairs and squaring the conditional mean difference.
    t = Q(2, 3)
    checked = Q(0)
    for red, keep in product(product((0, 1), repeat=3), repeat=2):
        mass = prod(u if r else 1-u for r, u in zip(red, a))
        mass *= t**sum(keep)*(1-t)**(3-sum(keep))
        table = {}
        for x, y in product(signs, repeat=2):
            key = tuple((l, r) for l, r, b in zip(x, y, keep) if b)
            delta = f(x)-f([r if b else l for l, r, b in zip(x, y, red)])
            table[key] = table.get(key, 0)+delta
        checked += mass*sum(v*v for v in table.values())/(128*4**(3-sum(keep)))
    def wt(indices):
        return t**len(indices)*(1-prod(1-a[i] for i in indices))
    assert checked == wt([0])+9*wt([1])+4*wt([0, 1])+25*wt([1, 2])+49*wt([0, 1, 2])
    return dict(rational_comparisons=count, exhaustive_corner_states=27*64,
                four_corner_moment=str(obs), paired_retention_states=4096,
                paired_retention_moment=str(checked))


def sample_corners(alpha, p, initial, fresh, f1, f2, rng):
    """Independent conditional replicas. f1,f2 must use separate path noise."""
    a = np.asarray(alpha)
    if np.any((a < 0) | (a > 1)) or not 0 <= p <= 1:
        raise ValueError("invalid probability")
    u = rng.random(len(a))
    marks = np.where(u < a, 1, np.where(u < a+(1-a)*p, 2, 0))
    def delta(f):
        def corner(s):
            return f(tuple(y if r & s else x for x, y, r in zip(initial, fresh, marks)))
        return corner(0)-corner(1)-corner(2)+corner(3)
    return np.vdot(delta(f1), delta(f2)).real/4


def sample_retention(alpha, t, pairs, independent_pairs, f1, f2, rng):
    """Each pair contains iid conditional values. The two arms use independent noise."""
    a = np.asarray(alpha)
    if (np.any((a < 0) | (a > 1)) or not 0 <= t <= 1 or
            len(pairs) != len(a) or len(independent_pairs) != len(a)):
        raise ValueError("invalid paired design")
    red = rng.random(len(a)) < a
    keep = rng.random(len(a)) < t
    def diff(f, inputs):
        x = tuple(l for l, _ in inputs)
        y = tuple(r if b else l for b, (l, r) in zip(red, inputs))
        return f(x)-f(y)
    second = [u if k else v for k, u, v in zip(keep, pairs, independent_pairs)]
    return np.vdot(diff(f1, pairs), diff(f2, second)).real/2


def geometry():
    """Floating stress test of the constructive proof, not a continuum bound."""
    rng = np.random.default_rng(330416)
    norm = np.linalg.norm
    def unit():
        x = rng.normal(size=4)
        return x/norm(x)
    def message(mu, x, beta):
        v = beta*(mu@x)
        p = np.exp(v-v.max())
        return (v.max()+log(p.mean()))/beta, (p@mu)/p.sum()
    counts = dict(tests=0, direct=0, rotated=0, shortened=0)
    axis = np.eye(4)[0]
    for iteration in range(400):
        if iteration < 4:
            mu = nu = np.array([axis, -axis])
            h = axis*[0., 1.2, 4., -4.][iteration]
            k = -h
            a0, a1 = (axis, axis), (-axis, -axis)
            beta = 80.
        else:
            mu, nu = (np.array([unit() for _ in range(6)]) for _ in range(2))
            h, k = (unit()*rng.uniform(0, 4) for _ in range(2))
            a0, a1 = (unit(), unit()), (unit(), unit())
            beta = rng.uniform(1., 100.)
        def data(x, y):
            l, g = message(mu, x, beta)
            r, j = message(nu, y, beta)
            return x@y+x@h+y@k+l+r, y+h+g, x+k+j
        def ascend(pair):
            x, y = pair
            for _ in range(105601):
                m, g, j = data(x, y)
                if norm(g-x*(x@g)) > 1/20:
                    x = g/norm(g)
                elif norm(j-y*(y@j)) > 1/20:
                    y = j/norm(j)
                else:
                    return x, y
                assert data(x, y)[0] > m+1/4800-1e-12
            raise AssertionError("ascent")
        x, y = ascend(a0)
        X, Y = ascend(a1)
        E, g, j = data(x, y)
        F, G, J = data(X, Y)
        p, q = (x-X)/2, (y-Y)/2
        D = p@q
        counts["tests"] += 1
        if D <= 0:
            assert max(data(x, Y)[0], data(X, y)[0]) >= min(E, F)-1e-11
            counts["direct"] += 1
            continue
        counts["rotated"] += 1
        e = np.linalg.svd(np.stack((x, X, y+Y)), full_matrices=True)[2][-1]
        r = e-(e@q)*q/(q@q)
        if norm(y+Y) > 1e-10:
            r -= (r@(y+Y))*(y+Y)/norm(y+Y)**2
        r /= norm(r)
        assert norm(p)*norm(q)*(e@r) >= D-1e-10
        def scale(lam):
            if lam <= 2.9:
                return .5
            counts["shortened"] += 1
            return 1.45/lam
        def cross(x, y, X, Y, p, q, g, J):
            a, b = scale(g@p), scale(-J@q)
            best = -np.inf
            for s in (-1, 1):
                u = x-a*p+s*norm(p)*(2*a-a*a)**.5*e
                v = Y+b*q+s*norm(q)*(2*b-b*b)**.5*r
                assert max(abs(norm(u)-1), abs(norm(v)-1)) < 1e-9
                assert data(u, y)[0] >= data(x, y)[0]-1.5-1e-10
                assert data(X, v)[0] >= data(X, Y)[0]-1.5-1e-10
                best = max(best, data(u, v)[0])
            assert best >= data(x, Y)[0]+2.5*D-(g@p-J@q)/2-1e-9
            return best
        v = cross(x, y, X, Y, p, q, g, J)
        w = cross(X, Y, x, y, -p, -q, G, j)
        assert max(v, w) >= (E+F)/2-1.5-1e-9
    assert min(counts.values()) > 0
    return counts


if __name__ == "__main__":
    print(json.dumps(dict(constants=constants(), masks=colors(), geometry=geometry()),
                     indent=2, sort_keys=True))
