"""Rational bounds for spatial disclosures in an ordinary periodic 4d Wilson box."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod, sqrt, tanh
from random import Random


def chebyshev(n, x):
    a, b = Q(1), x
    for _ in range(n):
        a, b = b, 2*x*b-a
    return a


def parameters(beta):
    a = beta/2
    v = 12*a*a/(1-6*a)
    eta, d = a+v, 1-12*a-2*v
    assert d-2*eta == (1-18*a)*(1-2*a)/(1-6*a) > 0
    return a, eta, d


def density_cap(x, terms):
    exp_sum = exp_term = z_sum = z_term = Q(1)
    for j in range(1, terms+1):
        exp_term *= x/j
        exp_sum += exp_term
        z_term *= x*x/(4*j*(j+1))
        z_sum += z_term
    assert x < terms+2
    exp_upper = exp_sum+(exp_term*x/(terms+1))/(1-x/(terms+2))
    return exp_upper/z_sum


def constants(beta, k):
    a, eta, d = parameters(beta)
    hit = 1/chebyshev(k, d/(2*eta))
    c_upper = density_cap(6*beta, 21)
    direction = Q(8, 3)*c_upper*hit**2
    rate = float(2*eta)/(float(d)+sqrt(float(d*d-4*eta*eta)))
    return hit, direction, rate


def entropy_threshold_lower(p):
    # f(p)=sqrt(1-p²) atanh(sqrt(1-p²)); each retained term is nonnegative.
    z = 1-p*p
    return sum(z**j/(2*j-1) for j in range(1, 18))


def estimate(l, k, beta, target, outward, edge_upper):
    hit, direction, rate = constants(beta, k)
    mu = 2*(2*l**3+1)*direction
    assert mu < outward and mu < entropy_threshold_lower(target) and direction < edge_upper
    lo, hi = target, Q(1)
    for _ in range(32):
        mid = (lo+hi)/2
        if mu < entropy_threshold_lower(mid):
            lo = mid
        else:
            hi = mid
    a, eta, d = parameters(beta)
    prev, det = Q(1), d
    for _ in range(2, k):
        prev, det = det, d*det-eta*eta*prev
    force = beta**2*(3+24/(1-3*beta))
    old = Q(3, 4)*l**3*force**2*eta**(k-2)/det
    print(f'{l:2d} {2*k:2d} {str(beta):>6s} {rate:.8f} {float(hit):.9g}'
          f' {float(direction):.9g} {float(mu):.11f} {float(lo):.11f}'
          f' {float(old)*tanh(float(old)):.8f}')


def physical_force_input(l, beta, purity, sufficient):
    cap = density_cap(6*beta, 96)
    allowed = 3*entropy_threshold_lower(purity)/((2*l**3+1)*cap)
    assert sufficient**2 < allowed
    print(f'{l:2d} {float(beta):.6f} {float(cap):.8f} {sqrt(float(allowed)):.10f}',
          'sufficient RMS', float(sufficient))


def advance(site, i, sizes):
    y = list(site)
    y[i] = (y[i]+1) % sizes[i]
    return tuple(y)


def graph_check(l, k, beta):
    sizes = (l, l, l, 2*k)
    a, eta, d = parameters(beta)
    rows = defaultdict(Counter)
    for x in product(*(range(n) for n in sizes)):
        for i, j in combinations(range(4), 2):
            face = [(x, i), (advance(x, i, sizes), j),
                    (advance(x, j, sizes), i), (x, j)]
            assert len(set(face)) == 4
            for e, f in combinations(face, 2):
                rows[e][f] += 1
                rows[f][e] += 1
    tau = d/(2*eta)
    spatial = [chebyshev(abs(t-k), tau)/chebyshev(k, tau) for t in range(2*k)]
    time = [6*a*(spatial[t]+spatial[(t+1)%(2*k)])/(1-6*a) for t in range(2*k)]
    def h(link):
        x, i = link
        return (time if i == 3 else spatial)[x[3]]

    remote = {e for e in rows if e[0][3] == 0 and e[1] != 3}
    target = {e for e in list(rows)[::5] if e in remote}
    pins = {e for e in list(rows)[::7] if e[0][3] == k and e[1] != 3}
    for e, row in rows.items():
        assert sum(row.values()) == 18
        assert all(rows[f][e] == n for f, n in row.items())
        if e in remote:
            assert h(e) == 1
        else:
            assert h(e) == a*sum(n*h(f) for f, n in row.items())
        if e not in target | pins:
            assert h(e) >= a*sum(n*(1 if f in target else h(f))
                                  for f, n in row.items() if f not in pins)


def forest_check(l):
    sites = list(product(range(l), repeat=3))
    sizes = (l,)*3
    edges = [(x, i) for x in sites for i in range(3)]
    def counts(order):
        parent = {x: x for x in sites}
        cyclic = {x: False for x in sites}
        def root(x):
            while x != parent[x]:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        paid = births = 0
        for x, i in order:
            v, w = root(x), root(advance(x, i, sizes))
            if v == w:
                births += not cyclic[v]
                cyclic[v] = True
                paid += 1
            else:
                paid += cyclic[v] and cyclic[w]
                parent[w] = v
                cyclic[v] = cyclic[v] or cyclic[w]
        assert paid == 2*l**3+births
        return paid

    tree = {((x, y, z), i) for x, y, z in sites for i in range(3)
            if (i == 0 and x+1 < l) or (i == 1 and x == 0 and y+1 < l)
            or (i == 2 and x == y == 0 and z+1 < l)}
    assert counts(sorted(edges, key=lambda e: e not in tree)) == 2*l**3+1
    tiled = set()
    for x, y, z in product(range(0, l, 2), range(0, l, 2), range(l)):
        tiled.update([((x,y,z), 0), ((x+1,y,z), 1), ((x,y+1,z), 0), ((x,y,z), 1)])
    assert counts(sorted(edges, key=lambda e: e not in tiled)) == 2*l**3+l**3//4
    Random(614829).shuffle(edges)
    assert 2*l**3+1 <= counts(edges) <= 2*l**3+l**3//4


def cylinder_contraction():
    # The integral over each of the three eliminated connectors is only quadratic.
    group = (1, -1, 2, -2, 3, -3, 4, -4)
    table = [[1,2,3,4], [2,-1,4,-3], [3,-4,-1,2], [4,3,-2,-1]]
    def mult(*args):
        s = 1
        for x in args:
            s = (1 if s*x > 0 else -1)*table[abs(s)-1][abs(x)-1]
        return s
    def inv(e):
        return e if abs(e) == 1 else -e
    def half(e):
        return e if abs(e) == 1 else 0
    for A, B, g in [(1,1,1), (2,2,3), (-2,2,4), (2,3,1), (1,-1,3)]:
        total = 0
        for q in product(group, repeat=3):
            loop = (g,)+q+(g,)
            total += prod(half(mult(A if i == 0 else 1, loop[i+1],
                                   inv(B) if i == 0 else 1, inv(loop[i]))) for i in range(4))
        assert Q(total, 8**3) == Q(2*half(mult(A,g,inv(B),inv(g))), 128)
    variance = sum((2*half(mult(A,g,inv(B),inv(g)))-2*half(A)*half(B))**2
                   for A, B, g in product(group, repeat=3))/Q(8**3)
    assert variance/128 == Q(3, 512)


if __name__ == '__main__':
    graph_check(3, 3, Q(7, 100))
    graph_check(4, 2, Q(21, 200))
    forest_check(4)
    cylinder_contraction()
    print(' L  m   beta  rate       hit         KL/edge      mu            p lower       prior mu')
    estimate(12, 3, Q(7,100), Q('.94642695'), Q('.108146'), Q('.0000156416'))
    estimate(24, 6, Q(19,200), Q('.95895974'), Q('.082662'), Q('.00000149483'))
    estimate(48, 12, Q(21,200), Q('.98837535'), Q('.023295'), Q('.0000000526590'))
    print(' L beta      density cap   RMS threshold')
    physical_force_input(12, Q('2.299188'), Q('.94636'), Q('.00119270'))
    physical_force_input(24, Q('2.510363'), Q('.94418'), Q('.00040335'))
