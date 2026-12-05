#!/usr/bin/env python3
"""Exact controls for the Wilson cell and signed-tail reductions."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
import json


COUNTS = Counter()


def check(condition, name):
    assert condition, name
    COUNTS[name] += 1


def norm2(a):
    return sum(x*x for x in a)


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def qconj(a):
    return a[0], -a[1], -a[2], -a[3]


def qmul(a, b):
    r, i, j, k = a
    s, l, m, n = b
    return (r*s-i*l-j*m-k*n, r*l+i*s+j*n-k*m,
            r*m-i*n+j*s+k*l, r*n+i*m-j*l+k*s)


def qpoint(v):
    squared = norm2(v)
    return ((1-squared)/(1+squared), *(2*x/(1+squared) for x in v))


def plaquette(links, orientations):
    result = (Q(1), Q(0), Q(0), Q(0))
    for link, reversed_edge in zip(links, orientations):
        result = qmul(result, qconj(link) if reversed_edge else link)
    return result[0]


def mixed_difference(links, orientations, slots, changes):
    total = Q(0)
    for flags in product((0, 1), repeat=2):
        row = list(links)
        for index, flag in enumerate(flags):
            if flag:
                row[slots[index]] = changes[index]
        total += (-1)**sum(flags) * plaquette(row, orientations)
    return total


def quaternion_checks():
    random = Random(20261205)
    for _ in range(256):
        points = [qpoint(tuple(Q(random.randrange(-8, 9), 64) for _ in range(3)))
                  for _ in range(6)]
        links, changes = points[:4], points[4:]
        check(all(norm2(x) == 1 for x in points), "actual rational unit quaternions")
        for slots in combinations(range(4), 2):
            for orientations in ((0, 0, 1, 1), (1, 0, 1, 0)):
                mixed = mixed_difference(links, orientations, slots, changes)
                bound = norm2(subtract(links[slots[0]], changes[0]))
                bound *= norm2(subtract(links[slots[1]], changes[1]))
                check(mixed*mixed <= bound, "Wilson plaquette mixed change square")

    origin = (Q(1), Q(0), Q(0), Q(0))
    for tau in (Q(1, 256), Q(1, 512), Q(1, 1024)):
        point = qpoint((tau, Q(0), Q(0)))
        mixed = mixed_difference([origin]*4, (0, 0, 1, 1), (0, 1), (point, point))
        chord2 = norm2(subtract(point, origin))
        check(mixed == -point[0]*chord2 and mixed < 0,
              "nonzero mixed nearest-identity plaquette")
        check(chord2 < Q(1, 16)**2, "small-cell chord scale")


def chebyshev(degree, x):
    previous, current = Q(1), x
    for _ in range(degree-1):
        previous, current = current, 2*x*current - previous
    return current


def slab_checks():
    g, colors = 14, 15
    s = 2*g*colors + 1
    for degree in range(1, 19):
        for h in (Q(1, 196), Q(1, 70), Q(1, 11), Q(1)):
            check(chebyshev(degree, 1+h) >= 1 + degree**2*h,
                  "Chebyshev conditional separation bound")
    check(chebyshev(g, 1+Q(1, g*g)) >= 2, "universal time separation")
    check(s == 421 and Q(9*s, 2) == Q(3789, 2), "loss coefficient")

    for beta, links, eta in ((Q(8), 192, Q(1, 16)), (Q(0), 192, Q(1, 16)),
                             (Q(200), 49152, Q(1, 256)), (Q(2), 3, Q(1, 5))):
        alpha = g*beta*eta**2/4
        check(alpha <= Q(1, 2), "cell interdependence cap")
        check(links*eta**2 <= 1, "volume-rescaled cell cap")
        radius = s
        while 8*beta*eta*links*Q(1, 2)**(radius-1) > Q(1, 4):
            radius += 1
        xi = 4*beta*eta*links*alpha**(radius-1)/(1-alpha)
        check(xi <= Q(1, 4) and radius >= s, "relative exterior cap")
        check(Q(1)/(1-xi) <= Q(4, 3), "series envelope for exterior density ratio")
        if beta == 8:
            check(alpha == Q(7, 64) and radius == 421, "explicit SU2 example")

    random = Random(8321)
    for sites in range(3, 13):
        alpha = Q(1, 2)
        transfer = [[] for _ in range(sites)]
        for i in range(sites):
            for j in (i-1, i+1):
                if 0 <= j < sites:
                    transfer[i].append((j, Q(random.randrange(0, 5), 20)))
        row = [Q(i == 0) for i in range(sites)]
        total = [Q(0) for _ in range(sites)]
        for steps in range(1, sites+8):
            row = [sum(value*row[j] for j, value in neighbors)
                   for neighbors in transfer]
            for i in range(1, sites):
                if steps < i:
                    check(row[i] == 0, "influence cannot skip layers")
                total[i] += row[i]
                check(total[i] <= alpha**i/(1-alpha), "path sum across slab")


def average(atoms, observable):
    return sum(weight*observable(atom) for weight, atom in atoms)


def covariance(atoms, left, right):
    return average(atoms, lambda a: left(a)*right(a)) - (
        average(atoms, left)*average(atoms, right))


def variance(atoms, observable):
    return covariance(atoms, observable, observable)


def relative_checks():
    values = (-2, 0, 3, 5)
    base = ((Q(1, 8), values[0]), (Q(1, 8), values[1]),
            (Q(3, 8), values[2]), (Q(3, 8), values[3]))
    for perturbation in (Q(1, 9), Q(1, 8), Q(1, 4), Q(1, 3)):
        positive = tuple((p*(1+perturbation*(-1)**i), value)
                         for i, (p, value) in enumerate(base))
        negative = tuple((p*(1-perturbation*(-1)**i), value)
                         for i, (p, value) in enumerate(base))
        for transform in (lambda x: x, lambda x: x*x-4, lambda x: Q(3*x, 7)):
            baseline = variance(base, transform)
            means = [average(law, transform) for law in (positive, negative)]
            before = average(base, transform)
            loss = sum((after-before)**2 for after in means)/2
            check(loss <= perturbation**2*baseline, "relative source mean error")
            check(baseline == loss+(variance(positive, transform)+
                                    variance(negative, transform))/2,
                  "finite-label source loss decomposition")
            good_variance = (variance(positive, transform)+variance(negative, transform))/2
            check(baseline <= Q(9, 8)*good_variance, "exterior removal price")

    for left, right in product((Q(1, 4), Q(1), Q(5), Q(8)), repeat=2):
        for rho in (Q(-1, 2), Q(0), Q(1, 2)):
            cov = rho*left*right
            check(left**2+right**2-2*cov >= (left**2+right**2)/2,
                  "physical pair loss without conditional stationarity")


def signed_and_sparsity_checks():
    for probabilities in product((Q(1, 4), Q(1, 2)), repeat=4):
        atoms = [(Q(1), list(bits)) for bits in product((0, 1), repeat=4)]
        for i in range(len(atoms)):
            weight, bits = atoms[i]
            for bit, p in zip(bits, probabilities):
                weight *= p if bit else 1-p
            atoms[i] = weight, bits
        funcs = (lambda bits: bits[0]*bits[1], lambda bits: bits[1]*bits[2],
                 lambda bits: bits[2]*bits[3], lambda bits: bits[1]*bits[3])
        for dual in product((-1, 0, 2), repeat=len(funcs)):
            f = lambda bits: sum(a*g(bits) for a, g in zip(dual, funcs))
            check(variance(atoms, f) <= 2*3*2*norm2(dual),
                  "bounded marked support variance")
    supports_raw, loads_raw = 56, 13*42
    supports_marks, loads_marks = 18, 4*42
    check((supports_raw, loads_raw, supports_marks, loads_marks) == (56, 546, 18, 168),
          "terminal sparse support constants")

    for eps in (Q(1, 4), Q(1, 2), Q(3, 4)):
        for f, d, ef, ed in product((-2, -1, 0, 1, 2), repeat=4):
            signed = (f+ef)**2-(d+ed)**2
            bound = (1+eps)*f*f-(1-eps)*d*d+(1+1/eps)*ef*ef+(1/eps-1)*ed*ed
            check(signed <= bound, "signed Young preserves safe cross prices")

    # Exact label/within-label/center-shift split on one SU2 coordinate.
    for p in (Q(1, 5), Q(2, 3), Q(3, 4)):
        first = ((p, -1), (1-p, 0))
        second = ((1-p, 1), (p, 2))
        full = tuple((weight/2, atom) for law in (first, second) for weight, atom in law)
        response = lambda atom: qpoint((Q(atom, 3), Q(1, 7), Q(0)))[1]
        source = lambda atom: Q(atom**2+atom, 7)
        mu = average(full, response)
        raw_tensor = lambda atom: (response(atom)-mu)**2
        label_atoms = tuple((Q(1, 2), (average(law, source), average(law, raw_tensor)))
                            for law in (first, second))
        coarse = covariance(label_atoms, lambda a: a[0], lambda a: a[1])
        within = Q(0)
        for law in (first, second):
            m = average(law, response)
            within += (covariance(law, source, lambda atom: (response(atom)-m)**2)
                       + 2*(m-mu)*covariance(law, source, response))/2
        check(coarse+within == covariance(full, source, raw_tensor),
              "full signed source uses center-shift covariance exactly")


def main():
    quaternion_checks()
    slab_checks()
    relative_checks()
    signed_and_sparsity_checks()
    print(json.dumps({
        "passed": sum(COUNTS.values()),
        "checks": dict(COUNTS),
        "scope": "Exact Fraction checks, including rational SU(2) plaquette evaluations; no floating-point quadrature, sampling or collective matrix enclosure."
    }, indent=2))


if __name__ == "__main__":
    main()
