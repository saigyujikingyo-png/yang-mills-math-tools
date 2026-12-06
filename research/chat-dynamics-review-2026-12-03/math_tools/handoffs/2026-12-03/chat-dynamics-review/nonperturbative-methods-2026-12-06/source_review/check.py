"""Exact checks for the finite identities in PROOF.md."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random


ONE = (F(1), F(0), F(0), F(0))
I = (F(0), F(1), F(0), F(0))
J = (F(0), F(0), F(1), F(0))
counts = Counter()
random = Random(20261206)


def check(label, condition):
    assert condition, label
    counts[label] += 1


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def norm_sq(a):
    return sum(x * x for x in a)


def times(a, b):
    r, x, y, z = a
    s, u, v, w = b
    return (r*s-x*u-y*v-z*w, r*u+x*s+y*w-z*v,
            r*v+y*s+z*u-x*w, r*w+z*s+x*v-y*u)


def conjugate(a):
    return (a[0], -a[1], -a[2], -a[3])


def adjoint(a, b):
    return times(times(a, b), conjugate(a))


def unit_sample():
    xyz = tuple(F(random.randrange(-3, 4), 4) for _ in range(3))
    square = norm_sq(xyz)
    return ((1 - square) / (1 + square), *(2*x/(1 + square) for x in xyz))


def next_site(site, direction, n):
    i, j = site
    if direction == 0:
        return ((i + 1) % n, j)
    return (i, (j + 1) % n)


def holonomy(links, site, direction, n):
    result = ONE
    for _ in range(n):
        result = times(result, links[site, direction])
        site = next_site(site, direction, n)
    return result


def diagonal_guard(first, second):
    a = first[1] ** 2
    b = second[2] ** 2
    return 4 * min(a, b)


def check_fibers(n, partial, mismatched):
    sites = list(product(range(n), repeat=2))
    left = {}
    guarded_rows = (n + 1)//2 if partial else n
    for i, j in sites:
        left[(i, j), 0] = I if i == n - 1 and j < guarded_rows else ONE
        left[(i, j), 1] = J if j == n - 1 and i < guarded_rows else ONE
    gauge = {y: unit_sample() for y in sites}
    gauged = {
        (y, v): times(times(gauge[y], a), conjugate(gauge[next_site(y, v, n)]))
        for (y, v), a in left.items()
    }
    right = dict(gauged)
    if mismatched:
        right[sites[-1], 1] = unit_sample()
    fields = {y: unit_sample() for y in sites}
    if sum(q[0] for q in fields.values()) < 0:
        fields = {y: tuple(-x for x in q) for y, q in fields.items()}
    theta = F(guarded_rows**2, n**2)
    gamma = F(4)
    coefficient = 2/(theta*gamma) + (1 + 2/theta)/16 if partial else 1/gamma

    action_twice = difference_sq = mismatch_sq = 0
    loop_defect = imaginary_difference_sq = 0
    large_guard_count = 0
    for y, u in fields.items():
        w = (F(0), *u[1:])
        local_guard = diagonal_guard(holonomy(left, y, 0, n), holonomy(left, y, 1, n))
        local_defect = 0
        if local_guard == gamma:
            large_guard_count += 1
        for v in range(2):
            z = next_site(y, v, n)
            a, b = gauged[y, v], right[y, v]
            h = holonomy(gauged, y, v, n)
            check("gauge_covariance", h == adjoint(gauge[y], holonomy(left, y, v, n)))
            local_defect += norm_sq(subtract(w, adjoint(h, w)))
            wz = (F(0), *fields[z][1:])
            imaginary_difference_sq += norm_sq(subtract(w, adjoint(a, wz)))
            difference_sq += norm_sq(subtract(u, adjoint(a, fields[z])))
            chord = norm_sq(subtract(times(u, b), times(a, fields[z])))
            plaquette = times(times(times(u, b), conjugate(fields[z])), conjugate(a))
            check("mixed_action_identity", chord == 2*(1 - plaquette[0]))
            action_twice += chord
            mismatch_sq += norm_sq(subtract(a, b))
        check("holonomy_floor", local_defect >= local_guard*norm_sq(w))
        loop_defect += local_defect
    check("guard_fraction", large_guard_count == theta*n*n)
    check("path_telescoping", loop_defect <= n*n*imaginary_difference_sq)
    check("mismatch_bound", difference_sq <= 2*(action_twice + mismatch_sq))
    if not mismatched:
        check("identical_fibers", difference_sq == action_twice and mismatch_sq == 0)
    check("edge_chord_bound", sum(norm_sq(subtract(u, ONE)) for u in fields.values())
          <= 2*n*n*coefficient*difference_sq)


def check_cartan_obstruction(n):
    """Link angles are rational multiples of pi, so no trigonometry is needed."""
    alpha3, alpha4 = F(2, 5), F(1, 3)

    def a3(i, j):
        return alpha3 - F(j, n) if i == n - 1 else 0

    def a4(i, j):
        return F(i, n*n) + (alpha4 if j == n - 1 else 0)

    for i, j in product(range(n), repeat=2):
        angle = a3(i, j) + a4((i+1) % n, j) - a3(i, (j+1) % n) - a4(i, j)
        corner = i == n - 1 and j == n - 1
        check("twisted_cartan_angle", angle + int(corner) == F(1, n*n))


def check_boundary_law(p, rho, m):
    pi = (p, 1-p)

    def transition(i, j, power):
        t = rho**power
        return t*int(i == j) + (1-t)*pi[j]

    c = transition(0, 0, 2*m)
    tilted = transition(0, 0, m)**2/c
    expected = (p + (1-p)*rho**m)**2/(p + (1-p)*rho**(2*m))
    check("tilted_rare_event_identity", tilted == expected)
    for b in range(1, 2*m):
        norm_squared = p*sum(transition(0, j, b)**2/pi[j] for j in range(2))
        check("slice_operator_norm", norm_squared == transition(0, 0, 2*b))
        numerator = transition(0, 0, b)*transition(0, 0, 2*m-b)
        check("two_buffer_bound_squared", numerator*numerator <= norm_squared*transition(0, 0, 4*m-2*b))
    if m*(1-rho) < F(1, 100):
        check("rare_event_concentrates", c >= F(1, 2) and tilted > F(49, 50))


def check_sharp_tv(delta, ratio):
    p = ((1-delta)*ratio/(1+ratio), (1-delta)/(1+ratio), delta, F(0))
    q = ((1-delta)/(1+ratio), (1-delta)*ratio/(1+ratio), F(0), delta)
    tv = sum(abs(x-y) for x, y in zip(p, q))/2
    check("normalization_bound_sharp", tv == delta + (1-delta)*(ratio-1)/(ratio+1))


def main():
    for n in range(2, 10):
        for partial, mismatched in product((False, True), repeat=2):
            check_fibers(n, partial, mismatched)
    for n in range(2, 21):
        check_cartan_obstruction(n)
    for p, rho, m in product((F(1, 10), F(1, 1000), F(1, 10**6)),
                             (F(4, 5), F(999, 1000), F(999999, 10**6)),
                             (1, 3, 15)):
        check_boundary_law(p, rho, m)
    for delta, ratio in product((F(0), F(1, 12), F(1, 3)), (F(2), F(3, 2), F(100))):
        check_sharp_tv(delta, ratio)
    print(json.dumps({"status": "PASS", "assertions": sum(counts.values()), "counts": counts,
                      "scope": "Exact finite quaternion identities, Cartan plaquette angles, two-state bridge, and TV normalization"},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
