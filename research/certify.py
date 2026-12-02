"""Rational enclosures for collinear exterior fields on the SU(2) block.

Run python3 certify.py to print the certified table. Uses only the standard
library. Each expectation is integrated against normalized product Haar law.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod


def haar_moment(n):
    if n % 2:
        return Q(0)
    r = n // 2
    return Q(comb(2*r, r), (r + 1) * 4**r)


@lru_cache(maxsize=8)
def mixed_moments(b, degree):
    """Table E[t^l(1+b²+2bt)^k] for a Haar coordinate t."""
    rows = [[haar_moment(l) for l in range(degree + 2)]]
    for _ in range(degree // 2):
        prev = rows[-1]
        rows.append([(1 + b*b)*v + 2*b*w for v, w in zip(prev, prev[1:])])
    return rows


def tail_bound(radius, degree):
    if radius >= degree + 2:
        raise ValueError("Increase the truncation degree for this coupling.")
    return radius**(degree + 1) / factorial(degree + 1) / (1 - radius / (degree + 2))


def ratio_interval(insertion, partition, error):
    # Jensen gives Z>=1 because the Haar mean of the untilted action is zero.
    denominators = (max(Q(1), partition - error), partition + error)
    ratios = [u / v for u in (insertion - error, insertion + error) for v in denominators]
    return max(Q(-1), min(ratios)), min(Q(1), max(ratios))


def enclosure(beta, a, b, degree=112):
    """Outward rational interval for <x·y> with collinear signed a,b."""
    beta, a, b = Q(beta), Q(a), Q(b)
    if beta < 0 or max(abs(a), abs(b)) > 5 or degree < 1:
        raise ValueError("Outside the two-link block domain.")
    radius = beta * (abs(a) + abs(b) + 1)
    error = tail_bound(radius, degree)
    moments = mixed_moments(b, degree)
    coord = [haar_moment(m) for m in range(degree + 2)]
    a_power = [a**l for l in range(degree + 1)]
    partition, insertion = Q(0), Q(0)
    coefficient = Q(1)
    for n in range(degree + 1):
        for k in range(n // 2 + 1):
            l = n - 2*k
            partition += (coefficient * comb(n, 2*k) * a_power[l]
                          * coord[2*k] * moments[k][l])
        for k in range((n + 1) // 2):
            l = n - 2*k - 1
            projected = moments[k][l] + b * moments[k][l + 1]
            insertion += (coefficient * comb(n, 2*k + 1) * a_power[l]
                          * coord[2*k + 2] * projected)
        coefficient *= beta / (n + 1)
    # |S| <= |a|+|b|+1 and |x·y|<=1. Bound the absolute exponential
    # tail by its first term times a geometric-series bound.
    return ratio_interval(insertion, partition, error)


@lru_cache(maxsize=16)
def character_polynomial(t, degree):
    """SU(2) character coefficients of the Taylor polynomial for exp(t Tr(g)/2)."""
    coefficients = [Q(0)] * (degree + 1)
    multiplicities = [1]
    scale = Q(1)
    majorant = Q(1)
    absolute_term = Q(1)
    for power in range(degree + 1):
        for n in range(power % 2, power + 1, 2):
            coefficients[n] += scale * multiplicities[n]
        next_row = [0] * (power + 2)
        for n, value in enumerate(multiplicities):
            next_row[n + 1] += value
            if n:
                next_row[n - 1] += value
        multiplicities = next_row
        scale *= t / (2 * (power + 1))
        if power < degree:
            absolute_term *= abs(t) / (power + 1)
            majorant += absolute_term
    error = tail_bound(abs(t), degree)
    return coefficients, error, majorant + error


def full_plaquette_enclosure(beta, fields, degree=80):
    """Integrate all four links, with exterior fields signed along the identity."""
    beta = Q(beta)
    fields = tuple(map(Q, fields))
    if len(fields) != 4 or beta < 0 or max(map(abs, fields)) > 5 or degree < 1:
        raise ValueError("Expected four signed exterior fields of magnitude <=5.")
    factors = [character_polynomial(beta * v, degree) for v in (Q(1), *fields)]
    central = factors[0][0]
    partition, insertion = Q(0), Q(0)
    for n in range(degree + 1):
        weight = prod(f[0][n] for f in factors[1:]) / (n + 1)**3
        adjacent = (central[n - 1] if n else 0) + (central[n + 1] if n < degree else 0)
        partition += weight * central[n]
        insertion += weight * adjacent / 2
    error = sum(f[1] * prod(other[2] for j, other in enumerate(factors) if j != i)
                for i, f in enumerate(factors))
    return ratio_interval(insertion, partition, error)


def outward_decimals(bounds, digits=10):
    """Decimal strings rounded outwards using integer arithmetic throughout."""
    scale = 10**digits
    lo = (bounds[0] * scale).__floor__()
    hi = (bounds[1] * scale).__ceil__()

    def decimal(value):
        sign = "-" if value < 0 else ""
        whole, part = divmod(abs(value), scale)
        return f"{sign}{whole}.{part:0{digits}d}"

    return decimal(lo), decimal(hi)


def difference(left, right):
    return left[0] - right[1], left[1] - right[0]


if __name__ == "__main__":
    coupling = Q(13, 5)
    fields = (0, -2, 5, 3)
    blocks = {
        "two links": {a: enclosure(coupling, a, 5) for a in fields},
        "four links": {a: full_plaquette_enclosure(coupling, (a, 5, 5, 5)) for a in fields},
    }
    for block, cases in blocks.items():
        print(f"{block}, beta = 13/5")
        for a, interval in cases.items():
            print(f"a = {a:2d}", *outward_decimals(interval))
        for a, other in ((0, -2), (5, 3)):
            print(f"change {a} vs {other}", *outward_decimals(difference(cases[a], cases[other])))
