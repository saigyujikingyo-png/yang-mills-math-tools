"""Volume-independent bounds for polynomial Wilson scores and rational checks."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import prod


def factor(degree, beta_s, beta_t, colors):
    if degree < 1 or min(beta_s, beta_t) < 0 or colors < 1:
        raise ValueError("use positive degree and color count, nonnegative couplings")
    field = 4 * beta_s + 2 * beta_t
    return colors * (degree * (degree + 2) + (2 * degree + 1) * field)


def words(coefficients, beta_s, beta_t):
    """Every common-direction edge, even and odd transverse colors, p*T_j(z)."""
    degree = max((i + 1 for i, c in enumerate(coefficients) if c), default=0)
    if not degree:
        raise ValueError("the zero test has zero response")
    bound = factor(degree, beta_s, beta_t, 2)
    gradient = 16 * sum((1 + i*i)*abs(c) for i, c in enumerate(coefficients))**2
    return {"degree": degree, "cost_per_gradient": str(bound),
            "gradient_ceiling": str(gradient), "cost_ceiling": str(bound * gradient)}


def neighbor(degree, beta_s, beta_t, colors):
    """A deterministic, response-preserving cost reduction for half-width >= 2."""
    central = factor(degree, beta_s, beta_t, colors)
    adjacent = factor(1, beta_s, beta_t, colors)
    paid = 6 * beta_t**2 / ((4 + 4*beta_s + 2*beta_t) * adjacent)
    fraction = paid / central
    assert 0 <= fraction < 1
    return {"adjacent_multiplier": str(Q(1)/adjacent), "absolute_per_gradient": str(paid),
            "relative_cost_drop": str(fraction), "relative_floor_decimal": float(fraction)}


@lru_cache(maxsize=None)
def moments(ell, field, count):
    """Unnormalized tilted Haar moments in an angular sector, known to +/- err."""
    order = 144
    scale = 10**48
    powers = [Q(1)]
    for j in range(1, order + 2):
        powers.append(powers[-1] * field / j)
    ratio = field / (order + 2)
    if ratio >= 1:
        raise ValueError("increase the Taylor order")
    tail = powers[-1] / (1 - ratio)
    assert tail < Q(1, scale)
    haar = [Q(1)]
    for j in range(0, order + count, 2):
        haar.append(haar[-1] * Q(j+1, j+2*ell+4))
    # Symmetry kills odd monomials. Round downward before any matrix calculation.
    result = []
    for j in range(count):
        value = sum(powers[i] * haar[(i+j)//2] for i in range(j % 2, order+1, 2))
        result.append(Q(value * scale // 1, scale))
    return tuple(result), Q(2, scale)


def apply(ell, field, k):
    """Coefficients of L applied to t^k times the solid harmonic of degree ell."""
    n = ell+k
    terms = {k-2: -k*(k-1), k-1: -field*k, k: n*(n+2), k+1: field*n}
    return {j: c for j, c in terms.items() if c}


def inner(p, q, m):
    return sum((a*b*m[i+j] for i, a in p.items() for j, b in q.items()), Q(0))


def norm1(p):
    return sum(map(abs, p.values()))


def positive(matrix, error):
    """An entrywise perturbation below error costs at most n*error in operator norm."""
    n = len(matrix)
    for i in range(n):
        matrix[i][i] -= n*error
    for k in range(n):
        pivot = matrix[k][k]
        assert pivot > 0
        for i in range(k+1, n):
            ratio = matrix[i][k] / pivot
            for j in range(k+1, n):
                matrix[i][j] -= ratio * matrix[k][j]


def sector(degree, ell, field):
    n = degree-ell+1
    m, err = moments(ell, field, 2*degree+3)
    basis = [{k: Q(1)} for k in range(n)]
    images = [apply(ell, field, k) for k in range(n)]
    upper = degree * (degree+2 + 2*field)
    score_bound = upper + field
    radius = max(map(norm1, images))
    first, second = [], []
    for p, lp in zip(basis, images):
        row, score = [], []
        for q, lq in zip(basis, images):
            energy = (inner(p, lq, m) + inner(lp, q, m))/2
            row.append(upper*inner(p, q, m) - energy)
            score.append(score_bound*energy - inner(lp, lq, m))
        first.append(row)
        second.append(score)
    positive(first, err*(upper+radius))
    # The constant is an exact null vector for the second quadratic form.
    start = int(ell == 0)
    positive([row[start:] for row in second[start:]], err*radius*(score_bound+radius))


def mixed(degree, fields):
    """Two independent links, distinct potentials, both allowed to use both links."""
    tables = [moments(0, h, 2*degree+3) for h in fields]
    indices = [(slot, i, j) for slot in range(2) for i in range(degree+1)
               for j in range(degree+1-i) if (i, j)[slot]]
    count = len(indices)
    ps, ls = [], []
    for slot, i, j in indices:
        p = [{i: Q(1)}, {j: Q(1)}]
        image = p.copy()
        image[slot] = apply(0, fields[slot], (i, j)[slot])
        ps.append(p)
        ls.append(image)
    def gram(p, q):
        return prod(inner(a, b, data[0]) for a, b, data in zip(p, q, tables))
    bound = degree*(degree+2) + (2*degree+1)*max(fields)
    radius = max(prod(map(norm1, p)) for p in ls)
    matrix = []
    for a in range(count):
        row = []
        for b in range(count):
            value = -gram(ls[a], ls[b])
            if indices[a][0] == indices[b][0]:
                value += bound*(gram(ps[a], ls[b])+gram(ls[a], ps[b]))/2
            row.append(value)
        matrix.append(row)
    err = max(data[1] for data in tables)
    sizes = [max(map(abs, m))+err for m, _ in tables]
    positive(matrix, err*sum(sizes)*radius*(bound+radius))
    return count


def controls():
    fields = (Q(1), Q(4), 6*Q("2.299188"), 6*Q("2.510363"), Q(16))
    checks = 0
    for h in fields:
        for degree in range(1, 6):
            for ell in range(degree+1):
                sector(degree, ell, h)
                checks += 2
    dimensions = [mixed(d, pair) for d in (2, 3, 4)
                  for pair in ((Q(1), Q(4)), fields[2:4])]
    common, drops = {}, {}
    for beta in ("2.299188", "2.510363"):
        b = Q(beta)
        assert factor(3, b, b, 2) == 30 + 84*b
        common[beta] = {str(d): str(factor(d, b, b, 2)) for d in (1, 2, 3, 4)}
        drops[beta] = neighbor(3, b, b, 2)
    return {"one_link_matrix_checks": checks, "two_link_dimensions": dimensions,
            "one_link_fields": list(map(str, fields)), "two_color_factors": common,
            "degree_three_adjacent": drops,
            "unit_field_example": words([Q(1), Q(-1, 3), Q(1, 8)], Q(1), Q(1))}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="mode", required=True)
    commands.add_parser("controls")
    for name in ("factor", "neighbor", "words"):
        cmd = commands.add_parser(name)
        cmd.add_argument("beta_s", type=Q)
        cmd.add_argument("beta_t", type=Q)
        if name in ("factor", "neighbor"):
            cmd.add_argument("degree", type=int)
            cmd.add_argument("colors", type=int)
        else:
            cmd.add_argument("coefficients", type=Q, nargs="+")
    args = cli.parse_args()
    if args.mode == "controls":
        ans = controls()
    elif args.mode == "factor":
        ans = {"cost_per_gradient": str(factor(args.degree, args.beta_s, args.beta_t, args.colors))}
    elif args.mode == "neighbor":
        ans = neighbor(args.degree, args.beta_s, args.beta_t, args.colors)
    else:
        ans = words(args.coefficients, args.beta_s, args.beta_t)
    print(json.dumps(ans, indent=2))
