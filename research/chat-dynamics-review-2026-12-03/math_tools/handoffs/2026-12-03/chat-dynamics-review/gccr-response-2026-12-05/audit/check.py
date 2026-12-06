#!/usr/bin/env python3
"""Replay the pinned GCCR suite and exercise the new finite algebra exactly."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
from random import Random
from shutil import which
import subprocess


COUNTS = Counter()
HERE = Path(__file__).resolve().parent
PINNED = HERE.parent / "inputs" / "gccr"


def check(condition, name):
    assert condition, name
    COUNTS[name] += 1


def matrix(rows, columns, value=0):
    return tuple(tuple(Q(value) for _ in range(columns)) for _ in range(rows))


def identity(size):
    return tuple(tuple(Q(i == j) for j in range(size)) for i in range(size))


def scale(a, number):
    return tuple(tuple(number*x for x in row) for row in a)


def add(a, b, weight=1):
    return tuple(tuple(x+weight*y for x, y in zip(row, other))
                 for row, other in zip(a, b))


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, column))
                       for column in transpose(b)) for row in a)


def block(a, rows, columns):
    return tuple(tuple(a[i][j] for j in columns) for i in rows)


def inverse(a):
    rows = [list(row+unit) for row, unit in zip(a, identity(len(a)))]
    for i in range(len(rows)):
        j = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[j], rows[i] = rows[i], rows[j]
        pivot = rows[i][i]
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(len(rows)):
            if j != i:
                factor = rows[j][i]
                rows[j] = [x-factor*y for x, y in zip(rows[j], rows[i])]
    return tuple(tuple(row[len(a):]) for row in rows)


def is_psd(a):
    if a != transpose(a):
        return False
    rows = [list(row) for row in a]
    for i in range(len(rows)):
        pivot = rows[i][i]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(rows[i][j] for j in range(i+1, len(rows))):
                return False
            continue
        for j, k in product(range(i+1, len(rows)), repeat=2):
            rows[j][k] -= rows[j][i]*rows[i][k]/pivot
    return True


def sum_blocks(terms, rows, columns):
    result = matrix(rows, columns)
    for term in terms:
        result = add(result, term)
    return result


def abs_sum(a):
    return sum(abs(x) for row in a for x in row)


def powers(a, degree):
    result = [identity(len(a))]
    for _ in range(degree):
        result.append(multiply(result[-1], a))
    return result


def sandwich(a, b):
    return multiply(transpose(a), multiply(b, a))


def chebyshev_matrix(matrix_x, degree):
    previous, current = identity(len(matrix_x)), matrix_x
    for _ in range(1, degree):
        previous, current = current, add(scale(multiply(matrix_x, current), 2), previous, -1)
    return current


def replay():
    node = os.environ.get("CODEX_PRIMARY_RUNTIME_NODE") or which("node")
    assert node, "Node required for the pinned replay"
    actual = subprocess.check_output([node, str(PINNED / "check.mjs")])
    frozen = (PINNED / "CHECKS.json").read_bytes()
    assert json.loads(frozen) == json.loads(actual)
    assert actual == frozen
    summary = json.loads(actual)
    assert summary["total"] == 1648
    assert summary["schur_decisions"] == {"positive": 17, "negative": 7}
    return {
        "commit": "59fbc6175f796068b8698b4bf366f91171bc10e8",
        "node": subprocess.check_output([node, "--version"], text=True).strip(),
        "byte_identical": True,
        "structurally_identical": True,
        "output_sha256": sha256(actual).hexdigest(),
        "total": summary["total"],
        "schur_decisions": summary["schur_decisions"],
    }


def total_variation(row, other):
    return sum(abs(x-y) for x, y in zip(row, other))/2


def tv_checks():
    rng = Random(6615)
    for _ in range(20):
        factor = tuple(tuple(Q(rng.randrange(1, 7)) for _ in range(3))
                       for _ in range(5))
        joint = multiply(factor, transpose(factor))
        forward = tuple(tuple(x/sum(row) for x in row) for row in joint)
        for indices in ((0, 1), (2, 3, 4)):
            cross = max(joint[x][y]*joint[u][v]/(joint[x][v]*joint[u][y])
                        for x, u in product(indices, repeat=2)
                        for y, v in product(range(5), repeat=2))
            theta = next(t for t in (Q(1, 8), Q(1, 4), Q(1, 2), Q(3, 4), Q(15, 16))
                         if cross <= ((1+t)/(1-t))**2)
            reverse = tuple(tuple(joint[x][y]/sum(joint[u][y] for u in indices)
                                  for x in indices) for y in range(5))
            for i, j in combinations(indices, 2):
                check(total_variation(forward[i], forward[j]) <= theta,
                      "direct forward conditional row TV")
            for i, j in combinations(range(5), 2):
                check(total_variation(reverse[i], reverse[j]) <= theta,
                      "direct reverse conditional row TV")


def contact_gram(contacts, degree):
    return {(i, j): add(contacts[i+j], multiply(contacts[i], contacts[j]), -1)
            for i, j in product(range(1, degree+1), repeat=2)}


def energy_gram(contacts, gram, zeta, degree):
    return {(i, j): add(
        add(scale(gram[i, j], zeta), gram[i, j+1], -1),
        multiply(gram[i, 1], contacts[j]),
    ) for i, j in product(range(1, degree+1), repeat=2)}


def variational_value(gram, energy, coefficients):
    degree = len(coefficients)-1
    first = sum_blocks(
        (multiply(gram[1, i], coefficients[i]) for i in range(1, degree+1)), 2, 2)
    cost = gram_value(energy, coefficients)
    return add(add(first, transpose(first)), cost, -1)


def gram_value(gram, coefficients):
    degree = len(coefficients)-1
    return sum_blocks(
        (multiply(transpose(coefficients[i]), multiply(gram[i, j], coefficients[j]))
         for i, j in product(range(1, degree+1), repeat=2)), 2, 2)


def residual_coefficients(contacts, coefficients, zeta):
    degree = len(coefficients)-1
    result = [matrix(2, 2) for _ in range(degree+2)]
    result[1] = identity(2)
    for i in range(1, degree+1):
        result[i+1] = add(result[i+1], coefficients[i])
        result[i] = add(result[i], coefficients[i], -zeta)
        result[1] = add(result[1], multiply(contacts[i], coefficients[i]), -1)
    return result


def actual_trial(basis, coefficients):
    return sum_blocks((multiply(basis[i], coefficients[i])
                       for i in range(1, len(coefficients))), 3, 2)


def contact_checks():
    rng = Random(67068)
    theta, zeta, eps, young = Q(1, 2), Q(7, 8), Q(1, 1000), Q(1, 3)
    retained, omitted = range(2), range(2, 5)
    noncommuting = 0
    for _ in range(20):
        raw = tuple(tuple(Q(rng.randrange(-5, 6)) for _ in range(5))
                    for _ in range(4))
        p = scale(multiply(transpose(raw), raw), theta/sum(x*x for row in raw for x in row))
        a, f = block(p, omitted, omitted), block(p, omitted, retained)
        full_powers = powers(p, 10)
        k = [block(power, retained, retained) for power in full_powers]
        basis = [block(power, omitted, retained) for power in full_powers]
        d = add(scale(identity(3), zeta), a, -1)
        d_inv = inverse(d)
        full = sandwich(f, d_inv)
        b2 = multiply(transpose(f), f)

        square = multiply(a, a)
        coupled = add(square, multiply(f, transpose(f)))
        check(is_psd(add(scale(identity(3), theta**2), coupled, -1)),
              "fast norm couples omitted block and cross block")
        derivative = sandwich(f, multiply(d_inv, d_inv))
        cap = theta**2/(zeta**2-theta**2)
        check(is_psd(add(scale(identity(2), cap), derivative, -1)),
              "coupled target-derivative bound")
        a_powers = powers(a, 7)
        for n in range(1, 8):
            tail = sandwich(f, multiply(scale(a_powers[n], zeta**(-n)), d_inv))
            cap = (theta/zeta)**n*min(2*theta, 2*theta**2/((zeta-theta)*(n+1)))
            check(is_psd(tail) and is_psd(add(scale(identity(2), cap), tail, -1)),
                  "coupled Neumann tail upper")

        g = contact_gram(k, 5)
        h = energy_gram(k, g, zeta, 4)
        for i, j in product(range(1, 5), repeat=2):
            check(g[i, j] == multiply(transpose(basis[i]), basis[j]),
                  "ordered exact contact Gram")
            check(h[i, j] == multiply(transpose(basis[i]), multiply(d, basis[j])),
                  "ordered energy Gram")
            noncommuting += int(multiply(k[i], k[j]) != multiply(k[j], k[i]))
        for m in range(1, 5):
            l = [matrix(2, 2)]
            l.extend(tuple(tuple(Q(rng.randrange(-4, 5), 7) for _ in range(2))
                           for _ in range(2)) for _ in range(m))
            v = actual_trial(basis, l)
            b = variational_value(g, h, l)
            r = add(f, multiply(d, v), -1)
            check(b == add(add(multiply(transpose(f), v), multiply(transpose(v), f)),
                           sandwich(v, d), -1), "variational correction from contacts")
            check(gram_value(g, residual_coefficients(k, l, zeta)) ==
                  multiply(transpose(r), r), "residual Gram from direct contacts")
            error = add(full, b, -1)
            check(error == sandwich(r, d_inv), "exact positive residual identity")
            check(is_psd(add(scale(multiply(transpose(r), r), 1/(zeta-theta)), error, -1)),
                  "coercive residual upper")

            khat = [k[0]]
            for j in range(1, len(k)):
                disturbance = ((Q(0), (-1)**j*eps), ((-1)**j*eps, Q(0)))
                khat.append(add(k[j], disturbance))
            ghat = contact_gram(khat, 5)
            hhat = energy_gram(khat, ghat, zeta, 4)
            bhat = variational_value(ghat, hhat, l)
            rhat = residual_coefficients(khat, l, zeta)
            rg_measured = gram_value(ghat, rhat)
            gerr = 3*eps+eps**2
            herr = (zeta+2+eps)*gerr+eps
            ell = sum(abs_sum(mat) for mat in l)
            qr = sum(abs_sum(mat) for mat in rhat)
            b_error = 2*gerr*ell+herr*ell**2
            residual_upper = add(
                scale(add(rg_measured, scale(identity(2), gerr*qr**2)), 1+young),
                scale(identity(2), (1+1/young)*theta**2*eps**2*ell**2))
            check(is_psd(add(residual_upper, multiply(transpose(r), r), -1)),
                  "measured residual PSD upper")
            error_upper = add(scale(residual_upper, 1/(zeta-theta)),
                              scale(identity(2), eps+b_error))
            noisy_s = add(add(scale(identity(2), zeta), khat[1], -1), bhat, -1)
            true_s = add(add(scale(identity(2), zeta), k[1], -1), full, -1)
            check(is_psd(add(true_s, add(noisy_s, error_upper, -1), -1)),
                  "measured Schur lower enclosure")

            shift = add(scale(a, 2/theta), identity(3), -1)
            den = chebyshev_matrix(((2*zeta/theta-1,),), m)[0][0]
            residual_op = scale(chebyshev_matrix(shift, m), 1/den)
            cheb_residual = multiply(residual_op, f)
            cheb_error = sandwich(cheb_residual, d_inv)
            cheb_upper = scale(b2, 1/((zeta-theta)*den**2))
            check(is_psd(add(cheb_upper, cheb_error, -1)),
                  "Chebyshev polynomial correction upper")
    check(noncommuting > 0, "noncommuting retained contacts exercised")


def main():
    original = replay()
    tv_checks()
    contact_checks()
    print(json.dumps({
        "original_replay": original,
        "independent_exact_checks": sum(COUNTS.values()),
        "checks": dict(COUNTS),
        "scope": "Rational discrete law and positive matrix controls. No Wilson sampling, collective spectral measurement, or continuous proof automation.",
    }, indent=2))


if __name__ == "__main__":
    main()
