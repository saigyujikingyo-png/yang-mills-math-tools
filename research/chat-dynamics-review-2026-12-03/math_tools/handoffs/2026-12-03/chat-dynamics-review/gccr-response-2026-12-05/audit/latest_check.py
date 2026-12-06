#!/usr/bin/env python3
"""Pinned weighted-column replay and independent finite interface checks."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from shutil import which
import subprocess


COUNTS = Counter()
PACKET = Path(__file__).resolve().parent.parent / "inputs" / "weighted-column"


def check(condition, name):
    assert condition, name
    COUNTS[name] += 1


def eye(size):
    return tuple(tuple(Q(i == j) for j in range(size)) for i in range(size))


def diag(*entries):
    return tuple(tuple(Q(a if i == j else 0) for j in range(len(entries)))
                 for i, a in enumerate(entries))


def transpose(a):
    return tuple(zip(*a))


def mult(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, column))
                       for column in transpose(b)) for row in a)


def add(a, b, coefficient=1):
    return tuple(tuple(x+coefficient*y for x, y in zip(row, other))
                 for row, other in zip(a, b))


def scale(a, number):
    return tuple(tuple(number*x for x in row) for row in a)


def is_psd(a):
    if a != transpose(a):
        return False
    rows = [list(row) for row in a]
    for i, row in enumerate(rows):
        pivot = row[i]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(row[j] for j in range(i+1, len(rows))):
                return False
            continue
        for j, k in product(range(i+1, len(rows)), repeat=2):
            rows[j][k] -= rows[j][i]*row[k]/pivot
    return True


def replay():
    node = os.environ.get("CODEX_PRIMARY_RUNTIME_NODE") or which("node")
    assert node, "Node required for weighted-column replay"
    output = subprocess.check_output([node, str(PACKET / "check.mjs")])
    archived = (PACKET / "CHECKS.json").read_bytes()
    result = json.loads(output)
    assert json.loads(archived) == result
    assert output == archived
    assert result["total"] == 15046
    return {
        "commit": "51ed5183cc2acc7f291f85063a5f40b7b5586a50",
        "node": subprocess.check_output([node, "--version"], text=True).strip(),
        "assertions": result["total"],
        "byte_identical": True,
        "structurally_identical": True,
        "output_sha256": sha256(output).hexdigest(),
    }


def randomized_contact_checks():
    physical = Q(1, 2)
    report = Q(1, 2)
    endpoints = (-1, 1)

    def joint(t, x, y, b, next_label):
        return (Q(1, 2) * (1+x*y*physical**t)/2
                * (1+x*b*report)/2 * (1+y*next_label*report)/2)

    def raw_contact(lag):
        return sum(b*next_label*joint(lag, x, y, b, next_label)
                   for x, y, b, next_label in product(endpoints, repeat=4))

    gram = raw_contact(0)
    check(gram == report**2 and gram != 1, "independent zero-lag label Gram")
    # The same-window diagonal has E[B²]=1 in this actual binary experiment.
    same_window = sum(Q(1, 2)*(1+x*b*report)/2*b*b
                      for x, b in product(endpoints, repeat=2))
    check(same_window == 1 and same_window != gram, "same-window diagonal differs")
    for lag in range(7):
        check(raw_contact(lag) == gram*physical**lag, "randomized endpoint contact")
        check(raw_contact(lag)/gram == physical**lag, "contact whitening on support")


def hybrid_checks():
    # Abstract exact positive contraction. The high and good omitted inputs are
    # orthogonal, but their images under transfer have a positive cross term.
    t = ((Q(1, 4), Q(1, 20), Q(1, 20), Q(0)),
         (Q(1, 20), Q(4, 5), Q(1, 10), Q(0)),
         (Q(1, 20), Q(1, 10), Q(1, 4), Q(1, 20)),
         (Q(0), Q(0), Q(1, 20), Q(1, 3)))
    q = ((Q(1, 2), Q(1, 2), Q(0), Q(0)),
         (Q(0), Q(0), Q(1, 4), Q(0)))
    c, tau = Q(16, 3), Q(1, 8)
    i = eye(4)
    loss = add(i, t, -1)
    source_gram = mult(transpose(q), q)
    check(is_psd(t) and is_psd(loss), "same positive transfer for both omitted blocks")
    check(is_psd(add(scale(loss, c), add(i, source_gram, -1), -1)),
          "physical loss observation input")
    ob = diag(1, 0, 0, 0)
    eb = add(i, ob, -1)
    check(mult(ob, source_gram) != mult(source_gram, ob),
          "bad omitted projection does not commute with source Gram")
    raw_above_threshold = ((Q(1, 2), Q(1, 2), Q(0), Q(0)),
                           (Q(1, 2), Q(1, 2), Q(0), Q(0)),
                           (Q(0), Q(0), Q(0), Q(0)),
                           (Q(0), Q(0), Q(0), Q(0)))
    raw_omitted = add(i, raw_above_threshold, -1)
    tsq = mult(t, t)
    retained_gram = mult(eb, mult(source_gram, eb))
    check(retained_gram == diag(0, Q(1, 4), Q(1, 16), 0),
          "flattened exact near-null spectrum")
    theta_squared = 1-(1-tau)/c
    check(is_psd(add(scale(raw_omitted, theta_squared),
                     mult(raw_omitted, mult(tsq, raw_omitted)), -1)),
          "moderate spectral cutoff controls fast omitted norm")

    # Keep eigenmode e2 and the separately added bad-mean direction e4.
    retained = add(diag(0, 1, 0, 0), diag(0, 0, 0, 1))
    unthresholded = add(diag(0, 1, 1, 0), diag(0, 0, 0, 1))
    check(add(i, unthresholded, -1) == ob,
          "unthresholded hybrid keeps bad mean and conditional image")
    omitted = add(i, retained, -1)
    other = add(omitted, ob, -1)
    check(mult(ob, other) == diag(0, 0, 0, 0), "orthogonal omitted input pieces")
    check(is_psd(add(scale(other, tau), mult(other, mult(source_gram, other)), -1)),
          "good residual has bounded source Gram after compression")
    check(is_psd(add(scale(other, theta_squared), mult(other, mult(tsq, other)), -1)),
          "good thresholded fast bound")
    kappa_squared = tsq[0][0]
    check(kappa_squared == Q(27, 400), "exact high-field fast price")
    check(tsq[0][2] != 0, "nonorthogonal omitted transfer images")
    projected_square = mult(omitted, mult(tsq, omitted))
    individual = max(tsq[0][0], tsq[2][2])
    check(not is_psd(add(scale(omitted, individual), projected_square, -1)),
          "maximum of individual prices loses cross term")
    combined = kappa_squared+theta_squared
    check(is_psd(add(scale(omitted, combined), projected_square, -1)),
          "hybrid cross term paid by square-root combined price")
    zeta = Q(99, 100)
    check(combined < zeta**2, "positive pivot at chosen exact target")


def mesh_diagnostics():
    with localcontext() as ctx:
        ctx.prec = 60
        result = []
        for beta_literal, expected in (("2.299188", 112), ("8", 15398458)):
            beta = Decimal(beta_literal)
            e = (2*beta).exp()
            theta = (e-1)/(e+1)
            radius = 1 + int((-(4*beta).ln()/theta.ln()).to_integral_value(
                rounding=ROUND_CEILING))
            assert radius == expected
            assert 4*beta*theta**(radius-1) <= 1 < 4*beta*theta**(radius-2)
            result.append({"beta": beta_literal, "R": radius, "s": 409*radius,
                           "T": 421*radius-1})
        return result


def main():
    original = replay()
    randomized_contact_checks()
    hybrid_checks()
    print(json.dumps({
        "pinned_replay": original,
        "independent_exact_checks": sum(COUNTS.values()),
        "checks": dict(COUNTS),
        "decimal_window_diagnostics": mesh_diagnostics(),
        "scope": "Exact rational finite interface controls and separate 60-digit decimal scale diagnostics. No simulation, joint Wilson matrix enclosure, or continuous proof automation.",
    }, indent=2))


if __name__ == "__main__":
    main()
