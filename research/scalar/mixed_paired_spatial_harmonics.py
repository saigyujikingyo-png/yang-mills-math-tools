"""Certified finite polynomial reduction for the logarithm of each Wilson link conditional."""
import json
import math
from collections import Counter
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy import special

OUT = Path(__file__).with_suffix(".json")


def up(x, places=13):
    with localcontext() as ctx:
        ctx.prec = 90
        ctx.rounding = ROUND_CEILING
        value = Decimal(x.numerator) / Decimal(x.denominator)
        return str(value.quantize(Decimal(10)**-places))


def geometry(side):
    volume = side**3

    def plus(s, d):
        stride = side**d
        return s + stride * (1-side if s//stride % side == side-1 else 1)

    def in_tree(s, d):
        x, y, z = (s // side**i % side for i in range(3))
        if d == 0:
            return x < side-1
        if d == 1:
            return x == 0 and y < side-1
        return x == y == 0 and z < side-1

    edges = [(s, d) for s in range(volume) for d in range(3)]
    tree = [(s, d) for s, d in edges if in_tree(s, d)]
    chords = [(s, d) for s, d in edges if not in_tree(s, d)]
    order = tree + chords
    rank = {e: j for j, e in enumerate(order)}
    completed = Counter()
    for s in range(volume):
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            plaquette = [(s, i), (plus(s, i), j), (plus(s, j), i), (s, j)]
            completed[max(plaquette, key=rank.__getitem__)] += 1
    hist = Counter(completed[e] for e in chords)
    assert len(tree) == volume-1 and len(chords) == 2*volume+1
    assert all(not completed[e] for e in tree)
    assert sum(d*n for d, n in hist.items()) == 3*volume and max(hist) <= 4
    return hist


def certified_degrees(beta, side, total_error):
    counts = geometry(side)
    num = 2*side**3 + 1
    target = total_error / num
    results = {}
    total_bound = Fraction(0)
    for completed in range(5):
        lam = 2*(6-completed)*beta
        # Lower bound exp(lam) by a finite positive sum, fully rational.
        term, exp_lower = Fraction(1), Fraction(1)
        for i in range(1, max(110, math.ceil(2*lam)+60)):
            term *= lam / i
            exp_lower += term
        term = Fraction(1)
        for degree in range(2000):
            term *= lam / (degree+1)
            if degree+2 <= lam:
                continue
            tail = term / (1-lam/(degree+2)) / exp_lower
            if tail < 1 and tail/(1-tail) <= target:
                log_error = tail/(1-tail)
                total_bound += counts[completed]*log_error
                results[completed] = {"edges": counts[completed], "degree": degree,
                                      "harmonic_dimension": (degree+1)*(degree+2)*(2*degree+3)//6,
                                      "log_bias_upper": up(log_error, 17)}
                break
        else:
            raise ArithmeticError("degree search exhausted")
    assert total_bound <= total_error
    return {"site_count": side**3, "chords": num, "completed_faces": results,
            "total_signed_entropy_error_upper": up(total_bound, 13)}


def mixture_check():
    rng = np.random.default_rng(132038411)
    beta = 2.510363
    by_d = []
    for completed in range(5):
        bound = (6-completed)*beta
        b = np.array([.8, 0., .6, 0.])*completed*beta
        h = rng.normal(size=(17, 4))
        h *= (bound*np.linspace(.1, 1., len(h)) / np.linalg.norm(h, axis=1))[:, None]
        directions = rng.normal(size=(400, 4))
        directions /= np.linalg.norm(directions, axis=1)[:, None]
        directions[:2] = np.stack((h[-1], -h[-1])) / np.linalg.norm(h[-1])
        mixing = rng.dirichlet(np.ones(len(h)))
        radii = np.linalg.norm(b + h, axis=1)
        z = 2*special.iv(1, radii)/radii
        marginal_without_tilt = mixing/z @ np.exp(h @ directions.T)
        t = np.linalg.norm(h, axis=1)
        arg = np.maximum(0, t[:, None] + h @ directions.T)
        degree = math.ceil(2*bound) + 4
        power = np.ones_like(arg)
        poly = np.ones_like(arg)
        for j in range(1, degree+1):
            power = power*arg/j
            poly += power
        approx_without_tilt = (mixing/z*np.exp(-t)) @ poly
        ratio = approx_without_tilt/marginal_without_tilt
        limit = special.gammaincc(degree+1, 2*bound)
        assert np.min(ratio) >= limit-1e-13 and np.max(ratio) <= 1+1e-13
        by_d.append({"completed": completed, "degree": degree, "min_ratio": float(np.min(ratio)),
                     "uniform_floor": float(limit)})
    return by_d


if __name__ == "__main__":
    result = {"angular_variable": "SU(2) ~ S^3, degrees n=0..D",
              "rational_total_error_target": "1/1000000",
              "grids": {f"L{l}_beta{b}": certified_degrees(Fraction(b), l, Fraction(1, 10**6))
                        for l, b in [(12, "2.299188"), (24, "2.510363")]},
              "independent_mixture_checks": mixture_check()}
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["grids"], indent=2))
