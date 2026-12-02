"""Exact exterior shear rows on the full twelve-slice circle at z=(2,2,2)."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import ceil, floor
from pathlib import Path

from .shear_displaced_cert import AXES, PERIODS, SITES, ZERO, covariance_floor, offset, source_separations
from .wilson_shear_force_range import face_edges


Z = (2, 2, 2)
TARGET = {(0, ZERO): 1, (6, Z): -1}
CROSSED = {(5, ZERO): 1, (1, Z): -1}
EVEN = {(5, ZERO): F(1, 2), (7, ZERO): F(1, 2), (1, Z): F(-1, 2), (11, Z): F(-1, 2)}
OPPOSITE = {(6, ZERO): 1, (0, Z): -1}


def pairing(left, right):
    """Canonical coefficients of C_t(w) using translations and time reflection."""
    result = Counter()
    for (t, w), a in left.items():
        for (u, v), b in right.items():
            lag = (t-u) % 12
            displacement = min(offset(w, v, -1), offset(v, w, -1))
            result[min(lag, 12-lag), displacement] += a*b
    return {key: value for key, value in result.items() if value}


def exterior_and_projection():
    sep = source_separations(range(12))
    assert (sep[6, Z]-2)//2 == 3
    outside = {(t, w) for t, w in product(range(12), SITES)
               if min(sep[t, w], sep[(t-6) % 12, offset(w, Z, -1)]) > 3}
    assert all(sep[t, w] == sep[(t-6) % 12, offset(w, Z, -1)] == 4
               for t, w in EVEN)
    images = set()
    for t, w in outside:
        projected = Counter()
        for reverse_t, reverse_x, translate in product((0, 1), repeat=3):
            u = ((-t if reverse_t else t) + 6*translate) % 12
            v = tuple(((-x if reverse_x else x)+2*translate) % 4 for x in w)
            assert (u, v) in outside
            projected[u, v] += F((-1)**translate, 8)
        projected = {k: v for k, v in projected.items() if v}
        if projected:
            first = projected[min(projected)]
            images.add(tuple(sorted((k, v/first) for k, v in projected.items())))
    canonical = lambda word: tuple(sorted((k, v/F(word[min(word)])) for k, v in word.items()))
    assert len(outside) == 10 and images == {canonical(EVEN), canonical(OPPOSITE)}
    for t, w in sorted(outside):
        if t in (3, 9):
            for word in (TARGET, CROSSED, EVEN, OPPOSITE):
                assert not pairing({(t, w): 1}, word)
    return outside


def private_links(sites):
    """Certify that all temporal tips vary independently in the chosen shears."""
    tips = {((t, *offset(w, axis)), 0) for t, w in sites for axis in AXES}
    assert len(tips) == 3*len(sites)
    hits = Counter()
    for site in product(*(range(n) for n in PERIODS)):
        for i, j in combinations(range(4), 2):
            found = tips & face_edges(site, i, j, 1, PERIODS)
            assert len(found) <= 1
            if found and i == 0 and (site[0], site[1:]) in sites:
                hits[next(iter(found))] += 1
    assert set(hits) == tips and set(hits.values()) == {1}
    return len(tips)


def row(lam, mu):
    word = dict((k, lam*v) for k, v in EVEN.items())
    word.update((k, mu*v) for k, v in OPPOSITE.items())
    coeff = Counter(pairing(TARGET, word))
    for key, value in pairing(word, word).items():
        coeff[key] -= value/ F(2)
    return {key: value for key, value in sorted(coeff.items()) if value}


def working_box_upper(path):
    entries = json.loads(path.read_text(), parse_float=F)["holdout_entries"]
    def bounds(name):
        lo, hi = entries[name]["working"]
        grid = 10**12
        return F(floor(lo*grid), grid), F(ceil(hi*grid), grid)
    a, d = bounds("G11")[0], bounds("G22")[0]
    if a <= 0 or d <= 0:
        raise ValueError("positive lower endpoints are required")
    candidates = []
    for x, y, c in product(bounds("g1"), bounds("g2"), bounds("G12")):
        det = a*d-c*c
        if det <= 0:
            raise ValueError("the rectangular Gram enclosure reaches singularity")
        candidates.append((d*x*x-2*c*x*y+a*y*y)/(2*det))
    return max(candidates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rulers", nargs=2, type=F, metavar=("LAMBDA", "MU"))
    parser.add_argument("--working-box", type=Path, help="joint crossed-circle results JSON")
    args = parser.parse_args()
    exterior = exterior_and_projection()
    assert pairing(TARGET, EVEN) == {(5, ZERO): 2, (1, Z): -2}
    assert pairing(TARGET, OPPOSITE) == {(6, ZERO): 2, (0, Z): -2}
    assert pairing(EVEN, EVEN) == {(0, ZERO): 1, (4, Z): -1, (2, ZERO): 1, (6, Z): -1}
    assert pairing(EVEN, OPPOSITE) == {(1, ZERO): 2, (5, Z): -2}
    assert pairing(OPPOSITE, OPPOSITE) == {(0, ZERO): 2, (6, Z): -2}
    assert private_links(set(EVEN)) == 12
    assert private_links(set(EVEN) | set(OPPOSITE)) == 18
    tau = covariance_floor()
    print("legal single insertions", len(exterior), "projected dimension", 2)
    print("strict Wilson gain over one half, per lambda squared >", tau/3)
    print("Gram lower bound in the metric diag(1,2) >", 2*tau/3)
    if args.rulers:
        for (t, w), value in row(*args.rulers).items():
            print(t, *w, value)
    if args.working_box:
        upper = working_box_upper(args.working_box)
        print("eight-corner working upper (outward rounded)", F(ceil(upper*10**12), 10**12))


if __name__ == "__main__":
    main()
