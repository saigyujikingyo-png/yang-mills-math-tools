"""Recover the half-period Wilson seam ratio by rerooting four archived bridges."""
import csv
import gzip
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import exp, inf, prod
from statistics import fmean

from .half_period_star import DATA


def add_block(left, right):
    n = len(left)
    return [sum(left[i] * right[(g-i) % n] for i in range(n)) for g in range(n)]


def seam_odds(blocks):
    weights = blocks[0]
    for block in blocks[1:]:
        weights = add_block(weights, block)
    return weights[len(weights)//2] / weights[0]


def read_odds():
    published = json.loads((DATA / "results.json").read_text())["strata"]
    result = {}
    for seam in (0, 3):
        chains = []
        for chain in range(8):
            path = DATA / f"seam{seam}_chain{chain}.csv.gz"
            assert sha256(path.read_bytes()).hexdigest() == published[seam]["raw_sha256"][path.name]
            with gzip.open(path, "rt") as stream:
                next(stream)
                rows = list(csv.DictReader(stream))
            assert len(rows) == 12 and [int(row["root"]) for row in rows] == list(range(12))
            pairs = []
            for row in rows:
                blocks = []
                for i in range(4):
                    logs = [float(row[f"w{i}_{g}"]) for g in range(6)]
                    blocks.append([exp(w-max(logs)) for w in logs])
                pairs.append((seam_odds(blocks), seam_odds([[v[0],v[3]] for v in blocks])))
            chains.append(pairs)
        result[seam] = chains
    return result


def finite_check():
    # Unequal joint densities on the extended path space; each block has
    # two possible stars with differing weights for every absolute label.
    blocks = [[[1+(i+2)*(g+1), (g+3)**2+i] for g in range(6)] for i in range(4)]
    for group in ((0,1,2,3,4,5), (0,3)):
        half = len(group)//2
        norm = [0,0]
        direct = [Fraction(0), Fraction(0)]
        switched = [Fraction(0), Fraction(0)]
        c = Fraction(3,2)
        for paths in product((0,1), repeat=4):
            weights = [[block[g][path] for g in group] for path,block in zip(paths,blocks)]
            sectors = [0]*len(group)
            for choice in product(range(len(group)), repeat=4):
                sectors[sum(choice)%len(group)] += prod(v[g] for v,g in zip(weights,choice))
            left, right = sectors[0],sectors[half]
            odds = seam_odds([[Fraction(v) for v in row] for row in weights])
            assert odds == Fraction(right,left)
            norm[0] += left
            norm[1] += right
            direct[0] += left*odds
            direct[1] += right/odds
            switched[0] += left*c*odds/(c+odds)
            switched[1] += right*c/(odds+c)
        assert norm[0] != norm[1] and direct == norm[::-1]
        assert switched[0] == switched[1]


def chain_statistics(chains):
    families = []
    for method in (0,1):
        for c in [2.**k for k in range(-4,5)] + [inf]:
            def means(seam):
                result = []
                for chain in chains[seam]:
                    values = [pair[method] for pair in chain]
                    if c == inf:
                        value = fmean(values) if seam == 0 else 1.
                    elif seam == 0:
                        value = fmean(c*b/(c+b) for b in values)
                    else:
                        value = fmean(c*b/(1+c*b) for b in values)
                    result.append(value)
                return result
            x, y = means(0), means(3)
            families.append((x,y))
            if c == 1.:
                print(("six-label convolution","half-period convolution")[method],
                      "mean directed switch", fmean(x), fmean(y))
    return families


def evidence(families, r):
    return fmean(prod(1-lam*b+lam*a/r for a,b in zip(x,y))
                 for x,y in families for lam in (.5,1.))


def lower_ratio(families):
    low, high = 0.,1.
    assert evidence(families,high) < 20
    for _ in range(65):
        mid = (low+high)/2
        if evidence(families,mid) > 20:
            low = mid
        else:
            high = mid
    return low


if __name__ == "__main__":
    finite_check()
    families = chain_statistics(read_odds())
    lower = lower_ratio(families)
    print("R lower", lower, "odd/even upper", (1-lower)/(1+lower))
