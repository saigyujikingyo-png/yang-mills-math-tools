"""Read the order-two half-period projection from the order-six Wilson star archive."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import gzip
from itertools import product
from math import prod
from pathlib import Path


DATA = Path(__file__).with_name("cyclic_bridge_six_star_data")


def raw_loss(row):
    # For the subgroup {0,3}, |v0-v3|/(v0+v3)=1-2/(exp(|log ratio|)+1).
    retentions = []
    for i in range(4):
        delta = abs(D(row[f"w{i}_0"]) - D(row[f"w{i}_3"]))
        retentions.append(1 - 2/(1 + delta.exp()))
    return 1-prod(retentions)


def replay_archive():
    lower = []
    for seam in (0,3):
        chains = []
        for chain in range(8):
            with gzip.open(DATA/f"seam{seam}_chain{chain}.csv.gz", "rt") as f:
                next(f)
                rows = list(csv.DictReader(f))
            assert len(rows) == 12
            chains.append(sum(map(raw_loss, rows))/12)
        bound = (prod(chains)/40)**(D(1)/8)
        lower.append(bound)
        print("net shift", seam, "mean", float(sum(chains)/8), "lower", float(bound))
    loss = min(lower[0],sum(lower)/2)
    print("joint lower for loss", loss, "upper odd/even ratio", 1-loss)
    return loss


def finite_check():
    # Each edge has two hidden paths with unequal densities in each of six
    # cyclic positions. The common path proposal can be far from the posterior.
    kernel = [(13,1),(2,8),(4,3),(1,5),(6,2),(3,9)]
    for offset in range(3):
        a,b = (kernel[i] for i in (offset, offset+3))
        s = sum(a)+sum(b)
        fourier = F(abs(sum(a)-sum(b)),s)
        exact_star = F(sum(abs(i-j) for i,j in zip(a,b)),s)
        assert fourier <= exact_star
        # Root-aligned records look different under the two realized labels.
        seen = sum(F(kernel[g][path],s) *
                   F(abs(kernel[g][path]-kernel[(g+3)%6][path]),
                     kernel[g][path]+kernel[(g+3)%6][path])
                   for g,path in product((offset,offset+3),range(2)))
        assert seen == exact_star


if __name__ == "__main__":
    finite_check()
    with localcontext() as ctx:
        ctx.prec = 65
        replay_archive()
