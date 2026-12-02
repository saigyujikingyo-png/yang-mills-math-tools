"""Read raw log-work fields independently and check the C3 orbit product on a finite transfer."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import gzip
import hashlib
from itertools import product
import json
from math import prod
from pathlib import Path


DATA = Path(__file__).with_name("cyclic_bridge_barker_data")


def character_check():
    # Clear the radical in 1-6B/5 >= |Fourier(p)| on a rational simplex grid.
    for n in range(1, 33):
        for i in range(n+1):
            for j in range(n-i+1):
                p = [F(i,n), F(j,n), F(n-i-j,n)]
                pairs = list(zip(p, p[1:]+p[:1]))
                s = sum(a*b for a,b in pairs)
                barker = sum(a*b/(a+b) for a,b in pairs if a+b)
                assert 1-F(6,5)*barker >= 0
                assert 1-3*s <= (1-F(6,5)*barker)**2
                assert barker*(s-prod(p)) == s*s+prod(p)
    # Z3 translations on a pair of orbits. The transfer is symmetric and
    # strictly diagonally dominant. Every entry of the full transfer is positive.
    kernel = {(0,0):(17,2,2), (1,1):(20,4,4), (0,1):(3,1,2), (1,0):(3,2,1)}
    z = [0]*3
    lifted = [F(0)]*3
    quotient = 0
    weighted = F(0)
    for labels in product((0,1), repeat=4):
        rows = [kernel[labels[i],labels[(i+1)%4]] for i in range(4)]
        quotient += prod(sum(row) for row in rows)
        lost = []
        for row in rows:
            b = sum(F(row[i]*row[(i+1)%3], row[i]+row[(i+1)%3]) for i in range(3))/sum(row)
            lost.append(1-b)
        weighted += prod(sum(row) for row in rows)*prod(lost)
        for steps in product(range(3), repeat=4):
            seam = sum(steps)%3
            mass = prod(row[h] for row,h in zip(rows,steps))
            z[seam] += mass
            retentions = []
            for row, h in zip(rows,steps):
                retentions.append(sum(F(row[h],row[h]+row[g]) for g in range(3) if g!=h)/2)
            lifted[seam] += mass*prod(retentions)
    assert sum(z) == quotient and z[1] == z[2]
    assert sum(lifted) == weighted and lifted[1] == lifted[2]
    print("finite C3 circle mixed-seam product", float(weighted/quotient))


def raw_check():
    archive = json.loads((DATA/"results.json").read_text(), parse_float=D)
    largest = D(0)
    for report in archive:
        side = report["side"]
        lowers = []
        for seam, part in enumerate(report["strata"]):
            means = []
            for chain in range(12):
                file = DATA/f"l{side}_seam{seam}_chain{chain}.csv.gz"
                assert hashlib.sha256(file.read_bytes()).hexdigest() == part["raw_sha256"][file.name]
                rows = []
                with gzip.open(file, "rt") as stream:
                    next(stream)
                    for row in csv.DictReader(stream):
                        a = [1/(1+(-D(row[f"w{i}"])).exp()) for i in range(4)]
                        rows.append((sum(a)/4, 1-prod(1-t for t in a),
                                     1-prod(max(0,1-6*t/5) for t in a), D(row["plaquette"])))
                mean = [sum(c)/len(rows) for c in zip(*rows)]
                means.append(mean)
                largest = max(largest, max(abs(a-b) for a,b in zip(mean,part["chains"][chain])))
            lower = [(prod(v)/480)**(D(1)/12) for v in list(zip(*means))[:3]]
            lowers.append(lower)
        for j in range(3):
            q, v = lowers[0][j], lowers[1][j]
            exact = min(q,(q+2*v)/3)
            largest = max(largest, abs(exact-report["product"][j]))
    assert largest < D("3e-15")
    print("raw decimals, maximum difference", largest)


if __name__ == "__main__":
    character_check()
    with localcontext() as ctx:
        ctx.prec = 60
        raw_check()
