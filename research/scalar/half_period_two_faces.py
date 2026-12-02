"""Translate a single observed cutting face using two compensating ordinary bridges."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import gzip
from itertools import product
from math import prod
from .half_period_star import DATA


def finite_check():
    # Moving one face flips precisely its two incidence labels and preserves total seam.
    weights=[(F(a),F(b)) for a,b in ((7,3),(2,5),(11,2),(6,7))]
    for seam in (0,1):
        for bias in (F(1),F(9,4)):
            joint={}
            for bits in product((0,1),repeat=4):
                if sum(bits)%2==seam:
                    # Exterior tilt reads the last bridge only.
                    joint[bits]=prod(w[g] for w,g in zip(weights,bits))*bias**bits[3]
            z=sum(joint.values())
            harmonic=F(0)
            score=F(0)
            marginal={}
            for bits,p in joint.items():
                g,h,i,j=bits
                q=joint[1-g,1-h,i,j]
                ratio=weights[0][1-g]*weights[1][1-h]/(weights[0][g]*weights[1][h])
                assert ratio==q/p
                harmonic+=2*p*q/(p+q)
                score+=p*4*ratio/(1+ratio)**2
                marginal[g]=marginal.get(g,0)+p
            coarse=4*marginal[0]*marginal[1]/z**2
            assert score==harmonic and 0<score/z<=coarse


def analyze():
    l=[]
    for seam in (0,3):
        chains=[]
        for chain in range(8):
            with gzip.open(DATA/f"seam{seam}_chain{chain}.csv.gz","rt") as stream:
                next(stream)
                rows=list(csv.DictReader(stream))
            assert len(rows)==12
            scores=[]
            for row in rows:
                logratios=[D(row[f"w{i}_3"])-D(row[f"w{i}_0"]) for i in range(4)]
                for i,z in enumerate(logratios):
                    e=(-abs(z+logratios[(i+1)%4])).exp()
                    scores.append(4*e/(1+e)**2)
            chains.append(sum(scores)/len(scores))
        l.append((prod(chains)/40)**(D(1)/8))
        print("seam",seam,"mean",sum(chains)/8,"lower",l[-1])
    bound=min(l[0],sum(l)/2)
    print("mixed harmonic lower",bound,"mismatch lower",bound/2)


if __name__=="__main__":
    finite_check()
    with localcontext() as ctx:
        ctx.prec=65
        analyze()
