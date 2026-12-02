"""Independent test of a fixed linear witness after one physical time step."""

import csv
from math import sqrt

import numpy as np
from scipy.stats import t as student

from scalar.bridge_analysis import ROOT
from scalar.matched_sample import chain_means
from slabs.sample import save


def witness(d,u,s,b,scale=4.,alpha=1/40,eta=.01):
    """A positive expectation implies B(f) > eta * ||f||^2."""
    if scale<=0 or not 0<alpha<1 or not 0<=eta<=1:
        raise ValueError("Invalid witness parameters")
    return 2*scale*d-(1+(1/alpha-1)*eta)*scale**2*u-s+(1-alpha)*b


def main():
    root=ROOT/"filter-confirmation"
    rows=[]
    for nt in (6,8):
        with (root/f"nt{nt}.csv").open() as f:
            d,d2,d3=chain_means(csv.DictReader(f),["d1ww","d2ww","d3ww"]).T
        with (root/"clones"/f"nt{nt}-width1.csv").open() as f:
            s,b=chain_means(csv.DictReader(f),["sww","bmww"]).T
        if len(d)!=16 or len(s)!=16:
            raise ValueError("The independent confirmation pairs sixteen chains at each geometry")
        u=d2-d3
        contrast=witness(d,u,s,b)
        half=student.ppf(1-.05/2,len(contrast)-1)*contrast.std(ddof=1)/sqrt(len(contrast))
        rows.append(dict(nt=nt,width=1,k=1,h=1,target=.01,scale=4.,alpha=1/40,
                         D=d.mean(),U=u.mean(),S=s.mean(),B=b.mean(),contrast=contrast.mean(),
                         joint_lower=contrast.mean()-half,
                         hot_minus_cold=contrast[1::2].mean()-contrast[::2].mean()))
    save(root/"contrast.csv",rows)
    for r in rows:
        print(f'Nt={r["nt"]} contrast {r["contrast"]:.8g}, family lower {r["joint_lower"]:.8g}')


if __name__=="__main__":
    main()
