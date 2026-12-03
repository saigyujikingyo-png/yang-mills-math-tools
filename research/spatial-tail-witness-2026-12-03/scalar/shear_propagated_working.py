"""Paired homogeneous contrasts on the released 4^3 spatial-tail chains."""

import json
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.stats import f as fisher
from scipy.stats import t as student

from .shear_propagated_spatial_row import coefficients, report
from .shear_tail_benchmark import HOLD, chain_table


def word_caps(chains):
    def intervals(samples, pad, count):
        mean = samples.mean(axis=0)
        n = len(samples)
        radius = student.isf(.035/(2*count), n-1)*samples.std(axis=0, ddof=1)/np.sqrt(n)+pad
        scale = 10**12
        return [(Fraction(int(np.floor((m-r)*scale)), scale),
                 Fraction(int(np.ceil((m+r)*scale)), scale)) for m,r in zip(mean,radius)]

    def positive(entries, strict=False):
        a,b,c = entries
        if strict:
            return a > 0 and a*c > b*b
        return a >= 0 and c >= 0 and a*c >= b*b

    def caps(rect):
        vertices = list(product(*rect))
        assert len(vertices) == 64
        assert all(positive(v[:3], True) for v in vertices)
        for j in range(1, 101):
            gamma = Fraction(j, 1000)
            if all(positive([gamma*v[i]-4*v[i+3] for i in range(3)]) for v in vertices):
                return str(gamma)
        raise ValueError("No upper bound on the proposed grid")

    def matrix(entries):
        a,b,c = entries
        return np.array([[a,b],[b,c]], dtype=object)

    pad = 256*(.43**27+.43**28)+1.e-11
    alone = caps(intervals(chains[:,[0,1,4,20,21,24]],pad,6))
    with np.load(HOLD.parent.parent/"source-bridge/source-bridge-frames.npz",
                 allow_pickle=False) as archive:
        exterior = archive["frames"][0,:,:,:3].mean(axis=1)
    rect = intervals(chains[:,[0,1,4,10,11,14,20,21,24]],pad,12)
    rect += intervals(exterior,2**16*(.43**33+.43**36)+1.e-11,12)
    together = caps(rect[:3]+rect[6:9])
    entries = [Fraction(n,10**6) for n in
               (167500,179600,389600,4900,7100,12900,570,650,1500,77800,79800,143400)]
    assert all(lo <= a <= hi for a,(lo,hi) in zip(entries,rect))
    K,B,G,E = [matrix(entries[i:i+3]) for i in (0,3,6,9)]
    Einv = matrix([E[1,1],-E[0,1],E[0,0]])/(E[0,0]*E[1,1]-E[0,1]**2)
    for m in [E,K-E,B,B-G,G-B@Einv@B]:
        assert positive([m[0,0],m[0,1],m[1,1]],True)
    return dict(two_time_upper=alone, with_zero_test_upper=together,
                vertices_per_test=64, zero_witness=True)


def paired_report():
    chains = chain_table(HOLD, "holdout")
    n = len(chains)
    # One bivariate mean ellipse per lag, with the original thermal event.
    critical = np.sqrt(2*(n-1)/(n-2)*fisher.isf(.035/2, 2, n-2))
    insertion_caps = np.array([256]*30 + [1024]*16 + [4096]*4)
    rows = []
    for fitted in report()["rows"]:
        k = fitted["k"]
        weights = list(map(Fraction, fitted["weights_M_R"]))
        numerator = np.asarray(coefficients(k, weights), dtype=float)
        for eta in map(Fraction, ["0", "1/32", "1/16", "1/8"]):
            row = numerator.copy()
            row[48+k] -= float(eta)
            samples = chains @ row
            assert np.allclose(samples, chains @ numerator - float(eta)*chains[:,48+k],
                               rtol=1.e-12, atol=1.e-15)
            bias = abs(row) @ insertion_caps * (.43**27 + .43**28)
            bias += (1+sum(abs(row)))*1.e-11
            mean = samples.mean()
            se = samples.std(ddof=1)/np.sqrt(n)
            half_width = critical*se+bias
            rows.append(dict(k=k, eta=str(eta), mean=mean, chain_se=se,
                             systematic_allowance=bias, lower=mean-half_width,
                             upper=mean+half_width))
    return dict(archive="38367da7, retrospective reuse", chains=n,
                mean_ellipse_budget=.035, old_purity_budget=.015,
                ellipse_critical=critical, rows=rows, word_caps=word_caps(chains))


if __name__ == "__main__":
    print(json.dumps(paired_report(), indent=2))
