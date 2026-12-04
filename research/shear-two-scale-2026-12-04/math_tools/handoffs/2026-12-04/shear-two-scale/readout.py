"""Whole-chain intervals for the five frozen three-displacement rows."""
from fractions import Fraction as Q
from math import ceil, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent


def coefficients():
    # Row-major W(nh,z), n=2,...,6, z=0,h,2h. Both time arms act before any pooling.
    fd = np.zeros((3,3,5,3), dtype=object)
    for i in range(3):
        for z in range(3):
            fd[i,z,i:i+3,z] = (1,-2,1)
    a, b, c = (fd[i,0] for i in range(3))
    q1, q2 = (2*(b-fd[1,z]) for z in (1,2))
    km = Q(1,12)*(16*q1-q2)
    rows = (a-2*b-3*km, a+c-Q(5,2)*b-3*km, a-4*b-4*km,
            a+c-Q(17,4)*b-4*km, 4*q1-q2)
    return [[Q(v) for v in row.ravel()] for row in rows]


def means(field, costs):
    # Preserve the exact dyadic values of the binary64 observations before summing.
    result = []
    for chain in field:
        flat = chain.reshape(len(chain),15)
        avg = [sum(map(Q.from_float, col))/len(chain) for col in flat.T]
        result.append([sum(a*b for a,b in zip(avg,row)) for row in costs])
    return result


def chain_cov(rows):
    n = len(rows)
    cols = list(zip(*rows))
    avg = [sum(x)/n for x in cols]
    cov = [[sum((x-m)*(y-s) for x,y in zip(a,b))/(n*(n-1))
            for b,s in zip(cols,avg)] for a,m in zip(cols,avg)]
    return avg, cov


def calculate(source):
    before = source / "math_tools/handoffs/2026-12-04/cone-shear/frames.npz"
    rows = coefficients()
    crit = Q(ceil(student.isf(.05/(2*20),15)*10**9),10**9)
    pads = [Q("2e-9")*sum(map(abs,row)) for row in rows]
    out = {}
    with np.load(before,allow_pickle=False) as orig, np.load(HERE/"two-h.npz",allow_pickle=False) as new:
        for size in ("4","6","8","12"):
            combined = np.concatenate((orig[size],new[size][...,None]),axis=-1)
            assert combined.shape == (16,16,2,5,3)
            better = means(combined[:,:,0],rows)
            direct = means(combined[:,:,1],rows)
            avg,cov = chain_cov(better)
            raw,covraw = chain_cov(direct)
            cold,_ = chain_cov(better[::2])
            hot,_ = chain_cov(better[1::2])
            recorded = []
            for i,mu in enumerate(avg):
                se = sqrt(cov[i][i])
                width = float(crit)*se + float(pads[i])
                recorded.append(dict(mean=float(mu),se=se,lo=float(mu)-width,hi=float(mu)+width,
                                     cold=float(cold[i]),hot=float(hot[i]),raw=float(raw[i]),
                                     raw_se=sqrt(covraw[i][i]),numerical_pad=float(pads[i])))
            out[size] = dict(rows=recorded,mean_covariance=[[float(v) for v in row] for row in cov])
    return dict(boxes=out,critical=str(crit),nominal_risk=".05",degrees_of_freedom=15,
                effective_chains_per_box=16)
