"""Root-column and two-stage bounds (34)-(43), exact integer Q8 examples."""
import json
from collections import Counter
from fractions import Fraction as F
from math import isqrt, exp, expm1
from itertools import combinations
import numpy as np

from rotor import UNIT, SCALE, cut, interval, information, logq, rootq, wilson, ceil

BATCHES = (1, 2, 4, 8, 16, 32)
PREC = 10**28


def gains(x, c):
    # x is a lower bound for the report norm. Choose the slope in (42)
    # by float search. Recheck the resulting dual line using rational intervals.
    x = F(cut(x), SCALE)
    assert 0 < x <= 1 and c >= 0
    if not c or x == 0:
        return cut(x)
    b = c/2
    a0, b0 = float(x), float(b)
    left, right = b0, 1.2564312086261697
    if b0 >= a0*a0*right:
        delta = b0/(a0*a0)
        lam = exp(-delta)*(1+2*delta)
    else:
        for _ in range(64):
            delta = (left+right)*.5
            w, p = 2*delta/expm1(delta)-1, b0/delta
            score = (p+(1-p)*w)/(p+(1-p)*w*w)**.5
            if score > a0:
                left = delta
            else:
                right = delta
        lam = (1-w*exp(-delta))/(1-w)
    y, lam = [F(round(v*10**13),10**13) for v in (exp(-delta),lam)]
    # y=e^-delta. A tangent on the concave tail, lifted at 0 if necessary
    assert 0<y<1 and lam >= 2*y
    slope = 2*y*(lam-y)
    intercept = max(max(lam-1,0)**2, (lam-y)**2+slope*logq(y)[1])
    return cut(max(0, lam*x-rootq(intercept+slope*b)[1]))


def pair(J, W, i, k):
    # Fix d=0. Variables are 16 times the two joint densities.
    u = W[:, i, None]*W[None, :, 0]
    v = W[:, k, None]*W[None, :, 0]
    prob = Counter()
    for a, b, weight in zip(u.flat, v.flat, J.flat):
        prob[a,b] += weight
    Z = J.sum()
    assert sum(prob.values()) == Z
    prob = {ab:PREC*z//Z for ab,z in prob.items()}
    table = np.array([[PREC]], dtype=object)
    out = {}
    for n in range(1, max(BATCHES)+1):
        width = 16*n+1
        tmp = np.zeros((width,width), dtype=object)
        for (a,b), z in prob.items():
            tmp[a:a+width-16,b:b+width-16] += z*table
        table = tmp//PREC
        if n not in BATCHES:
            continue
        total = table.sum()
        assert total <= PREC
        aa, bb = np.nonzero(table)
        raw = sum(table[a,b]*isqrt(int(a*b)*PREC**2) for a,b in zip(aa,bb))
        out[n] = (F(raw, PREC**2 * 16*n),
                  F(raw+total, PREC**2 * 16*n) + F(PREC-total, PREC))
    return out


def q8(b):
    Y, W = wilson(b)
    V = np.linalg.matrix_power(Y,b)
    J = V*V.T
    p = W.T@J@W
    C = information(J)[1]-information(p)[0]
    # symmetry of all root reports under cyclic rotation of the four labels
    table = Counter()
    for i, k in zip(*np.nonzero(J)):
        table[tuple(W[i]),tuple(W[k])] += J[i,k]
    for (x,y), z in table.items():
        assert table[x[1:]+x[:1],y[1:]+y[:1]] == z
    pairs = [pair(J,W,int(i),int(k)) for i,k in combinations(range(4),2)]
    result = {}
    for n in BATCHES:
        lo, hi = [F(1,4)+2*sum(t[n][i] for t in pairs) for i in range(2)]
        u = rootq(lo)[0]
        angle = gains(u,C)
        assert 0 <angle <= cut(u) and hi-lo < F(1,10**18)
        result[str(n)] = [interval(lo,hi),angle]
    full = sum(rootq(F(t,p.sum()))[0] for t in p[0])
    result['limit']=[interval(full**2,(full+F(4,UNIT))**2),gains(full,C)]
    for a,d in zip(result, list(result)[1:]):
        assert result[a][0][1]<result[d][0][0]
    return {'lambda_u':result, 'C_upper':-cut(-C)}


def budget(K):
    # x=1/K, e^t=11/10, certify a relative width < 1/4 on E Y.
    t = logq(F(11,10))[0]
    def bound(r):
        bound = F(1,K)
        for _ in range(2):
            bound = (logq(1+F(r,10))[1]+(r-1)*logq(1+bound/10)[1])/(r*t)
        return bound
    r = 2
    while bound(r) > F(5,4*K):
        r*=2
    return [r,-cut(-K*bound(r))]


def tiny():
    # Two point law. A column reveals an independent left bit. n=1,
    # true sigma=1, lambda=1/2. Enumerate the row pass for r=2.
    def rank_one_cases():
        out = F(0)
        for first in (0,1):
            for second in (0,1):
                for row1 in (0,1):
                    for row2 in (0,1):
                        choice=(first,second)
                        if first==second:
                            e = F(1)
                        else:
                            e = F(1) if choice[row1]==choice[row2] else F(1,2)
                        out += e/16
        return out
    ey = rank_one_cases()
    assert ey == F(7,8)
    # same law when the reported bit on both sides is the same
    # then sigma^2=1/2, so omitting both empirical corrections fails
    return [str(ey),'1/2']


if __name__=='__main__':
    out = {'scale':SCALE, 'cases':{str(b):q8(b) for b in (2,4,8,12)},
           'relative':{str(k):budget(k) for k in (10,1000,10**6,10**9)},
           'two_states':tiny()}
    print(json.dumps(out,indent=2,sort_keys=True))
