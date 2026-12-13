"""Outward integer comparison of two conditional readouts for the same Q8 half seam."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np


SOURCE = Path(__file__).resolve().parent.parent / 'physical-balance92'
sys.path.insert(0, str(SOURCE))
from rotor import wilson, SCALE
from return_circle import orbits


PREC = 10**20


def entry(i, j, V, H):
    if i == j:
        return PREC, PREC
    rows = {}
    for z in range(len(V)):
        key = F(V[z, j], V[z, i])
        row = rows.setdefault(key, [0, 0, 0, 0])
        row[0] += V[i, z]*V[z, i]
        row[1] += V[j, z]*V[z, j]
        row[2] += V[i, z]*V[z, j]
        row[3] += V[j, z]*V[z, i]
    for a, b, r, s in rows.values():
        assert a*b == r*s and r*H[j, i] == s*H[i, j]
    total = int(H[i, i]*H[j, j])
    # Group equal ratios first. Inside one group both readings are exactly one.
    same = sum(a*b for a, b, _, _ in rows.values())
    check = mass = same
    val = PREC*same
    count = 0
    for (a, b, r, _), (x, y, _, s) in combinations(rows.values(), 2):
        w = a*y+x*b
        g = 2*r*s
        assert 0 < g < w
        mass += w
        check += g
        val += isqrt(PREC**2*w*g)
        count += 1
    assert mass == total and check == H[i, j]*H[j, i]
    return val//total, (val+count+total-1)//total


def run(case):
    b = case['b']
    T, _ = wilson(b)
    pairs, idx, classes = orbits(T)
    assert (len(pairs), len(classes)) == (143, 7)
    V = np.linalg.matrix_power(T, b)
    H = V@V
    vals = [entry(i, j, V, H) for i, j in pairs]
    def matrix(which):
        return np.array([[sum(H[j, j]*vals[idx[cl[0], j]][which] for j in block)
                          for block in classes] for cl in classes], dtype=object)
    A, B = matrix(0), matrix(1)
    den = H.trace()*PREC
    v = np.full(len(classes), PREC, dtype=object)
    for _ in range(75):
        t = A@v
        v = t*PREC//max(t)
    assert min(v) > 0
    lo = min(SCALE*x//(den*y) for x, y in zip(A@v, v))
    hi = max(-((-SCALE*x)//(den*y)) for x, y in zip(B@v, v))
    old = case['partial'][str(b)][1]
    assert old[1] < lo <= hi < case['integrated']['0'][0] and hi-lo <= 2
    assert case['K'][1]*25 < 27*SCALE
    assert lo*case['K'][0]*1000 > 996*SCALE**2
    return dict(b=b, lower=lo, upper=hi, retained=lo*case['K'][0]//SCALE)


def power_example():
    # CLIP (B) and the one-sided Markov lower readout.
    c, eps, M = F(996, 1000), F(1, 100), F(27, 25)
    k, d, delta, theta, eta = 128, 2048, F(1, 20), F(1, 10), F(1, 20)
    r = (1-eps)*c
    h = r+(1-c*c)/(4*(c-r))
    assert c+h-2*r > 0 and (c+h-2*r)**2 == 1-2*h*c+h*h
    assert (h/r)**2 < F(145, 100)
    assert eta*theta*r/M >= (1-delta)**(k-1)
    assert (1-delta)*r == F(936738, 10**6)
    # exp(-u) >= 1-u, then subtract eta for joint success.
    assert (1-theta)**2*(1-F(k, d)*M*(h/r)**2)-eta > F(68, 100)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to keep the checks enabled.')
    stored = json.loads((SOURCE / 'results.json').read_text(encoding='utf-8'))['return_circle']
    assert stored['scale'] == SCALE
    assert [c['b'] for c in stored['outputs']] == [2, 4, 8, 12]
    for case in stored['outputs']:
        print(json.dumps(run(case), sort_keys=True), flush=True)
    power_example()
