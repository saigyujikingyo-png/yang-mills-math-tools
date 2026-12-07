#!/usr/bin/env python3
"""Independent cold-review checks of EC2; 0 new research cycles."""
from fractions import Fraction as Q
from math import factorial
from itertools import product
from pathlib import Path
from hashlib import sha256
import json

AUTHOR = Path(__file__).resolve().parents[1] / "coarse"
DEN = 10**50


def down(x):
    return Q(x.numerator * DEN // x.denominator, DEN)


def up(x):
    return Q((x.numerator * DEN + x.denominator - 1) // x.denominator, DEN)


def exp_hi(x, last=50):
    terms = [x**k / factorial(k) for k in range(last + 1)]
    nxt = x**(last + 1) / factorial(last + 1)
    rate = x / (last + 2)
    assert rate < 1
    return sum(terms, Q(0)) + nxt / (1-rate)


def bessel(n, J, last=42):
    # Direct I_n, not the author's scaled series implementation.
    v = J / 2
    terms = [v**(2*k+n) / (factorial(k)*factorial(k+n))
             for k in range(last+1)]
    nxt = v**(2*(last+1)+n) / (factorial(last+1)*factorial(last+1+n))
    rate = v*v / ((last+2)*(last+2+n))
    lo = sum(terms, Q(0))
    return lo, lo+nxt/(1-rate)


def gram(i, j):
    if (i+j) % 2:
        return Q(0)
    return sum((Q(1, i+j-2*k+1) for k in range(min(i,j)+1)), Q(0))


def enclosed_ratio(J, p, q, cutoff=18):
    I1lo, I1hi = bessel(1, J)
    lam = [(Q(1), Q(1))]
    for l in range(1, cutoff+1):
        a, b = bessel(l+1, J)
        lam.append((a/I1hi, b/I1lo))
    vectors, tails = [], []
    for power in (p, q):
        vectors.append([(down((l+1)*a**power), up((l+1)*b**power))
                        for l, (a,b) in enumerate(lam)])
        first = cutoff+1
        term = Q((first+1)**2, factorial(first+1)**power) * (J/2)**(power*first)
        rate = (J/2)**power / ((first+1)**2*(first+2)**(power-2))
        # Stronger l-dependent exponential bound valid uniformly on this tail:
        # I_(l+1)/I1 <= (J/2)^l/(l+1)! exp[J²/(4(l+2))].
        tail = exp_hi(power*J*J / (4*(first+2))) * term/(1-rate)
        tails.append(up(tail))
    forms = []
    for parity in (0, 1):
        ids = range(parity, cutoff+1, 2)
        low = sum((vectors[0][i][0]*vectors[1][j][0]*gram(i,j)
                   for i in ids for j in ids), Q(0))
        high = sum((vectors[0][i][1]*vectors[1][j][1]*gram(i,j)
                    for i in ids for j in ids), Q(0))
        M0 = sum(((i+1)*vectors[0][i][1] for i in ids), Q(0))
        M1 = sum(((i+1)*vectors[1][i][1] for i in ids), Q(0))
        high += M0*tails[1]+M1*tails[0]+tails[0]*tails[1]
        forms.append((low, high))
    (Al, Au), (Bl, Bu) = forms
    assert 0 < Bl <= Bu < Al
    return Bl/Au, Bu/Al


claimed = json.loads((AUTHOR/"CHECKS.json").read_text())
intervals = []
for row in claimed["figure_eight_all_spin_intervals"]:
    J = Q(row["beta"])
    p, q = row["loop_lengths"]
    lo, hi = enclosed_ratio(J, p, q)
    clo, chi = map(Q, row["imbalance_interval"])
    assert clo <= lo <= hi <= chi
    intervals.append({
        "J": str(J), "lengths": [p,q],
        "author_interval": [str(clo), str(chi)],
        "independent_enclosure_inside_author_interval": True,
        "independent_midpoint_display": float((lo+hi)/2),
        "independent_width_display": float(hi-lo),
        "cutoff": 18, "direct_bessel_terms": 43
    })

C = [(0,0,0), (1,0,0), (0,0,0)]
D = [(0,0,0), (0,1,0), (1,1,0), (1,1,1),
     (0,1,1), (0,0,1), (0,0,0)]
assert set(C[:-1]) & set(D[:-1]) == {(0,0,0)}


def positive_bonds(path):
    bonds, grade = [], [0,0]
    for x,y in zip(path,path[1:]):
        axis, = [i for i in range(3) if x[i]!=y[i]]
        assert y[axis] == (x[axis]+1) % 2
        bonds.append((x,axis))
        if axis in (0,2) and x[axis] == 1:
            grade[(0,2).index(axis)] ^= 1
    assert len(bonds) == len(set(bonds))
    return bonds,grade


bc,gc = positive_bonds(C)
bd,gd = positive_bonds(D)
assert not set(bc) & set(bd)
assert gc == [1,0] and gd == [1,1]
neutral_rows = []
for m in (0,1):
    coefficients = [(1, (-1)**k * (-1)**(k+m)) for k in (0,1)]
    summed = tuple(sum(c[i] for c in coefficients) for i in (0,1))
    assert summed == (2, 2*(-1)**m)
    neutral_rows.append({"m":m, "coefficients_of_A_B_after_k_sum":summed})
assert 16 * Q(1,4)**8 * Q(1,3) == Q(1,12288)

edges = list(zip(C[:-1],C[1:])) + list(zip(D[:-1],D[1:]))
leafless = []
vertices = set(C[:-1]) | set(D[:-1])
for mask in range(1,255):
    deg = {v:0 for v in vertices}
    for i,(u,v) in enumerate(edges):
        if mask>>i & 1:
            deg[u] += 1
            deg[v] += 1
    if not any(n == 1 for n in deg.values()):
        leafless.append(mask)
assert leafless == [3,252]

ec3 = (AUTHOR/"EC3-RELATIVE-POLYMER-ADAPTER.md").read_text()
assert "E_(pi_0) exp(Delta C(R))" in ec3
assert "analytic branch normalized by log Xi=0" in ec3
assert "omit identically zero activities" in ec3
Qx = Q(198,499)
assert Q(11,4)*Qx*Qx/(1-Qx) == Q(107811,150199) < 1

result = {
    "status": "COLD-REVIEW / 0 ETD cycles",
    "author_files_sha256": {
        name:sha256((AUTHOR/name).read_bytes()).hexdigest()
        for name in ["EC2-CONNECTED-COLLISIONS.md",
                     "EC3-RELATIVE-POLYMER-ADAPTER.md","checks.py","CHECKS.json"]
    },
    "independently_reenclosed_intervals": intervals,
    "neutral_embedding": {
        "loop_lengths":[2,6], "grades":[gc,gd],
        "positive_parallel_bonds_distinct":True,
        "intersection_only_at_root":True,
        "neutral_rows":neutral_rows,
        "neutral_ratio":"B/A",
        "leading_connected_coefficient":"1/12288",
        "proper_leafless_masks":leafless
    },
    "required_EC3_guards_present": True,
    "physical_gate": "OPEN; finite anisotropic conditional example only"
}
print(json.dumps(result,indent=2))
