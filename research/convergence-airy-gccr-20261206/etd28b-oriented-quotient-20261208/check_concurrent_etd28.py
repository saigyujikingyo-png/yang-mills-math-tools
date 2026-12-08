#!/usr/bin/env python3
"""Independent exact rational controls of concurrent ETD28 R2--R4.

Finite colored paths only. No original author code is used or replayed.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
import json

rng = Random(2828)
count = {"paths": 0, "colored_states": 0, "weighted_operator_cases": 0,
         "assertions": 0}

def ck(x):
    count["assertions"] += 1
    assert x

def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]

def psd2(a):
    ck(a[0][1] == a[1][0])
    ck(a[0][0] >= 0 and a[1][1] >= 0)
    ck(a[0][0]*a[1][1] - a[0][1]*a[1][0] >= 0)

for n in (1, 2, 3):
    for rep in range(12):
        dims = [1] + [2] * n
        ks, xis = [], []
        for i in range(n):
            ks.append([[F(rng.randint(1, 11), 5) for y in range(2)]
                       for x in range(dims[i])])
            xis.append([[F(rng.randint(-8, 8), 10) for y in range(2)]
                        for x in range(dims[i])])
        h = [F(rng.randint(1, 9), 3) for _ in range(2)]
        terminal = [F(rng.randint(-9, 9), 10) for _ in range(2)]
        rows = []
        for xs in product(range(2), repeat=n):
            xs = (0,) + xs
            for sigmas in product((-1, 1), repeat=n + 1):
                weight = F(1, 2) * h[xs[-1]]
                for i in range(n):
                    weight *= ks[i][xs[i]][xs[i+1]]
                    weight *= 1 + sigmas[i]*sigmas[i+1]*xis[i][xs[i]][xs[i+1]]
                    weight *= F(1, 4)  # two projective states and two signs
                rows.append((xs, sigmas, weight))
        z = sum(w for _, _, w in rows)
        rows = [(xs, sigmas, w/z) for xs, sigmas, w in rows]
        count["colored_states"] += len(rows)
        b = sum(w*ss[0]*ss[-1]*terminal[xs[-1]] for xs, ss, w in rows)
        pi = [[sum(w for xs, ss, w in rows if xs[i] == x)
               for x in range(dims[i])] for i in range(n+1)]
        chain = [[F(1)]]
        for i in range(n):
            px, py = pi[i], pi[i+1]
            joint = [[sum(w for xs, ss, w in rows
                          if xs[i] == x and xs[i+1] == y)
                      for y in range(2)] for x in range(dims[i])]
            q = [[joint[x][y] / (px[x]*py[y]) for y in range(2)]
                 for x in range(dims[i])]
            xi = xis[i]
            for x in range(dims[i]):
                ck(sum(q[x][y]*py[y] for y in range(2)) == 1)
                for y in range(2):
                    conditional_sign = sum(w*ss[i]*ss[i+1] for xs, ss, w in rows
                                           if xs[i] == x and xs[i+1] == y) / joint[x][y]
                    ck(conditional_sign == xi[x][y])
            for y in range(2):
                ck(sum(q[x][y]*px[x] for x in range(dims[i])) == 1)
            t = [[q[x][y]*xi[x][y]*py[y] for y in range(2)]
                 for x in range(dims[i])]
            chain = mm(chain, t)
            d = [[sum(px[x]*q[x][y]*q[x][yp] for x in range(dims[i]))
                  for yp in range(2)] for y in range(2)]
            bk = [[sum(px[x]*q[x][y]*q[x][yp]*xi[x][y]*xi[x][yp]
                       for x in range(dims[i])) for yp in range(2)]
                  for y in range(2)]
            gamma = 2 - sum(d[y][y]*py[y] for y in range(2))
            delta = 1 - sum(py[y]*py[yp]*abs(bk[y][yp])
                            for y in range(2) for yp in range(2))
            ck(0 <= gamma <= 1 and 0 <= delta <= 1)
            for y in range(2):
                ck(sum(d[y][yp]*py[yp] for yp in range(2)) == 1)
                for yp in range(2):
                    ck(abs(bk[y][yp]) <= d[y][yp])
            # Weighted exact certificate for ||T||^2 <= 1-gamma*delta/8.
            bound = 1 - gamma*delta/8
            psd2([[bound*py[y]*(y == yp)-py[y]*bk[y][yp]*py[yp]
                   for yp in range(2)] for y in range(2)])
            pfr = sum(py[y]*py[yp]*d[y][yp]
                      *(1-(bk[y][yp]/d[y][yp])**2)/2
                      for y in range(2) for yp in range(2))
            ck(pfr <= delta <= 2*pfr)
            # Lift changes conjugate B and preserve the absolute Gram deficit.
            lift_y = [1, -1]
            changed = [[bk[y][yp]*lift_y[y]*lift_y[yp]
                        for yp in range(2)] for y in range(2)]
            ck(sum(py[y]*py[yp]*abs(changed[y][yp])
                   for y in range(2) for yp in range(2)) == 1-delta)
            # Same-q substitution xi -> xi/2: delta perturbation and operator norm.
            e = max(abs(v)/2 for row in xi for v in row)
            delta_rel = 1 - sum(py[y]*py[yp]*abs(bk[y][yp])/4
                                for y in range(2) for yp in range(2))
            ck(abs(delta_rel-delta) <= 2*e)
            psd2([[e*e*py[y]*(y == yp)-py[y]*bk[y][yp]*py[yp]/4
                   for yp in range(2)] for y in range(2)])
            count["weighted_operator_cases"] += 1
        value = sum(chain[0][y]*terminal[y] for y in range(2))
        ck(value == b)
        count["paths"] += 1

print(json.dumps({"status": "ALL EXACT RATIONAL CHECKS PASS", "counts": count,
                  "scope": "Independent finite colored-path and weighted operator algebra; not Wilson sampling or replay of the author's code."}, indent=2))
