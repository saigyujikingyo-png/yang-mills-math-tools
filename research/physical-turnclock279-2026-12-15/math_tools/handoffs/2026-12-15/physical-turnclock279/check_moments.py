"""Exact finite checks for Original.md and Reversible.md. Standard library only."""
from fractions import Fraction as Q
from itertools import product, permutations


def transpose(a):
    return list(zip(*a))


def times(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
            for row in a]


def plus(a, b, scale=1):
    return [[x+scale*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def inv2(a):
    (x, y), (z, w) = a
    det = x*w-y*z
    assert det > 0
    return [[Q(w, det), Q(-y, det)], [Q(-z, det), Q(x, det)]]


def psd2(a):
    (x, y), (z, w) = a
    return y == z and x >= 0 and w >= 0 and x*w >= y*z


def check_m4():
    # K=(I+M^*M)/2 for doubly stochastic M. V selects the first two states.
    ident = [[int(i == j) for i in range(4)] for j in range(4)]
    i2 = [row[:2] for row in ident[:2]]
    perms = [tuple(ident[j] for j in p) for p in permutations(range(4))]
    checked = noncommuting = strict = 0
    for p, q, t in product(perms, perms, (Q(1, 4), Q(1, 2), Q(2, 3))):
        m = plus(plus(ident, ident, -1), p, t)
        m = plus(m, q, 1-t)
        m = [[x/3 for x in row] for row in plus(ident, m, 2)]
        k = [[x/2 for x in row] for row in plus(ident, times(transpose(m), m))]
        assert all(sum(row) == 1 and min(row) >= 0 for row in k)
        c = [row[:2] for row in k[:2]]
        c_inv = inv2(c)
        outside = [row[:2] for row in k[2:]]
        residual = times(outside, c_inv)
        e = times(transpose(residual), residual)
        g = plus(i2, e)
        assert psd2(e) and psd2(plus(c_inv, g, -1))
        c2 = [row[:2] for row in times(k, k)[:2]]
        assert g == times(c_inv, times(c2, c_inv))
        # Tr(H^{-1}) = Tr(C (V^* K^2 V)^{-1}) avoids a square root.
        gap = trace(c_inv) - trace(times(c, inv2(c2)))
        assert gap == trace(times(c_inv, plus(i2, inv2(g), -1)))
        assert gap >= trace(e)
        checked += 1
        noncommuting += times(c_inv, e) != times(e, c_inv)
        strict += gap > trace(e)
    assert noncommuting and strict
    return checked, noncommuting, strict


def check_overlap():
    # A1,A2 have equal mass 1. Empty paths b1,b2,b12 carry the indicated
    # report incidence. The last path can report either key with probabilities f, 1-f.
    # Normalizations of the hidden records are exact. The K^2 bound is M5.
    number = strict = weighted = 0
    for u, v, z, f in product((Q(1, 7), Q(1, 4), Q(2, 5)),
                               (Q(1, 9), Q(1, 6), Q(1, 3)),
                               (Q(1, 8), Q(1, 3), Q(1, 2)),
                               (Q(1, 5), Q(1, 2), Q(4, 7))):
        weights = [1, 1, u, v, z]
        rows = [[1, 0], [0, 1], [1, 0], [0, 1], [f, 1-f]]
        den = [sum(w*r[j] for w, r in zip(weights, rows)) for j in range(2)]
        k = [[sum(Q(r[j]*s[j]*w, den[j]) for j in range(2))
              for w, s in zip(weights, rows)] for r in rows]
        assert all(sum(row) == 1 for row in k)
        assert all(weights[i]*k[i][j] == weights[j]*k[j][i]
                   for i, j in product(range(5), repeat=2))
        t = [k[i][i] for i in range(2)]
        tmean = sum(t)/2
        b = sum(1/x-1 for x in t)/2
        d = (u+v+2*z)/2
        assert b == (u+v+z)/2 and d >= b
        k2 = times(k, k)
        m2 = (k2[0][0] + k2[1][1])/2
        assert m2 >= sum(x*x for x in t)/2+(1-tmean)**2/d
        e_trace = sum(k2[i][i]/(t[i]*t[i])-1 for i in range(2))/2
        assert e_trace >= b*b/d
        c2_inv = inv2([row[:2] for row in k2[:2]])
        compressed = sum(t[i]*c2_inv[i][i] for i in range(2))/2 - 1
        assert compressed <= b-e_trace <= b-b*b/d
        # P3 prior to replacing the actual finite incidence statistic by
        # the Poisson transform. The degrees of the three records are 1,1,2.
        for s in (Q(0), Q(1, 7), Q(2), Q(90)):
            fs = ((u+v)/(1+s)+2*z/(1+2*s))/2
            assert compressed <= (1+s)*b-b*b/fs
            weighted += 1
        number += 1
        strict += compressed < b-b*b/d
    return number, strict, weighted


def check_report():
    # Latent refresh counts M=1,2,3. Reports use one of M distinct
    # uniformly positioned records, with independent uniform labels.
    checks = 0
    for n, a, mprob in product((2, 3), (Q(1, 2), Q(2, 3)),
                               ((Q(1, 3),)*3, (Q(1, 7), Q(2, 7), Q(4, 7)))):
        coefficient = [1, -1]+[0]*(n-2)
        pos = range(3)
        states = []
        for label in range(n):
            reports = [(j, label) for j in pos]
            states.append((a/n, reports, coefficient[label], coefficient[label]))
        for m, mp in enumerate(mprob, 1):
            locations = list(permutations(pos, m))
            for row in locations:
                for labels in product(range(n), repeat=m):
                    q = Q(sum(coefficient[i] for i in labels), m)
                    prob = (1-a)*mp/(len(locations)*n**m)
                    states.append((prob, list(zip(row, labels)), Q(0), q))
        assert sum(p for p, *_ in states) == 1
        alpha = a+(1-a)*sum(mp/m for m, mp in enumerate(mprob, 1))
        reports = list(product(pos, range(n)))
        den = dict.fromkeys(reports, Q(0))
        for p, obs, *_ in states:
            for key in obs:
                den[key] += p/len(obs)
        assert all(x == Q(1, n*len(pos)) for x in den.values())
        values = [aa for _, _, aa, _ in states]
        for k in range(1, 6):
            posterior = dict.fromkeys(reports, Q(0))
            for (p, obs, *_), value in zip(states, values):
                for key in obs:
                    posterior[key] += p*value/(len(obs)*den[key])
            values = [sum(posterior[key] for key in obs)/len(obs)
                      for _, obs, *_ in states]
            for (_, _, _, y), value in zip(states, values):
                assert value == a*alpha**(k-1)*y
                checks += 1
    return checks


def check_swaps():
    number = negative = 0
    for rates in product((Q(0), Q(1, 3), Q(2, 5), Q(3, 4), Q(1)), repeat=4):
        if not any(rates):
            continue
        # Each A_i has mass 1. B_i has mass r_i. The kernel swaps
        # mass r_i each way, a zero-mass B_i can be removed.
        for r in rates:
            if not r:
                continue
            matrix = [[1-r, r], [1, 0]]
            assert all(sum(row) == 1 for row in matrix)
            assert times([[1, r]], matrix) == [[1, r]]
            assert times(matrix, [[-r], [1]]) == [[r*r], [-r]]
            negative += 1
        number += 1
    return number, negative


if __name__ == '__main__':
    print('M4 cases, noncommuting, strict', *check_m4())
    print('M1, M5 common-record cases, strict M1, weighted P3', *check_overlap())
    print('P5 exact centered posterior identities', check_report())
    print('R1 rate tables, negative eigenvalues', *check_swaps())
