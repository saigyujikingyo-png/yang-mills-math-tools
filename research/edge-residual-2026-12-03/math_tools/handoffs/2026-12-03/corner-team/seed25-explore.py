"""Exact auxiliary checks for seed25-explore.md. Python 3, no data files."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
import json


def solve(mat, rhs):
    n = len(rhs)
    a = [[F(x) for x in row] + [F(y)] for row, y in zip(mat, rhs)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if a[i][k])
        a[k], a[pivot] = a[pivot], a[k]
        p = a[k][k]
        a[k] = [x / p for x in a[k]]
        for i in range(n):
            if i != k:
                p = a[i][k]
                a[i] = [x - p*y for x, y in zip(a[i], a[k])]
    return [row[-1] for row in a]


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def minus(x, y, t=1):
    return [a-t*b for a, b in zip(x, y)]


def algebra():
    # Integer coefficients in the power basis, independent of the U recurrence.
    def shift(a):
        return [0]+a

    def sub(a, b):
        return [x-(b[i] if i < len(b) else 0) for i, x in enumerate(a)]

    t, u = [[1], [0, 1]], [[1], [0, 2]]
    for j in range(2, 51):
        for table in (t, u):
            table.append(sub([2*x for x in shift(table[-1])], table[-2]))
    for m in range(3, 50):
        # Coefficient of U_{m+1} in x T_m(x)/16 by triangular elimination.
        rem = shift(t[m])
        for k in range(m+1, -1, -1):
            r = F(rem[k], u[k][k])
            if k == m+1:
                assert r/16 == F(1, 64)
            rem = sub(rem, [r*x for x in u[k]])
        assert not any(rem)
        assert sum(abs(x)*64**k for k, x in enumerate(t[m])) <= 192**m
    # The shifted tensor norm bound is termwise, including the n=0 term.
    for n, d in product(range(45), range(14)):
        assert factorial(n+d) == comb(n+d, d)*factorial(n)*factorial(d)
        assert comb(n+d, d) <= 2**(n+d)
    # An integer choice of m at beta=1 by the strictly conservative e<3.
    low = F(1, 32*3**12)
    a = low**2 / (128**2*3**16*16)
    m = (768/a).__ceil__()
    assert F(6, m+2) <= a/128
    return {"characters": 47, "tensor_terms": 630, "beta1_degree_example": m}


def circle():
    # A coupled, reflection-positive two-site finite spin model, not Wilson data.
    spins = list(product(range(3), repeat=2))
    J = range(len(spins))
    K0 = ((5, 2, 1), (2, 4, 2), (1, 2, 6))
    K = [[K0[i][k]*K0[j][l] for k, l in spins] for i, j in spins]
    r = [1+(i == j) for i, j in spins]
    T = [[r[i]*K[i][j]*r[j] for j in J] for i in J]
    powers = [[[int(i == j) for j in J] for i in J]]
    for _ in range(6):
        powers.append(matmul(powers[-1], T))
    Z = sum(powers[6][i][i] for i in J)
    v = [F(i*i-j*j, 4) for i, j in spins]
    c = [sum(v[i]*v[j]*powers[n][i][j]*powers[6-n][j][i]
             for i, j in product(J, repeat=2))/Z for n in range(7)]
    assert all(c[j-1]+c[j+1] >= 2*c[j] for j in range(1, 6))
    assert c[0]*c[2] > c[1]**2 and c[1]*c[3] > c[2]**2
    pairs = list(product(J, repeat=2))
    idx = range(len(pairs))
    wall = [F(powers[3][i][j]**2, Z) for i, j in pairs]
    assert sum(wall) == 1

    def dot(f, g):
        return sum(a*b*p for a, b, p in zip(f, g, wall))

    def posterior(n):
        return [sum(powers[n][i][k]*v[k]*powers[3-n][k][j]
                    for k in J)/powers[3][i][j] for i, j in pairs]

    h0, h1, f2 = [posterior(n) for n in range(3)]
    for i, f in enumerate((h0, h1, f2)):
        for j, g in enumerate((h0, h1, f2)):
            assert dot(f, g) == c[i+j]
    # Exact finite-dimensional version of the bridge dual, no fit to c.
    rk = []
    for j in J:
        y = [v[i]*K[i][j] for i in J]
        dual = solve(K, y)
        rk.append(sum(a*b for a, b in zip(y, dual)))
    C = max(rk)/min(min(row) for row in K)
    assert ((c[1]**2-c[0]*c[2])/c[1])**2 <= C*(c[3]-c[2]**2/c[1])
    # A records the left spin on both opposite slices. R exchanges L and R.
    A = [3*spins[i][0]+spins[j][0] for i, j in pairs]
    B = [3*spins[i][1]+spins[j][1] for i, j in pairs]
    swap = [spins.index((j, i)) for i, j in spins]
    R = [9*swap[i]+swap[j] for i, j in pairs]
    p = [sum(wall[t] for t in idx if A[t] == i) for i in J]
    M = [[sum(wall[t] for t in idx if A[t] == i and B[t] == j)/p[i]
          for j in J] for i in J]

    def project(g):
        return [sum(wall[t]*g[t] for t in idx if A[t] == i)/p[i] for i in J]

    def S(g):
        u = project(g)
        return [(u[a]-u[b])/2 for a, b in zip(A, B)]

    def correct(h):
        # Solve z=h-u(A)-u(B) with (I+M)u=P_A h, independently of the series.
        u = solve([[M[i][j]+(i == j) for j in J] for i in J], project(h))
        z = [x-u[a]-u[b] for x, a, b in zip(h, A, B)]
        assert not any(project(z))
        assert all((z[t]-z[R[t]])/2 == h[t] for t in idx)
        assert dot(z, z) <= 2*dot(h, h)
        for f in h1, f2:
            assert dot(z, f) == dot(h, f)
        y, term = h, h
        for j in range(6):
            q = project(y)
            zj = minus(y, [q[a] for a in A])
            assert not any(project(zj))
            assert dot(zj, zj) <= dot(z, z)
            term = S(term)
            assert all((zj[t]-zj[R[t]])/2 == h[t]-term[t] for t in idx)
            assert dot(term, term)*4**(j+1) <= dot(h, h)
            y = minus(y, term, -1)
        return z

    z0, z1 = correct(h0), correct(h1)
    blind = minus(f2, h1, c[2]/c[1])
    assert dot(z0, blind) == 0
    resid = minus(z1, z0, dot(z0, z1)/dot(z0, z0))
    assert dot(resid, blind) == c[3]-c[2]**2/c[1] > 0
    fraction = dot(resid, blind)**2/dot(resid, resid)/dot(blind, blind)
    assert 0 < fraction <= 1
    return {"thermal_pairs": len(pairs), "neumann_orders": 6,
            "spin_model_blind_fraction": float(fraction),
            "spin_model_bridge_cost": str(C)}


if __name__ == "__main__":
    print(json.dumps({**algebra(), **circle()}, sort_keys=True))
