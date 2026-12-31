"""Finite table checks for Positive323, Python standard library only."""
from fractions import Fraction as Fr
from itertools import product
from math import log, sqrt


def mm(A, B):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def power(A, k):
    result = A
    for _ in range(k - 1):
        result = mm(result, A)
    return result


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def outer_product(A, B):
    return [[A[i][j] * B[k][l] for j, l in product(range(2), repeat=2)]
            for i, k in product(range(2), repeat=2)]


def perron_check(M, bound_squared):
    # For a positive 2 by 2 matrix, (tr + sqrt(discriminant))^2 <= 4 * bound_squared.
    u, v = M
    t = u[0] + v[1]
    disc = (u[0] - v[1]) ** 2 + 4 * u[1] * v[0]
    rem = 4 * bound_squared - t * t - disc
    assert rem >= 0 and rem * rem >= 4 * t * t * disc
    return (t + sqrt(disc)) / 2  # decimal reporting only


def check_tables():
    ks = (((4, 2), (1, 3)), ((3, 1), (2, 4)))
    js = (((1, 2), (1, 4)), ((5, 1), (2, 2)))
    T = outer_product(((7, 3), (3, 7)), ((6, 3), (3, 6)))
    Rg, Rh, R1 = (power(T, k) for k in (7, 8, 16))
    assert all(Rg[i][i] == Rg[0][0] for i in range(4))
    gd, total = Rg[0][0], trace(R1)
    side, bit, wall = range(4), range(2), range(4)
    states = list(product(bit, bit, wall))  # a, f, d
    K = lambda s, a, b: ks[s // 2][a][b]
    J = lambda s, f, z: js[s % 2][f][z]
    trial = lambda s, a, b: (-1) ** (a + b) * (s + 1 + a) * (s + 2 + b)
    U = {(s, f, d, b): sum(J(s, f, z) * Rg[2 * b + z][d] for z in bit)
         for s, f, d, b in product(side, bit, wall, bit)}
    def bridge(s, w, b):
        a, f, d = w
        return K(s, a, b) * U[s, f, d, b]
    H = {(s, w): sum(bridge(s, w, b) for b in bit) for s, w in product(side, states)}
    G = {(s, w): sum(abs(trial(s, w[0], b)) * U[s, w[1], w[2], b] for b in bit)
         for s, w in product(side, states)}
    Hhat = {(s, a, f): sum(K(s, a, b) * J(s, f, z) for b, z in product(bit, repeat=2))
            for s, a, f in product(side, bit, bit)}  # d_g removed, restored in products
    for s in side:
        for v, w in product(states, repeat=2):
            assert G[s, v] * G[s, w] == G[s, (v[0], *w[1:])] * G[s, (w[0], *v[1:])]
        for a, f, d in states:
            assert H[s, (a, f, d)] <= gd * Hhat[s, a, f]
    for a, f, d in states:
        assert sum(H[s, (a, f, d)] for s in side) == Rh[2 * a + f][d]
    raw = {(a, f, d, s, t, b, c): bridge(s, (a, f, d), b) * bridge(t, (a, f, d), c)
           for (a, f, d), s, t, b, c in product(states, side, side, bit, bit)}
    assert sum(raw.values()) == total
    cache = {}
    def marginal(row, cols):
        key = tuple(sorted(set(cols)))
        if key not in cache:
            out = {}
            for r, z in raw.items():
                sub = tuple(r[i] for i in key)
                out[sub] = out.get(sub, 0) + z
            cache[key] = out
        return cache[key][tuple(row[i] for i in key)]
    A, F, D, S, Tt, B, C = ((i,) for i in range(7))
    St, Z = A + F + D, S + Tt
    def info(row, x, y, given):
        return Fr(marginal(row, x + y + given) * marginal(row, given),
                  marginal(row, x + given) * marginal(row, y + given))
    side_weight = [sum(w for r, w in raw.items() if r[3] == s) for s in side]
    yval = lambda s, a, b: Fr(abs(trial(s, a, b)), K(s, a, b))
    means = [sum(z * yval(s, r[0], r[5]) for r, z in raw.items() if r[3] == s) / side_weight[s]
             for s in side]
    psi = p5 = 0
    joint_info = end_info = arm_cost = 0.0
    for row, weight in raw.items():
        a, f, d, s, t, b, c = row
        I = lambda x, y, z: info(row, x, y, z)
        lhs = I(A, B + C, Z)
        assert lhs == (I(A, C, Z) * I(A + F, B, S) * I(D, B, A + F + S)
                       / I(B, Tt + C, S) / I(F + D, B, A + C + Z))
        assert lhs == (I(St, B, S) * I(St, C, Tt) / I(B, Tt, S) / I(C, S, Tt)
                       / I(B, C, Z) / I(F + D, B + C, A + Z))
        ys, yt = yval(s, a, b), yval(t, a, c)
        psi += weight * (ys / means[s]) * (yt / means[t])
        p5 += weight * yt / ys
        joint_info += weight / total * log(lhs)
        end_info += weight / total * log(I(A, C, Z))
        arm_cost -= weight / total * log(ys / means[s])
        # Full-arm rank-one R4 with equality before truncating.
        zc = marginal(row, Z + C)
        qa = sum(raw[a2, f2, d2, s, t, b2, c] * yval(s, a2, b2)
                 for a2, f2, d2, b2 in product(bit, bit, wall, bit) if a2 == a)
        qb = sum(raw[a2, f2, d2, s, t, b2, c] * yval(s, a2, b2)
                 for a2, f2, d2, b2 in product(bit, bit, wall, bit) if b2 == b)
        zm = sum(raw[a2, f2, d2, s, t, b2, c] * yval(s, a2, b2)
                 for a2, f2, d2, b2 in product(bit, bit, wall, bit))
        assert I(A, B, C + Z) == (zm / zc / ys * (qa / zm) * (qb / zm)
                                  * zc * zc / marginal(row, A + C + Z) / marginal(row, B + C + Z))
    assert psi == sum(sum(G[s, w] / means[s] for s in side) ** 2 for w in states)
    assert psi >= total
    perron_sum, v_sum, upper_hat = 0.0, 0, 0
    for s, t in product(side, repeat=2):
        M = [[sum(H[s, (a, f, d)] * H[t, (u, f, d)] for f, d in product(bit, wall))
              for u in bit] for a in bit]
        Mhat = [[gd * sum(Hhat[s, a, f] * Hhat[t, u, f] for f in bit)
                 for u in bit] for a in bit]
        assert trace(M) == sum(z for r, z in raw.items() if r[3:5] == (s, t))
        assert all(M[i][j] <= trace(Rg) * Mhat[i][j] for i, j in product(bit, repeat=2))
        assert Mhat[0][0] * Mhat[1][1] == Mhat[0][1] * Mhat[1][0]
        upper_hat += trace(Rg) * trace(Mhat)
        V = lambda u, v: sum(Fr(H[u, w] ** 2 * G[v, w], G[u, w]) for w in states)
        v_sum += V(s, t)
        perron_sum += perron_check(M, V(s, t) * V(t, s))
        perron_check(M, (trace(Rg) * trace(Mhat)) ** 2)
    chi = sum(Fr(H[s, w] ** 2 * sum(G[t, w] for t in side), G[s, w])
              for s, w in product(side, states))
    assert chi == v_sum and chi <= p5
    assert upper_hat == trace(Rg) * gd * sum(sum(row) ** 2 for row in T)
    assert upper_hat == trace(Rg) ** 2 * (10 * 9) ** 2
    assert joint_info <= end_info + arm_cost + 1e-12
    assert joint_info <= 2 * arm_cost + log(psi / total) + 1e-12
    print(f'P1-P8, P10-P11 and R1-R6: {len(raw)} positive atoms, {len(side)**2} ordered side pairs')
    print(f'E rho={perron_sum/total:.8f}, P3={float(chi/total):.8f}, P5={float(p5/total):.8f}, P8={upper_hat/total:.8f}')
    print(f'joint MI={joint_info:.8f}, R2 (KL)={end_info+arm_cost:.8f}, R6 (KL)={2*arm_cost+log(psi/total):.8f}')

    # G1-G3 on the same eight-letter endpoint, in floating point.
    letter = list(product(side, bit))
    idx = list(range(len(letter)))
    nrm = [sqrt(sum(K(s,a,b)**2 for a in bit)) for s,b in letter]
    col = [[K(s,a,b)/nrm[i] for a in bit] for i,(s,b) in enumerate(letter)]
    gram = [[sum(col[i][a]*col[j][a] for a in bit) for j in idx] for i in idx]
    h = [[sum(U[s,f,d,b]*U[t,f,d,c] for f,d in product(bit,wall))*nrm[i]*nrm[j]/total
          for j,(t,c) in enumerate(letter)] for i,(s,b) in enumerate(letter)]
    p = [[h[i][j]*gram[i][j] for j in idx] for i in idx]
    marg = [sum(row) for row in p]
    scale = [1.0 for _ in idx]
    for _ in range(100):
        scale = [sqrt(scale[i]*marg[i]/sum(h[i][j]*scale[j] for j in idx)) for i in idx]
    q = [[scale[i]*h[i][j]*scale[j] for j in idx] for i in idx]
    assert max(abs(sum(q[i])-marg[i]) for i in idx) < 1e-13
    Tmat = [[sum(marg[i]*col[i][a]*col[i][b] for i in idx) for b in bit] for a in bit]
    det = Tmat[0][0]*Tmat[1][1]-Tmat[0][1]*Tmat[1][0]
    assert 0 < det <= 0.25
    eigen = [(1+sign*sqrt(1-4*det))/2 for sign in (1,-1)]
    N = sum(sqrt(x) for x in eigen)
    ent = -sum(x*log(x) for x in eigen)
    bound = -2*sum(marg[i]*log((sum(col[i][a]*Tmat[a][b]*col[i][b]
                       for a,b in product(bit,repeat=2))+sqrt(det))/N) for i in idx)
    gap = -sum(p[i][j]*log(gram[i][j]) for i,j in product(idx,repeat=2))
    dkl = sum(p[i][j]*log(p[i][j]/q[i][j]) for i,j in product(idx,repeat=2))
    assert gap+dkl <= bound + 1e-12 and bound <= ent+1e-12 and ent <= 2*log(N)+1e-12
    lhs = joint_info+dkl
    for row,w in raw.items():
        a,f,d,s,t,b,c = row
        i = 2*s+b
        lhs += w/total*(log(info(row,A,Tt,S+B)) + log(marginal(row,A+S+B)/marginal(row,S+B)/col[i][a]**2))
    assert abs(lhs - (end_info+gap+dkl)) < 1e-12 and lhs <= end_info+ent+1e-12
    print(f'G1/G2: overlap cost + KL={gap+dkl:.8f}, diagonal bound={bound:.8f}, entropy={ent:.8f}, 2 log N={2*log(N):.8f}')


def check_rare():
    def f(x):
        return ((x & 1) & (x >> 1)) ^ (((x >> 2) & 1) & (x >> 3))
    assert [sum(f(x) == i for x in range(16)) for i in (0, 1)] == [10, 6]
    for delta, i in product(range(16), range(2)):
        assert any(f(x) == f(x ^ delta) == i for x in range(16))
    for k in range(2, 66, 2):
        q, n, sq = 2**k, 2 * 2**(8*k), 2**(k//2)
        delta, h = Fr(1, sq), Fr(1, n*q)
        eps = h**4
        h0 = 1 + delta + n*delta*eps + n*q*eps + n*n*q*eps**2
        assert h + delta*eps + eps + n*eps**2 <= 2*h
        assert h0 <= 1 + 2*delta <= 2
        assert Fr(10, 16)**k <= 1 / Fr(sq)
        zmax = 4 * n*n*h*h + 4*h*delta*n/sq
        assert zmax == Fr(8, q*q) and delta**2 / zmax == Fr(q, 8)
        assert Fr((n*q)**2, 2) * (n*h)**2 / (n*n*h0**2) >= Fr(1, 8)
    print('Rare: all 32 block constraints, exact bounds for all even k from 2 through 64')


if __name__ == '__main__':
    check_tables()
    check_rare()
