"""Finite checks for Long.md and Quantum.md. Python standard library only."""
from fractions import Fraction as F
from itertools import product
from math import cos, exp, log, prod, sin, sqrt
from random import Random


def mul(A, B):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*B)) for row in A)


def transpose(A):
    return tuple(zip(*A))


def power(A, n):
    result = tuple(tuple(int(i == j) for j in range(len(A))) for i in range(len(A)))
    for _ in range(n):
        result = mul(result, A)
    return result


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def heat():
    count = 0
    for x in product(range(1, 5), repeat=4):
        scale = F(sum(x), sum(v*v for v in x))
        y = [scale*v for v in x]
        X = sum(y)
        assert X == sum(v*v for v in y)
        def excess(t):
            return (sum(v**t for v in y) - X) / ((t-1)*(t-2))
        for T in range(5, 26, 2):
            assert 0 <= excess((T+3)//2)**2 <= excess(3)*excess(T)
            count += 1
    return count


def arcs():
    # Each coarse arc consists of three successive subarcs of lengths 1, 1, 2.
    vertices = range(3)
    W = ((7, 2, 1), (2, 6, 2), (1, 2, 5))
    W2, W4 = power(W, 2), power(W, 4)
    count = lost = 0
    for mask in range(1, 64, 2):
        pairs = list((x, y) for x in vertices for y in vertices if x <= y)
        h = {(x, y): (mask >> pairs.index(tuple(sorted((x, y))))) & 1
             for x, y in product(vertices, repeat=2)}
        Q = tuple(tuple(h[x, y]*W4[x][y] for y in vertices) for x in vertices)
        # Retain both coarse and fine labels. Index u is the first exposed interior point.
        G = [tuple(tuple(h[x, y]*h[x, u]*W[x][u]*sum(
             h[u, v]*W[u][v]*h[v, y]*W2[v][y] for v in vertices)
             for y in vertices) for x in vertices) for u in vertices]
        for n in (4, 6):
            paths = list(product(vertices, repeat=n))
            blocks = [power(Q, j) for j in range(n+1)]
            for b in range(n):
                total = 0
                for u, v in product(vertices, repeat=2):
                    if b == 0 and u != v:
                        continue
                    seq = [Q]*n
                    seq[0] = G[u]
                    seq[b] = G[v]
                    brute = sum(prod(seq[j][path[j]][path[(j+1) % n]] for j in range(n))
                                for path in paths)
                    if b:
                        closed = trace(mul(mul(G[u], blocks[b-1]), mul(G[v], blocks[n-b-1])))
                    else:
                        closed = trace(mul(G[u], blocks[n-1]))
                    assert brute == closed
                    total += closed
                    count += 1
                assert total <= trace(blocks[n])
                lost += total < trace(blocks[n])
    assert lost > 0
    return count, lost


def scale(A, t):
    return tuple(tuple(t*a for a in row) for row in A)


def norm2(A):
    return sum(abs(v)**2 for row in A for v in row)


def det_abs(A):
    return abs(A[0][0]*A[1][1] - A[0][1]*A[1][0])


def pi2(A):
    return norm2(A)+2*det_abs(A)


def adjoint(A):
    return tuple(tuple(v.conjugate() for v in row) for row in transpose(A))


def reference(A, op):
    # Normalized square root of a 2 by 2 reduced state.
    rho = mul(A, adjoint(A))
    mass = det_abs(A)
    state = tuple(tuple((x + mass*(i == j))/pi2(A) for j, x in enumerate(row))
                  for i, row in enumerate(rho))
    return trace(mul(mul(op, state), adjoint(op))).real


def instrument(rng):
    w = rng.uniform(0.05, 0.95)
    a = rng.uniform(-2.5, 2.5)
    c, s = cos(a), sin(a)
    unitary = ((c, 1j*s), (1j*s, c))
    return tuple(mul(((sqrt(t), 0), (0, sqrt(1-t))), unitary) for t in (w, 1-w))


def binary_entropy(x):
    return -sum(t*log(t) for t in (x, 1-x) if t > 0)


def entropy(A):
    assert abs(norm2(A)-1) < 1e-12
    return binary_entropy((1-sqrt(max(0., 1-4*det_abs(A)**2)))/2)


def check_protocol(seed):
    rng = Random(seed)
    start = tuple(tuple(complex(rng.random(), rng.random()) for _ in range(2)) for _ in range(2))
    start = scale(start, 1/sqrt(norm2(start)))
    initial = pi2(start)
    leaves = []
    tol = 3e-12

    def visit(step, C, p, r, ratio, bridge_ratio, communication, qi, history):
        if step == 4:
            q = norm2(C)
            assert q <= initial*r*communication + tol
            leaves.append((p, q, r, ratio, bridge_ratio, communication, qi))
            return
        if step == 1:
            # One public observation, via an instrument on Alice.
            states = [mul(op, C) for op in instrument(rng)]
            total = sum(map(pi2, states))
            assert total <= pi2(C)+tol
            assert abs(sum(map(norm2, states))-norm2(C)) < tol
            for z, child in enumerate(states):
                visit(step+1, child, p*F(1+z, 3), r*pi2(child)/total, ratio,
                      bridge_ratio, communication, qi, history+(z,))
            return
        if step == 3 and sum(history) % 2:
            # Bob sends his qubit, Alice applies a joint gate and returns a qubit.
            middle = norm2(C)
            assert middle <= 2*pi2(C)+tol
            C = (C[0], (C[1][1], C[1][0]))
            assert pi2(C) <= 2*middle+tol
            communication *= 4
        A, B = instrument(rng), instrument(rng)
        children = {(a, b): mul(mul(A[a], C), transpose(B[b])) for a, b in product(range(2), repeat=2)}
        weights = {ab: rng.randint(1, 17) for ab in children}
        pp = {ab: F(w, sum(weights.values())) for ab, w in weights.items()}
        qq = {ab: norm2(v)/norm2(C) for ab, v in children.items()}
        assert abs(sum(qq.values())-1) < tol
        def likelihood(table, a, b):
            return table[a, b]/((table[a, 0]+table[a, 1])*(table[0, b]+table[1, b]))
        for (a, b), child in children.items():
            ref = reference(C, A[a])*reference(transpose(C), B[b])
            assert pi2(child) <= pi2(C)*ref+tol
            density = likelihood(pp, a, b)
            visit(step+1, child, p*pp[a, b], r*ref, ratio*density,
                  bridge_ratio*(density if step else 1), communication,
                  qi+log(likelihood(qq, a, b)), history+(a, b))

    visit(0, start, F(1), 1., F(1), F(1), 1, 0., ())
    assert sum(x[0] for x in leaves) == 1
    assert sum(x[0]/x[3] for x in leaves) == 1
    assert sum(x[0]/x[4] for x in leaves) == 1
    assert all(abs(sum(x[j] for x in leaves)-1) < tol for j in (1, 2))
    assert sum(sqrt(p*q*ratio/c) for p, q, r, ratio, _, c, qi in leaves) <= sqrt(initial)+tol
    budget = entropy(start) + sum(q*log(c) for _, q, _, _, _, c, _ in leaves)
    assert sum(x[1]*x[-1] for x in leaves) <= budget+tol
    alpha = score = 0.
    for p, q, r, ratio, _, c, qi in sorted(leaves, key=lambda x: -x[3]/x[5]):
        matched = min(float(p), q)
        alpha += matched
        score += matched*log(ratio)
        assert alpha <= sqrt(initial*c/ratio)+tol
        assert score <= budget + binary_entropy(alpha) - alpha*log(alpha) + tol
    return len(leaves)


def sharp():
    count = 0
    for r, m in product(range(1, 17), repeat=2):
        N = r*m*m
        overlap = r*m*min(F(1, N), F(1, r*m*m))
        assert overlap**2 == F(r, N)
        for alpha in (0.125, 0.25, 0.5, 0.75, 1.):
            ent = -alpha*log(alpha/N)
            if alpha < 1:
                ent -= (1-alpha)*log(1-alpha)
            assert abs(ent-binary_entropy(alpha)-alpha*log(N)) < 3e-12
            count += 1
    return count


if __name__ == "__main__":
    print("heat interpolation", heat())
    print("arc entries / strict submasses", arcs())
    print("protocol leaves", sum(check_protocol(i) for i in range(48)))
    print("sharp cases", sharp())
