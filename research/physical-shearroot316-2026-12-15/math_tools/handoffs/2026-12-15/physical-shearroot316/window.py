"""Run at project root: python3 -IB window.py.
Every array below has Python-integer entries. No eigenvalue solver is used.
"""
from functools import cache
from fractions import Fraction
from itertools import product
from math import gcd

import numpy as np


@cache
def words(length):
    return tuple(product((0, 1), repeat=length))


def matrix(rows):
    return np.array(rows, dtype=object)


def eye(size):
    return np.eye(size, dtype=object)


def powm(a, k):
    return np.linalg.matrix_power(a, k)


def eq(a, b):
    assert np.array_equal(a, b), (a, b)


def gram(a):
    return a @ a.T


def vec(a):
    return a.reshape((-1, 1))


def cross(ch):
    # Choi matrix <-> superoperator, in row-major order.
    n = int(len(ch)**.5)
    return ch.reshape((n,)*4).transpose(0, 2, 1, 3).reshape(n*n, n*n)


def dual(a):
    return sum(np.kron(x, x) for x in a)


def flip_matrix(n, flip):
    names = words(n)
    return eye(len(names))[[names.index(tuple(v ^ flip for v in name[::-1]))
                            for name in names]]


def site(seed):
    # Full reflection covariance. For odd seed each tangential leg is flipped.
    flip = seed & 1
    def eta(l, r, d, u):
        i = 1 + l + 2*r + 4*d + 8*u
        return (seed*i*i*i + (seed+2)*i + 3) % 17 - 8
    def f(l, r, d, u):
        return (eta(l, r, d, u) + eta(r, l, d^flip, u^flip)
                + eta(l^flip, r^flip, u, d)
                + eta(r^flip, l^flip, u^flip, d^flip))
    table = {(l, r):matrix([[f(l, r, d, u) for d in range(2)]
                            for u in range(2)]) for l, r in words(2)}
    j = flip_matrix(1, flip)
    for l, r in words(2):
        eq(table[l, r], j @ table[r, l] @ j)
        eq(table[l, r].T, table[l^flip, r^flip])
    return table, flip


def blocks(table):
    # Open rectangular runs from bottom to top. Every summation is over
    # ordinary interior edges. Nothing here knows the periods of the quotient.
    @cache
    def line(w, l, r):
        if w == 1:
            return table[l, r]
        return sum(np.kron(line(w-1, l, a), table[a, r]) for a in range(2))
    @cache
    def rectangle(w, left, right):
        z = eye(2**w)
        for a, b in zip(left, right, strict=True):
            z = line(w, a, b) @ z
        return z
    return line, rectangle


def layer(rectangle, a, c, d, e):
    # Flatten (l,r) as X. The Q boundary words are (r,J) and (j,l).
    p = matrix([rectangle(a, l, r) for l in words(d) for r in words(d)])
    q = matrix([[[rectangle(c, r+J, j+l) for j in words(e-d)]
                 for J in words(e-d)] for l in words(d) for r in words(d)])
    u, v, m, n = 2**(a-c), 2**(e-d), 2**c, 2**(2*d)
    # P top = (I,Y), P bottom = (y,i). Q top = Z, bottom = z.
    b = p.reshape(n, -1).T @ q.reshape(n, -1)
    b = b.reshape(u, m, m, u, v, v, m, m)
    M = b.transpose(0, 1, 6, 4, 3, 7, 2, 5).reshape(u*m*m*v, -1)
    return M, p, q


def primitive(table, w, v):
    # Work in the oriented basis ((x,y),(s,t)), determinant 1.
    # A=(w,v)=g(x,y). The quotient keeps one circular coordinate c mod g.
    g = gcd(w, v)
    x, y = w//g, v//g
    s, t = next((s, t) for s in range(-x, x+1) for t in range(-y-1, y+2)
                if x*t-y*s == 1)
    states = words(w+v)
    lookup = {state:i for i, state in enumerate(states)}
    W = np.zeros((len(states), len(states)), dtype=object)
    for i, state in enumerate(states):
        left, top = state[:v], state[v:]
        for l, u in product(words(g), repeat=2):
            output = left[g:]+l+top[g:]+u
            value = 1
            for c in range(g):
                r, d = left[(c+t) % g], top[(c+s) % g]
                value *= table[l[c], r][u[c], d]
            W[lookup[output], i] += value
    def rows(z):
        return [lookup[tuple(state[k+(i-z) % g]
                             for k in range(0, w+v, g) for i in range(g))]
                for state in states]
    U = eye(len(states))[rows(1)]
    eq(powm(U, g), eye(len(states)))
    eq(U @ W, W @ U)
    @cache
    def advance(u, h):
        z, step = t*u-s*h, x*h-y*u
        assert step > 0
        return powm(W, step)[rows(z)]
    return advance


def tiles(a, c, d, e, count):
    # The slice has periods A=(a+c,e-d) and count*(a,e). Canonical
    # coordinates via the adjugate, so neither column needs to be primitive.
    w, v = a+c, e-d
    D = count*(a*d+c*e)
    def pt(k, x, y):
        x, y = x+k*a, y+k*e
        return (count*(e*x-a*y)) % D, (w*y-v*x) % D
    points = set()
    for k in range(count):
        for lo, hi, yy in ((0, a, 0), (-c, 0, -v)):
            points.update(pt(k, x, y) for x in range(lo, hi) for y in range(yy, d))
        for y in range(d):
            assert pt(k, a, y) == pt(k, -c, y-v)
        for y in range(-v, 0):
            assert pt(k, 0, y) == pt(k-1, -c, y+d)
        for x in range(a):
            if x < a-c:
                assert pt(k, x, d) == pt(k+1, x+c, 0)
            else:
                assert pt(k, x, d) == pt(k+1, x-a, -v)
        for x in range(c):
            assert pt(k, x, -1) == pt(k-1, x-c, d-1)
    assert len(points) == D


def geometry():
    count = 0
    for a in range(1, 7):
        for c in range(1, a+1):
            for d in range(1, 8):
                for e in range(d, 9):
                    for n in range(1, 10):
                        tiles(a, c, d, e, n)
                        count += 1
    return count


def cholesky_certificate(D, root, p):
    # No floating powers. A rectangular Gram witness for the 2x2 block
    # yielding C <= K (x) K by monotonicity of the positive square root.
    n = p.shape[-1]
    A = p.reshape(-1, n*n).T
    C = gram(A)
    eq(C, cross(D))
    eq(D, gram(root))
    Fs = root.T.reshape(-1, n, n)
    K2 = np.trace(D.reshape((n,)*4), axis1=1, axis2=3)
    eq(C @ vec(eye(n)), vec(K2))
    eq(K2, sum(gram(f) for f in Fs))
    eq(K2, sum(gram(f.T) for f in Fs))
    upper = np.hstack([np.kron(f, eye(n)) for f in Fs])
    lower = np.hstack([np.kron(eye(n), f.T) for f in Fs])
    eq(gram(np.vstack([upper, lower])),
       np.block([[np.kron(K2, eye(n)), C], [C, np.kron(eye(n), K2)]]))


def original_circles():
    count = twist = wrong = power_tests = primary = 0
    for seed in (1, 3, 6):
        table, flip = site(seed)
        line, rectangle = blocks(table)
        rotated = {(d,u):matrix([[table[l,r][u,d] for l in range(2)]
                                 for r in range(2)]) for d,u in words(2)}
        column, _ = blocks(rotated)
        # Includes genuine nonprimitive periods, odd powers, both residual
        # segments, zero residual on the P side and v>d.
        for w, v, cases in ((3, 1, ((2, 1), (2, 2))),
                            (2, 1, ((1, 1), (1, 2))),
                            (4, 2, ((3, 1), (2, 2), (2, 4)))):
            advance = primitive(table, w, v)
            C = advance(v, w)
            for a, d in cases:
                c, e = w-a, d+v
                M, p, q = layer(rectangle, a, c, d, e)
                step = advance(a, e)
                for k in (1, 2, 3, 4, 5, 6):
                    assert np.trace(powm(M, k)) == np.trace(powm(step, k))
                    count += 1
                if a-c == v and e+d == w:
                    eq(step @ step, C)
                if a == c:
                    s = Fraction(w*(d+e), w*w-v*v)
                    k = s.denominator * w
                    assert (k*s*v/w).denominator == 1
                    eq(step @ step, advance(0, d+e))
                    eq(powm(step, 2*k), powm(C, int(k*s)))
                    power_tests += 1
                    for length in (1, 2, 3, 4):
                        m = length*(d+e)//(1 if length%2 else 2)
                        if m > 6:
                            continue
                        time, shift = ((a, (m+v)//2) if length%2 else (w, v))
                        labels = words(m)
                        perm = [labels.index(tuple(p[(i-shift) % m] for i in range(m)))
                                for p in labels]
                        V = sum(column(m, l, l) for l in (0, 1))
                        assert np.trace(powm(V, time)[perm]) == np.trace(powm(M, length))
                        primary += 1
                # Test C2 using a periodic row on the original spatial circle.
                for width, height, subset in ((a, d, p), (c, e, q)):
                    row = sum(line(2*width, l, l) for l in (0, 1))
                    R = flip_matrix(width, flip)
                    O = np.kron(eye(2**width), R)
                    n = len(R)
                    swap = eye(n*n).reshape(n,n,n,n).transpose(1,0,2,3).reshape(n*n,n*n)
                    theta = np.kron(R, R) @ swap
                    D = dual(subset.reshape(-1,n,n))
                    eq(row.T, row)
                    eq(D, O @ powm(row, height) @ O)
                    eq(D @ theta, theta @ D)
                    eq(D @ swap, swap @ D)
                    H = subset.reshape(-1, n*n)
                    assert np.trace(powm(gram(H.T),2)) == np.trace(powm(row,2*height))
                    if height % 2 == 0:
                        cholesky_certificate(D, O @ powm(row, height//2) @ O, subset)
                    # Genuine half-period gluing. Swapping the reflected copies
                    # without restoring their boundary order has a different trace.
                    twisted = np.trace(swap @ powm(row, 2*height))
                    assert twisted == np.trace(theta @ D @ D)
                    A = np.kron(R, eye(n))
                    C0 = cross(D)
                    C_pt = C0.reshape(n,n,n,n).transpose(2,1,0,3).reshape(n*n,n*n)
                    eq(cross(theta @ D), A @ C_pt @ A)
                    loss = np.sum((C0-A @ C_pt @ A)**2)
                    assert loss == 2*(np.trace(D @ D)-twisted)
                    wrong += int(twisted != np.trace(swap @ D @ D))
                    twist += 1
    assert wrong
    return count, twist, wrong, power_tests, primary


def singular():
    # Signed nearest-neighbour site with rank-deficient open half-circle.
    # v_+=(1,1), v_-=(1,-1), with horizontal edge carrying the block label.
    H = matrix([[1,1],[1,-1]])
    site = {(l, r):int(l == r)*gram(vec(H[l])) for l, r in words(2)}
    _, rectangle = blocks(site)
    M, p, q = layer(rectangle, 2, 2, 2, 4)
    A = np.kron(H, H)[:,[0,3]]
    T = gram(A)
    eq(T @ T, 4*T)
    DP = dual(p)
    DQ = dual(q.reshape(-1,4,4))
    K2 = np.trace(DP.reshape((4,)*4), axis1=1, axis2=3)
    K = 4*T
    eq(K @ K, K2)
    assert np.trace(T) == 2*4
    for x in list(p)+list(q.reshape(-1,4,4)):
        eq(T @ x @ T, 16*x)
    Q = np.kron(T, T)
    eq(Q @ DQ @ Q, 256*DQ)
    # K is invertible exactly on the support. Here it equals 16 times
    # the support projection. This already gives an integer similarity.
    P0 = p.reshape(-1,16).T
    eq(gram(P0) @ vec(eye(4)), vec(K2))
    eq(gram(P0) @ vec(K), 256*vec(K))
    assert np.trace(K2) == np.trace(DP)
    assert np.sum((16*q)**2) == (vec(K).T @ DQ @ vec(K))[0,0]
    assert np.sum(M**2) <= (vec(K).T @ DQ @ vec(K))[0,0]
    return int(np.trace(T)//4), int(np.trace(DP))


def synchronization(f):
    # A rank-one horizontal-label site. For each ordered pair (a,b) there
    # are f[a,b] different labels; that many copies avoid square roots.
    n = len(f)
    maps = []
    for a in range(n):
        for b in range(n):
            maps.extend([eye(n)[:, [a]] @ eye(n)[[b]]] * f[a,b])
    assert len(maps) == np.sum(f)
    D = dual(maps)
    embed = eye(n*n)[:, [i*(n+1) for i in range(n)]]
    eq(D, embed @ f @ embed.T)
    return D, embed


def support_and_cost():
    f = matrix([[1,1,0],[1,2,1],[0,1,1]])
    D, embed = synchronization(f)
    K2 = np.trace((D @ D).reshape(3,3,3,3), axis1=1, axis2=3)
    eq(K2, np.diag([2,6,2]).astype(object))
    null = embed @ matrix([[1],[-1],[1]])
    eq(D @ null, 0*null)
    # The overlap with vec K is 2 sqrt(2) - sqrt(6), which is nonzero.
    assert 4*K2[0,0] != K2[1,1]
    count = 0
    for n, m in product(range(2, 8), range(2, 6)):
        scale = m*n
        F = scale*eye(n)+np.ones((n, n), dtype=object)
        row, diag = synchronization(F)
        swap = eye(n*n).reshape(n,n,n,n).transpose(1,0,2,3).reshape(n*n,n*n)
        eq(swap @ row, row)
        for d, e in product((2,4), repeat=2):
            DP, DQ = powm(row, d), powm(row, e)
            K2 = np.trace(DP.reshape((n,)*4), axis1=1, axis2=3)
            eq(K2, K2[0,0]*eye(n))
            C = cross(DP)
            assert all(x >= 0 for x in (K2[0,0]*eye(n*n)-C).diagonal())
            gamma = np.trace((K2[0,0]*eye(n*n)-C) @ cross(DQ))
            elementary = (K2[0,0]*(vec(eye(n)).T @ DQ @ vec(eye(n)))[0,0]
                          - np.trace(DP @ DQ))
            assert gamma == elementary
            assert Fraction(gamma, scale**(d+e)) == (n-1)*(Fraction(m+1,m)**e-1)
            count += 1
    return count



def scaled_similarity():
    # Separate algebra check. Use a nonscalar K, a nontrivial pairing of
    # Kraus labels and both residual indices. This is not a lattice model.
    f = matrix([[1519,720],[720,540]])
    embed = eye(4)[:, [0,3]]
    root = embed @ f @ embed.T
    p = []
    for i,j in words(2):
        units = ((1214,90,22,10) if i != j else ((41,30)[i]**2,))
        for m in units:
            p.append(m*eye(2)[:,[i]] @ eye(2)[[j]])
    p = matrix(p)
    dp = dual(p)
    eq(dp, root @ root)
    cholesky_certificate(dp, root, p)
    n = len(p)
    q = np.zeros((n,n,n,2,2), dtype=object)
    for a,b in product(range(n), repeat=2):
        q[(a+b+1)%n,(a+2*b)%n,b] = p[a] @ p[b]
    dq = dual(q.reshape(-1,2,2))
    eq(dq, dp @ dp)
    T = matrix([[41,0],[0,30]])
    U = matrix([[30,0],[0,41]])
    K, scale = T @ T, 41*30
    eq(T @ U, scale*eye(2))
    eq(K @ K, np.trace(dp.reshape((2,)*4), axis1=1, axis2=3))
    # A = scale * A', G = G', S = scale * S0.
    A = (U @ p @ U).reshape(n,-1).T
    assert all(x % scale == 0 for x in A.flat)
    A = A // scale
    G = (T @ q @ T).transpose(0,3,4,1,2).reshape(n,-1).T
    S = np.kron(np.kron(U,T), eye(n))
    eq(gram(A), np.diag(gram(A).diagonal()))
    assert max(gram(A).diagonal()) == scale**2
    def join(a, g):
        t = (a @ g.T).reshape(2,2,2,2,n,n)
        return t.transpose(0,2,4,3,1,5).reshape(4*n,4*n)
    M = join(p.reshape(n,-1).T,q.transpose(0,3,4,1,2).reshape(n,-1).T)
    N = join(A,G)
    eq(N @ S, scale * S @ M)
    assert np.any(S @ M != M @ S)
    bound = (vec(K).T @ dq @ vec(K))[0,0]
    assert bound == np.sum(G*G)
    loss = scale**2 * bound - np.sum(N*N)
    assert loss > 0
    assert loss == np.trace((G.T @ G) @ (scale**2*eye(n)-A.T @ A))
    return Fraction(loss, scale**2)


def projection_cost():
    # Noncommuting U and B with exact rational entries for W13.
    f = [gram(matrix([[1],[sign*4]])) for sign in (-1,1)]
    D = dual(f)
    C = cross(D)
    K2 = np.trace(D.reshape((2,)*4), axis1=1, axis2=3)
    eq(K2, 34*np.diag([1,16]).astype(object))
    B = 34*np.diag([1,4,4,16]).astype(object)
    R = np.diag([4,2,2,1]).astype(object)
    U = Fraction(1,16*34) * (R @ C @ R)
    v = np.trace((U-U @ U) @ B @ B)
    comm = U @ B-B @ U
    w = Fraction(1,2) * np.sum(comm*comm)
    assert v > 0 and w > 0 and v+w == np.trace((B-C) @ C)
    return str(v), str(w)


if __name__ == '__main__':
    print("tilings", geometry())
    print("closures, twists, wrong swaps detected, commensurate powers, original tori",
          original_circles())
    print("singular support rank and trace", singular())
    print("exact cost tests", support_and_cost())
    print("scaled similarity loss", scaled_similarity())
    print("projection and commutator", projection_cost())
