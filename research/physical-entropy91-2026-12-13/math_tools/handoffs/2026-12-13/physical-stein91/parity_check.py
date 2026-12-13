"""Independent finite elimination for the signed Walsh and slab inequalities."""
from fractions import Fraction as F
from math import log, prod
from random import Random
import numpy as np

rng = Random(921567)


def parity(x):
    return x.bit_count() % 2


def bits(mask):
    while mask:
        b = mask & -mask
        mask ^= b
        yield b


def gf2(rows, interior, rhs):
    """Bit elimination with one right-hand column."""
    piv = {}
    for row, c in zip(rows, rhs):
        x = row & interior
        while x:
            b = x & -x
            if b not in piv:
                piv[b] = (x, c)
                break
            z, d = piv[b]
            x ^= z
            c ^= d
        else:
            if c:
                return 0
    return 1 << (interior.bit_count() - len(piv))


def count_spin(edges, neg, weights, boundary, ni=3):
    total = 0
    for k in range(1 << ni):
        x = boundary | k << 2
        total += prod(w if parity(edge & x) == t else 1
                      for edge, t, w in zip(edges, neg, weights))
    return total


def cost(edges, weights, left, right, inside):
    def dfs(bit, iv, ev):
        y = 0
        for k in bits(ev):
            j = k.bit_length() - 1
            S = edges[j]
            if bit & S:
                if S & right:
                    y += log(weights[j])
                else:
                    a = (weights[j]-1) / (weights[j]+1)
                    y += a * sum(dfs(b, iv ^ b, ev ^ k) for b in bits(iv & S))
        return y
    return sum(dfs(i, inside, (1 << len(edges))-1) for i in bits(left))


def one_signed(edges, neg, weights, boundary):
    left, inside, right = 3, 28, 96
    zero = [0] * len(edges)
    den = count_spin(edges, neg, weights, boundary)
    num = count_spin(edges, neg, weights, boundary ^ right)
    d0 = count_spin(edges, zero, weights, 0)
    n0 = count_spin(edges, zero, weights, right)
    active = total = fer = un = z0 = z1 = 0
    for pat in range(1 << len(edges)):
        ids = [i.bit_length()-1 for i in bits(pat)]
        sel = [edges[j] for j in ids]
        shift = [neg[j] ^ parity(boundary & edges[j]) for j in ids]
        a = prod(weights[j]-1 for j in ids)
        b = gf2(sel, inside, shift)
        plain = gf2(sel, inside, [0] * len(sel))
        succ = bool(gf2(sel, inside, [parity(row & right) for row in sel]))
        if succ:
            active += a * b
            fer += a * plain
        total += a * b
        un += a * plain
        # Independent expansion of the ferromagnetic correlation.
        zz = 0
        for x in sel:
            zz ^= x
        if not (zz & inside):
            t = prod(F(weights[j]-1, weights[j]+1) for j in ids)
            if parity(zz & left):
                z1 += t
            else:
                z0 += t
    assert den == total and d0 == un and n0 == fer
    assert active <= min(den, num)
    assert active * d0 >= n0 * den
    assert F(n0, d0) == (z0-z1)/(z0+z1)
    assert abs(log(num/den)) <= cost(edges, weights, left, right, inside) + 1e-12
    return int(den != num), int(active * d0 > n0 * den)


def hypergraphs():
    options = [i for i in range(1, 128) if parity(i) == 0 and i.bit_count() <= 4]
    n1 = n2 = n3 = 0
    for j in range(72):
        k = 5 + j % 7
        edges = [rng.choice(options) for _ in range(k)]
        neg = [rng.randrange(2) for _ in range(k)]
        weights = [rng.randrange(2, 9) for _ in range(k)]
        x = rng.randrange(128) & 99
        a, b = one_signed(edges, neg, weights, x)
        n1 += a
        n2 += b
        n3 += 1 << k
    assert n1 > 20 and n2 > 5
    assert gf2([1 | 32 | 4 | 8], 28, [1]) > 0
    assert gf2([1 | 4, 4 | 32], 28, [0, 1]) == 0
    return n3


def diff(f, i):
    idx = np.arange(len(f)) ^ (1 << i)
    return f - f[idx]


def mixed(f, n):
    m = np.array([[max(abs(diff(diff(f, i), j))) / 4 for j in range(n)]
                  for i in range(n)])
    np.fill_diagonal(m, 0)
    return m


def grad(f, n):
    return np.array([max(abs(diff(f-f[::-1], i))) for i in range(n)])


def slab():
    """Test asymmetric left/right gauges, interactions through order six."""
    g = np.random.default_rng(3075)
    n = 3
    ntest = 0
    k = 2 ** n
    for _ in range(120):
        a = g.normal(size=k**2)
        a = (a + a[::-1]) / 100
        f = g.normal(size=k) / 100 + np.arange(k) * .3
        M = a.reshape(k, k)
        B = mixed(a, 2*n)
        R = B[:n, :n]
        L = B[n:, n:]
        J = B[n:, :n]
        C = mixed(f, n)
        D = np.tanh(C+L)
        assert np.linalg.eigvalsh(D)[-1] < 1
        Q = np.linalg.solve(np.eye(n) - D, np.tanh(J))
        out = np.log(np.exp(f) @ np.exp(M))
        assert np.all(grad(out, n) <= Q.T @ grad(f, n) + 2e-13)
        assert np.all(mixed(out, n) <= R + J.T @ Q + 2e-13)
        assert np.all(grad(M[3], n) <= 4 * J.sum(axis=0) + 2e-13)
        # An exact even transfer may have negative eigenvalues.
        M = np.exp((M + M.T) / 2)
        y = np.linalg.matrix_power(M, 10)
        assert np.all(y > 0)
        ntest += 1
    # A diagonal independent test where the contraction ratio is exact.
    for m in (1, 1000, 10**6, 10**10):
        for j in (.1, 1., 2.4):
            q = np.tanh(j)
            c = int(np.ceil(np.log(10*m)/(-np.log(q))))
            for e in (c, c+1):
                exact = 2*m*np.arctanh(q**e)
                assert exact <= 2*m*j*q**(e-1) + 1e-10
    return ntest


def test():
    print("Parity", hypergraphs(), "activation sets, local slab contractions", slab())


if __name__ == "__main__":
    test()

