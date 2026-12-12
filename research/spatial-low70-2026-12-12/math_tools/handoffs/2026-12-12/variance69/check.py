"""Cold arithmetic and independent finite tests for the one-seam inequalities."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import cos, sin, pi, exp, sqrt, sinh, cosh, log, factorial
from cmath import exp as cexp
from random import Random


def close(a, b, eps=5e-11):
    assert abs(a-b) < eps*(1+abs(a)+abs(b)), (a, b)


def chess():
    for n in range(2, 26):
        for r in range(1, n):
            old = set(range(r))
            # Reflection through the bisector of r-1 and r. A sole opposite
            # fixed site for odd n remains a member if already occupied.
            new = {x for x in range(n)
                   if (x if 2*x < 2*r and 2*x >= 2*r-1-n
                       or 2*x > 2*r-1+n else (2*r-1-x) % n) in old}
            assert old < new and len(new) == min(n, 2*r), (n, r, new)


def rank(vertices, edges):
    parent = {x: x for x in vertices}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    value = 0
    for x, y in edges:
        a, b = find(x), find(y)
        if a != b:
            parent[a] = b
            value += 1
    return value


def geometry(L):
    vertices = list(product(*(range(a) for a in L)))
    n = len(vertices)
    edges = set(product(vertices, range(3)))

    def step(x, i):
        y = list(x)
        y[i] = (y[i]+1) % L[i]
        return tuple(y)

    def square(x, i, j):
        return {(x, i), (step(x, i), j), (step(x, j), i), (x, j)}

    def r(S):
        return rank(vertices, ((x, step(x, i)) for x, i in sorted(S)))

    root = {(x, i) for x, i in edges if not any(x[:i]) and x[i]+1 < L[i]}
    assert r(root) == len(root) == n-1
    T = {(x, 0) for x in vertices if any(x[1:]) and x[0]+1 < L[0]}
    T.update((x, i) for x, i in root if i)
    T.update((x, 1) for x in vertices if x[0] and not any(x[1:]))
    assert r(T) == r(edges-T) == len(T) == n-1

    # Every retained face in (9) is paid by a fresh private edge.
    todo = []
    for x in sorted(vertices, key=lambda x: -sum(x[1:])):
        if x[0] != L[0]-1:
            continue
        if any(x[1:]):
            j = 1 if x[1] else 2
            y = list(x)
            y[j] -= 1
            todo.append(((x, 0), square(tuple(y), 0, j)))
    for x in sorted(vertices, reverse=True):
        if x[0]+1 < L[0]:
            for j in (1, 2):
                todo.append(((step(x, 0), j), square(x, 0, j)))
    for j in reversed(range(L[2]-1)):
        x = (0, L[1]-1, j)
        todo.append(((step(x, 2), 1), square(x, 1, 2)))
    for x in sorted(vertices, reverse=True):
        if not x[0] and x[1]+1 < L[1]:
            todo.append(((step(x, 1), 2), square(x, 1, 2)))
    assert len(todo) == 2*n-2
    seen = set(root)
    for edge, face in todo:
        assert edge in face and edge not in seen
        assert not (face & (seen-root))
        seen.add(edge)
    assert len(edges-seen) == 3

    q = sum(n//k for k in L)
    open_edges = {(x, i) for x, i in edges if x[i]+1 < L[i]}
    assert q == len(edges-open_edges)
    rng = Random(941)
    for S in [T, set(), edges] + [{e for e in sorted(edges) if rng.randrange(2)}
                                  for _ in range(9)]:
        b = r(S)+r(edges-S)-r(edges)
        assert b >= 0
        assert b == len(edges)-r(edges)-sum(len(J)-r(J) for J in (S, edges-S))
        totals = [0]*(1+max(L).bit_length())
        N = 0
        for J in (S, edges-S):
            used = set()
            par = {x: x for x in vertices}

            def find(z):
                while par[z] != z:
                    z = par[z]
                return z

            for k in range(1, len(totals)):
                for x, i in sorted((J & open_edges)-used):
                    y = step(x, i)
                    if (x[i] >> k) != (y[i] >> k):
                        continue
                    used.add((x, i))
                    totals[k] += 1
                    a, c = find(x), find(y)
                    if a != c:
                        par[a] = c
                    else:
                        N += 1
            assert used == (J & open_edges)
        assert 2*n+1-b-q <= N <= 2*n+1-b
        assert all(totals[k]*2**(k-1) <= 3*n for k in range(1, len(totals)))


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def power(A, n):
    out = [[int(i == j) for i in range(len(A))] for j in range(len(A))]
    for _ in range(n):
        out = mul(A, out)
    return out


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def z2():
    # Open two-square graph. Abelian Peter-Weyl labels are binary cycles.
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (2, 4), (4, 5), (5, 3)]
    f, g = 15, 116
    t = F(1, 4)
    masks = [0, f, g, f ^ g]
    M = {0: F(1), f: t, g: t, f ^ g: t*t}
    root_k = [F(1, 2)**x.bit_count() for x in masks]
    B = [[root_k[i]*root_k[j]*M[x ^ y] for j, y in enumerate(masks)]
         for i, x in enumerate(masks)]

    def ranks(S):
        data = [e for i, e in enumerate(edges) if (S >> i) & 1]
        return len(data)-rank(range(6), data)

    for n in (1, 2, 3, 7):
        A = power(B, n)
        Z = tr(A)
        u = [sum(A[i][i] for i, x in enumerate(masks) if not (x & S))/Z
             for S in range(128)]
        for S in range(128):
            assert u[S] <= u[-1]*(1+t)**ranks(127 ^ S)
            assert all(u[S] <= u[S ^ (1 << i)] for i in range(7) if S >> i & 1)
            W = {}
            diag = {}
            for i, x in enumerate(masks):
                for j, y in enumerate(masks):
                    if (x ^ y) & ~S:
                        continue
                    a, b = x & S, y & S
                    w = A[i][j]/Z
                    W[a, b] = W.get((a, b), 0)+w*2**(a.bit_count()+b.bit_count())
                    if a == b:
                        diag[a] = diag.get(a, 0)+w
            assert W[0, 0] == u[S]
            if ranks(S) == 0:
                assert all(a == b for a, b in W)
                assert max(diag.values()) == u[S]
            if S in [3, 7, 15, 51, 76, 115, 127]:
                states = [a for a in range(128) if a & ~S == 0]
                for a, b in product(states, repeat=2):
                    assert sum(w*(-1 if ((x & a).bit_count()+(y & b).bit_count()) % 2 else 1)
                               for (x, y), w in W.items()) >= 0
    for ell in (1, 2, 3):
        C = power(B, ell)
        for r in (1, 2, 4):
            A = power(C, r)
            Z = tr(A)
            for mask in range(16):
                keep = [(mask >> i) & 1 for i in range(4)]
                X = [[v*keep[i]*keep[j] for j, v in enumerate(row)]
                     for i, row in enumerate(C)]
                v = 1-sum(A[i][i]*keep[i] for i in range(4))/Z
                loss = 1-tr(power(X, r))/Z
                assert v <= loss <= r*v

    # Three rank-one real projections can have a negative cyclic product.
    U = [(1, 0), (1, 2), (1, -2)]
    P = [[[F(a*b, x*x+y*y) for a in (x, y)] for b in (x, y)] for x, y in U]
    assert all(mul(a, a) == a for a in P)
    assert tr(mul(mul(*P[:2]), P[2])) == F(-3, 25)


def characters():
    for beta in (0.87, 2.299188, 3.0):
        for r in (0.05, 0.7, 1.1):
            # Decompose powers of the fundamental character, not Bessel ratios.
            N = 86
            coeffs = [0.]*(N+1)
            counts = [1]
            for m in range(N+1):
                cm = (beta/2)**m/factorial(m)
                for j, val in enumerate(counts):
                    coeffs[j] += val*cm
                new = [0]*(m+2)
                for j, val in enumerate(counts):
                    if j:
                        new[j-1] += val
                    new[j+1] += val
                counts = new
            a = [sinh((j+1)*r)/((j+1)*sinh(r)) for j in range(N+1)]
            for j in range(N+1):
                assert a[j]+1e-12 >= cosh(r*sqrt(j*(j+2)/3))
            for theta in (.11, .5, 1., 1.8, 2.5, 3.):
                val = sum(u*v*sin((j+1)*theta)/sin(theta)
                          for j, (u, v) in enumerate(zip(coeffs, a)))
                x = beta*sinh(r)*sin(theta)
                target = exp(beta*cosh(r)*cos(theta))*sin(x)/x
                close(val, target)
                assert abs(val) < exp(beta*(cosh(r)-1+cos(theta)))+1e-11


@lru_cache(None)
def moment(i, j, a, b, c):
    if min(i, j) < 0:
        return F(0)
    if i:
        return (i-1)*a*moment(i-2, j, a, b, c)+j*c*moment(i-1, j-1, a, b, c)
    if j:
        return (j-1)*b*moment(0, j-2, a, b, c)
    return F(1)


def casimir():
    # Compare Laplace derivatives with the dual Gaussian moments in one color.
    H = [{0: 1}]
    for k in range(4):
        new = {}
        for j, val in H[-1].items():
            for degree, coeff in [(j, 1+2*j), (j+2, -1), (j-2, -j*(j-1))]:
                if coeff:
                    new[degree] = new.get(degree, 0)+coeff*val
        H.append(new)
    for a, b, c in [(F(2, 7), F(5, 8), F(1, 5)), (F(1, 2), F(1, 2), F(-1, 7))]:
        for k, l in product(range(5), repeat=2):
            lhs = sum(x*y*moment(i, j, a, b, c)
                      for i, x in H[k].items() for j, y in H[l].items())
            assert lhs == moment(2*k, 2*l, 1-a, 1-b, -c)

    n = 8
    diag = 0
    shift = 0
    for k in product(range(n), repeat=4):
        D = [cexp(2j*pi*m/n)-1 for m in k]
        norm = sum(abs(x)**2 for x in D)
        P = (abs(D[0])**2+abs(D[1])**2)/norm if norm else 0
        diag += P/n**4
        shift += P*cos(3*2*pi*k[0]/n)/n**4
        if norm:
            Z = sum(abs(x)**2 for x in D[1:])
            for i in (1, 2, 3):
                prod = sum(((Z if i == j else 0)-D[i]*D[j].conjugate())*D[j]
                           for j in (1, 2, 3))
                close(prod, 0)
    close(diag, (1-n**-4)/2)
    assert shift < 0
    # SU(2) density and entropy constants in (47)-(49) with a direct radial sum.
    for beta in (300., 2000.):
        mass = second = ent = 0.
        for r in range(1, int(10*sqrt(beta))):
            x = r/sqrt(beta)
            p = 4/sqrt(pi)*x*x*exp(-x*x)/sqrt(beta)
            mass += p
            second += p*x*x
            ent -= p*log(p/(r*r))
        close(mass, 1)
        close(second, 1.5)
        close(ent, 1.5*log(beta)-log(4/sqrt(pi))+1.5)
        close(4/sqrt(pi), (4*pi)**1.5/(2*pi*pi))


def run():
    if not __debug__:
        raise RuntimeError('Enable assertions for this replay.')
    chess()
    for L in [(3, 3, 3), (4, 3, 5), (5, 7, 3), (8, 4, 6), (9, 5, 4)]:
        geometry(L)
    print('reflections, axial faces, two forests and dyadic cycles passed')
    z2()
    print('one-seam rank, conditional rows and all 144 compressed traces passed')
    characters()
    casimir()
    print('SU2 rotated characters, dual moments, transverse projector and radial units passed')
    print('variance69 checks passed')


if __name__ == '__main__':
    run()
