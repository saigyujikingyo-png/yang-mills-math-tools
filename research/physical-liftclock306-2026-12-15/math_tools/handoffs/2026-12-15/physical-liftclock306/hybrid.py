"""Exact scale and compression checks for the two gauge cutoffs. No file I/O."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod


def scales():
    # Quarter-octave offsets near each integer scale are represented by
    # non-dyadic axis lengths.  The long axis needs no further truncation.
    count = 0
    for k in (3, 4, 6, 8, 11, 16, 23):
        r = 2**k
        sizes = [1, 2, 3, 7, 8, 9, 13, 17, r//3, r//2+1, r, r+5]
        for axes in combinations_with_replacement(sorted(set(sizes)), 3):
            grid = [2**i for i in range(k + 1)]
            v = {u: u*prod(min(c, u) for c in axes) for u in grid}
            a = F(min(axes[0], r), 8)
            cap = max(1, a)
            L = 1+k
            R = 1+F(L*r*r, v[r])
            assert v[r] <= 8*a*r**3
            assert sum(F(u*u, v[u]) for u in grid) <= 2*R
            assert sum(F(u**4, v[u]) for u in grid) <= L*F(r**4, v[r])
            assert v[r]*R*(R+L) <= 12*L*r**4
            # Y9, squared Hilbert--Schmidt norms add for disjoint left
            # and right spectral bands. This also checks the s,t powers.
            total = sum(F(s**4*t**2, v[max(s, t)])
                        for s in grid if s <= cap for t in grid)
            assert total <= 16*cap*r
            # Y12, trace-class pairing with both dyadic indices retained.
            bands = [s for s in grid if s*4 >= cap]
            dual = sum(F(s*s*t, v[max(s, t)]) for s in bands for t in grid)
            single = sum(F(u**3, v[u]) for u in bands)
            assert dual <= 4*single
            assert single <= L*(4/a + F(r**3, v[r]))
            assert v[r]*dual <= 140*L*r**3
            count += 1
    # A divergent diagonal and a non-summable dyadic plateau.
    n, r = 8, 2**20
    assert F(r*r, n**3*r) == 2048
    assert all(F(u**3, n*u**3) == F(1, n) for u in (2**i for i in range(3, 21)))
    print("Y2, Y3, Y9, Y12: exact geometries", count)


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def tr(A):
    return [list(row) for row in zip(*A, strict=True)]


def cat(*As):
    return [sum(rows, []) for rows in zip(*As, strict=True)]


def mul(A, *Bs):
    for B in Bs:
        assert len(A[0]) == len(B)
        columns = tr(B)
        A = [[sum(x*y for x, y in zip(row, col, strict=True))
              for col in columns] for row in A]
    return A


def add(A, B, sign=1):
    return [[x+sign*y for x, y in zip(a, b, strict=True)]
            for a, b in zip(A, B, strict=True)]


def diag(vals):
    return [[F(x) if i == j else F(0) for j in range(len(vals))]
            for i, x in enumerate(vals)]


def rot(n, i, j, t):
    M = eye(n)
    M[i][i] = M[j][j] = (1-t*t)/(1+t*t)
    M[i][j] = 2*t/(1+t*t)
    M[j][i] = -M[i][j]
    return M


def elim(A):
    n, m = len(A), len(A[0])
    X = cat(A, eye(n))
    row, d = 0, F(1)
    for col in range(m):
        pivot = next((i for i in range(row, n) if X[i][col]), None)
        if pivot is None:
            continue
        if pivot != row:
            X[row], X[pivot] = X[pivot], X[row]
            d = -d
        p = X[row][col]
        d *= p
        X[row] = [x/p for x in X[row]]
        for i in range(n):
            if i != row and X[i][col]:
                c = X[i][col]
                X[i] = [x-c*y for x, y in zip(X[i], X[row], strict=True)]
        row += 1
    return row, d if row == n == m else 0, [line[m:] for line in X]


def rank(A):
    return elim(A)[0]


def det(A):
    assert len(A) == len(A[0])
    return elim(A)[1]


def inv(A):
    _, d, X = elim(A)
    assert d
    return X


def volume2(A):
    return det(mul(tr(A), A))


def compression():
    # A rational rectangular model, not a Wilson sample. Low point modes
    # are mixed with high ones. Both cutoffs have transition eigenvalues.
    r, a, h = 64, 2, F(1, 2**20)
    p, e = 6, 10
    sig = [0, F(1, 2*r), F(3, 2*r), F(2, r), F(3, 4), 2]
    low = sum(x < F(2, r) for x in sig)
    U = mul(rot(e, 1, 6, h), rot(e, 4, 8, 2*h))
    V = mul(rot(p, 2, 4, 3*h), rot(p, 1, 3, -h))
    D0 = mul(tr(eye(e)[:p]), diag(sig))
    D = mul(U, D0, tr(V))
    Delta = mul(tr(D), D)
    P, H = tr(eye(p)[low:]), tr(eye(e)[low:p])
    S = mul(rot(e, 1, 6, h), rot(e, 2, 7, 2*h))
    T, Tlo = tr(tr(S)[6:9]), tr(tr(S)[:3]+tr(S)[9:])
    assert cat(T, Tlo, H) and rank(mul(tr(H), T)) == 0
    assert 0 < rank(mul(tr(D0), T)) <= low
    W = mul(rot(e, 4, 8, -h), rot(e, 3, 6, h), diag([1-h*h]*e))
    B = mul(tr(T), rot(e, 2, 6, -h), rot(e, 5, 7, h))
    assert rank(mul(B, D)) > 0
    DP = mul(D, P)
    C = mul(tr(DP), DP)
    LP = mul(P, inv(C), tr(DP))
    Pi = mul(D, LP)
    assert mul(Pi, Pi) == Pi == tr(Pi)
    assert rank(add(mul(Delta, P), mul(P, C), -1)) > 0

    def cutoff(s):
        def weight(x):
            y = (s*x)**2
            # Only values on a finite spectrum enter these identities.
            return 0 if y <= 1 else min(1, (y-1)/3)/(x*x)
        return mul(V, diag([weight(x) for x in sig]), tr(V))
    Fr, Fa = cutoff(r), cutoff(a)
    Lr, La = mul(Fr, tr(D)), mul(Fa, tr(D))
    f = add(Fr, Fa, -1)
    assert rank(La) > 0 and rank(add(Lr, La, -1)) > 0
    assert rank(add(Lr, LP, -1)) <= low+sum(0 < x < F(2, r) for x in sig)
    lhs = mul(tr(P), Delta, add(Lr, LP, -1))
    rhs = mul(tr(P), add(mul(Delta, Fr), eye(p), -1), tr(D))
    assert lhs == rhs
    WT = mul(W, T)
    J = cat(WT, DP)
    Jp = cat(mul(add(eye(e), Pi, -1), WT), DP)
    w = abs(det(W)*det(mul(tr(H), inv(W), DP)))
    assert w == abs(det(cat(J, mul(W, Tlo))))
    assert volume2(Jp) == volume2(J) >= w*w > 0
    assert rank(mul(tr(DP), tr(tr(Jp)[:3]))) == 0
    Yp = mul(B, add(eye(e), Pi, -1), WT)
    Stack = B+tr(DP)
    assert abs(det(mul(Stack, Jp))) == abs(det(Yp))*det(C) > 0
    K = mul(B, add(eye(e), mul(D, La), -1), WT)
    Zlow = mul(B, D, add(mul(add(Lr, LP, -1), WT),
                           mul(f, tr(D0), T), -1), inv(K))
    E1 = mul(add(mul(tr(D), W), tr(D0), -1), T)
    Zmid = mul(B, D, f, E1, inv(K))
    assert rank(Zlow) and rank(Zmid)
    assert mul(Yp, inv(K)) == add(add(eye(3), Zlow), Zmid, -1)
    # Even for this small example using an uncompressed inverse fails.
    wrong = mul(tr(P), V, diag([1/(x*x) if x else 0 for x in sig]), tr(V), P)
    assert wrong != inv(C)
    print("Y11, Y12: rational compression, shear, volume, rank and signs passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    scales()
    compression()
