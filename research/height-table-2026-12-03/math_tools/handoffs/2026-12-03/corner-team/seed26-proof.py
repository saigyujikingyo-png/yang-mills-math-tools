"""Independent exact arithmetic for seed26-proof.md. Standard library, no writes."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def tr(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, s)) for s in tr(b)] for r in a]


def det(a):
    a = [list(r) for r in a]
    d = F(1)
    for i in range(len(a)):
        j = next((r for r in range(i, len(a)) if a[r][i]), None)
        if j is None:
            return F(0)
        if i != j:
            a[i], a[j] = a[j], a[i]
            d = -d
        d *= a[i][i]
        for j in range(i+1, len(a)):
            c = a[j][i]/a[i][i]
            a[j] = [x-c*y for x, y in zip(a[j], a[i])]
    return d


def inv(a):
    n = len(a)
    b = [r[:] + [F(i == j) for j in range(n)] for i, r in enumerate(a)]
    for i in range(n):
        b[i] = [x/b[i][i] for x in b[i]]
        for j in range(n):
            if j != i:
                b[j] = [u-b[j][i]*v for u, v in zip(b[j], b[i])]
    return [r[n:] for r in b]


def block(c, u, t, shift=0):
    return [[c[i+j+shift] for j in t] for i in u]


def norm2(v, a):
    return mul(mul([v], a), tr([v]))[0][0]


def inertia(c, t, z):
    # Only used away from zeros of all leading minors.
    a = [[c[i+j+1]-z*c[i+j] for j in t] for i in t]
    seq = [det([r[:n] for r in a[:n]]) for n in range(1, len(t)+1)]
    if not all(seq):
        return None
    return sum(x*y > 0 for x, y in zip([1]+seq, seq))


def table(c, T):
    # Monic orthogonal polynomials. Their norms are kept as separate weights.
    B, cost, at0 = [], [], []
    for i in range(T+1):
        lo = range(i)
        a = [-x for x in mul([c[i:i+i]], inv(block(c, lo, lo)))[0]] if i else []
        a.append(F(1))
        at0.append(a[0])
        m = [sum(x*c[j+r] for r, x in enumerate(a)) for j in range(T+1)]
        cost.append(m[i])
        B.append([x/m[i] for x in m])
        assert (-1)**i*at0[-1] > 0
    counts = [0, 0, 0]
    for k in range(1, 5):
        lo = range(k)
        M = block(c, lo, lo)
        ker = [q/d for q, d in zip(at0[:k], cost[:k])]
        K = inv(M)[0][0]
        assert K == sum(x*y for x, y in zip(ker, at0))
        prev = {}
        for t in combinations(range(T+1), k):
            b = [[r[j] for j in t] for r in B]
            R = mul(b[k:], inv(b[:k]))
            S = [[(-1)**(k-1-j)*x for j, x in enumerate(r)] for r in R]
            assert all(x >= 0 for r in S for x in r)
            H = block(c, lo, t)
            A = block(c, t, t)
            coeff = tr(inv(H))[0]
            # Compare the original blind vector with its orthogonal graph.
            blind = K/norm2(coeff, A)
            tail = sum(d*sum(x*y for x, y in zip(r, ker))**2
                       for r, d in zip(R, cost[k:]))
            assert blind == K/(K+tail)
            assert 0 < blind <= 1
            probes = [inertia(c, t, F(i, 13)) for i in range(1, 27, 2)]
            for j in lo:
                if t[j] == (t[j-1]+1 if j else 0):
                    continue
                old = t[:j]+(t[j]-1,)+t[j+1:]
                prior, gain, signs = prev[old]
                assert all(x >= y for r, s in zip(S, prior) for x, y in zip(r, s))
                assert blind <= gain
                for x, y in zip(probes, signs):
                    if x is not None and y is not None:
                        assert x >= y
                        counts[2] += 1
                counts[1] += 1
            prev[t] = S, blind, probes
            counts[0] += 1
    return counts


def cross(c, T):
    checks = 0
    for k in range(1, 5):
        lo = range(k)
        norms = []
        for r in range(2*(T-k+1)+1):
            m = inv(block(c, lo, lo, r))
            # Lower estimate on the inverse norm is enough for this check.
            norms.append(max(abs(x) for row in m for x in row))
        for u, t in product(combinations(range(T+1), k), repeat=2):
            h = inv(block(c, u, t))
            for j, i in product(lo, repeat=2):
                assert abs(h[j][i]) <= k*norms[u[i]-i+t[j]-j]
                checks += 1
    return checks


def controls():
    # Uniform [0,1]. Neither ordinary Gram nor loss Gram is Loewner monotone.
    c = [F(1, i+1) for i in range(12)]
    for w in (c, [x-y for x, y in zip(c, c[1:])]):
        a, b = (block(w, t, t) for t in ((0, 2), (1, 2)))
        assert det([[x-y for x, y in zip(r, s)] for r, s in zip(a, b)]) < 0
    for D in (0, 1, 5, 90, 1000):
        v = [F(-D-2), F(D+3)]
        assert sum(x*F(1, D+i+2) for i, x in enumerate(v)) == 0
        assert sum(x*F(1, D+i+1) for i, x in enumerate(v)) == -F(1, (D+1)*(D+2))
        a = [[F(1, 2*D+i+j+1) for j in range(2)] for i in range(2)]
        assert norm2(v, a) == F(D*D+2*D+3, (D+1)*(2*D+1)*(2*D+3))
        assert F(comb(2*D+6, 6), comb(2*D+7, 6)) == 1-F(6, 2*D+7)


if __name__ == "__main__":
    controls()
    for upper in (1, 2):
        T = 6
        c = [F(upper**j, j+1) for j in range(2*T+2)]
        print("uniform", upper, "tables, moves, inertia, inverse entries",
              *table(c, T), cross(c, 5))
    c = [sum(F(i, 7)**j*F(i+1, 29) for i in range(8)) for j in range(14)]
    print("atoms incl. zero, tables, moves, inertia, inverse entries",
          *table(c, 6), cross(c, 5))
