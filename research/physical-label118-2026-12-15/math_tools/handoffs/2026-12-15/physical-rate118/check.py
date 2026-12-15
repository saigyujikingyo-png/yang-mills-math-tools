"""Independent finite checks for R1–R23 and the isospectral pair. Standard library only."""

from fractions import Fraction
from itertools import combinations
from math import asin, atan2, cos, exp, fsum, log, pi, sin, sqrt
from random import Random

RNG = Random(118310)
TOL = 3e-8


def check_near(x, y, tol=TOL):
    assert abs(x-y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transpose(a):
    return list(map(list, zip(*a)))


def product(a, b):
    v = transpose(b)
    return [[dot(x, y) for y in v] for x in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def scale(a, c):
    return [[c*x for x in row] for row in a]


def diff(a, b):
    return [[x-y for x, y in zip(u, v)] for u, v in zip(a, b)]


def hs2(a):
    return sum(dot(row, row) for row in a)


def sym_eigen(a):
    """Jacobi rotations. The second returned object lists unit eigenvectors by row."""
    n = len(a)
    v = eye(n)
    h = [row[:] for row in a]
    for _ in range(80):
        changes = 0
        for i, j in combinations(range(n), 2):
            x, y, z = h[i][i], h[i][j], h[j][j]
            if abs(y) <= 2e-14 * (1 + abs(x) + abs(z)):
                continue
            changes += 1
            theta = atan2(2*y, z-x) / 2
            c, s = cos(theta), sin(theta)
            h[i][i] = x*c*c - 2*y*s*c + z*s*s
            h[j][j] = x*s*s + 2*y*s*c + z*c*c
            h[i][j] = h[j][i] = 0.0
            for k in range(n):
                if k != i and k != j:
                    p, q = h[i][k], h[j][k]
                    h[k][i] = h[i][k] = p*c - q*s
                    h[k][j] = h[j][k] = p*s + q*c
                p, q = v[i][k], v[j][k]
                v[i][k], v[j][k] = p*c - q*s, p*s + q*c
        if not changes:
            break
    else:
        raise AssertionError("Jacobi did not converge")
    idx = sorted(range(n), key=lambda i: -h[i][i])
    return [h[i][i] for i in idx], [v[i] for i in idx]


def psi(t):
    t = max(-1.0, min(1.0, t))
    return (2/pi) * (sqrt(1-t*t) + t*asin(t) - 1)


def projector(v):
    return product(transpose(v), v)


def geometry(p):
    n = len(p)
    l = [max(0.0, p[i][i]) for i in range(n)]
    t = [[max(-1.0, min(1.0, x/sqrt(l[i]*l[j]))) if l[i]*l[j] else 0.0
          for j, x in enumerate(row)] for i, row in enumerate(p)]
    d = [sum(w*z*z*(1-z) for w, z in zip(l, row)) for row in t]
    T = dot(l, d)
    cov = [[sqrt(l[i]*l[j])*psi(x) for j, x in enumerate(row)] for i, row in enumerate(t)]
    residual = psi(1) * sum(l) - sum(dot(x, y) for x, y in zip(p, cov))
    assert residual + TOL >= psi(1)*T/2
    for x, w in zip(cov, l):
        assert dot(x, map(sqrt, l)) <= psi(1)*sqrt(w) + TOL
    return l, t, d, T, residual


def take_half(items, l):
    assert sum(l[i] for i in items) >= .5-TOL
    for i in items:
        if l[i] >= .5:
            items.remove(i)
            return [i]
    group = []
    while sum(l[i] for i in group) < .5-TOL:
        group.append(items.pop())
    return group


def balance(l, groups, m):
    def mass(g):
        return sum(l[j] for j in g)

    groups = [g[:] for g in groups if mass(g) >= .5][:m]
    pool = sorted(set(range(len(l))).difference(i for g in groups for i in g))
    for k, g in enumerate(groups):
        if mass(pool) >= m-len(groups)-TOL:
            break
        if mass(g) > 1:
            groups[k] = take_half(g, l)
            pool.extend(g)
    while len(groups) < m:
        groups.append(take_half(pool, l))
    for i in pool:
        min(groups, key=mass).append(i)
    assert all(.5-TOL <= mass(g) <= 2+TOL for g in groups)
    assert sorted(i for g in groups for i in g) == list(range(len(l)))
    return groups


def round_projection(p, m):
    l, t, d, T, _ = geometry(p)
    groups = []
    for i, e in enumerate(d):
        if e > 1/2048 or not l[i]:
            continue
        for g in groups:
            if t[g[0]][i] >= 7/8:
                assert min(t[j][i] for j in g) >= 7/8-TOL
                g.append(i)
                break
            assert abs(t[g[0]][i]) <= .25+TOL
        else:
            groups.append([i])
    q = [sum(l[i] for i in g) for g in groups]
    assert sum(w*abs(w-1) for w in q) <= 2054*T + TOL
    groups = balance(l, groups, m)
    u = [[0.0]*m for _ in l]
    labels = [None]*len(l)
    for k, g in enumerate(groups):
        w = sum(l[i] for i in g)
        for i in g:
            u[i][k], labels[i] = sqrt(l[i]/w), k
    R = product(u, transpose(u))
    err2 = hs2(diff(p, R))
    assert T <= 10*err2 + TOL
    assert err2 <= 1e6*T + TOL
    return u, labels, T


def table_test(b):
    S = hs2(b)
    a = product(b, transpose(b))
    X = S*S/hs2(a)
    W = scale(b, sqrt(X/S))
    u, left = sym_eigen(scale(a, X/S))
    V = fsum(max(0, z)*(z-1)**2 for z in u)
    m = sum(z >= .25 for z in u)
    right = [[dot(v, col)/sqrt(z) for col in transpose(W)]
             for v, z in zip(left[:m], u[:m])]
    A = product(transpose(left[:m]), right)
    check_near(hs2(A), m)
    assert abs(m-X) + hs2(diff(W, A)) + abs(sum(log(z)/2 for z in u[:m])) <= 50*V + TOL
    P, Q = projector(left[:m]), projector(right)
    ux, lx, tx = round_projection(P, m)
    uy, ly, ty = round_projection(Q, m)
    C = product(product(transpose(ux), W), uy)
    Xp = hs2(C)
    r = [dot(row, row) for row in C]
    s = [dot(row, row) for row in transpose(C)]
    d = [w*w-sum(x**4 for x in row) for row, w in zip(C, r)]
    assert hs2(product(C, transpose(C))) <= X+TOL
    assert max(sum((x-1)**2 for x in r), sum((x-1)**2 for x in s), sum(d)) <= m+X-2*Xp+TOL
    match = {}
    for i in range(m):
        if .75 <= r[i] <= 1.25 and d[i] <= 1/32:
            j = max(range(m), key=C[i].__getitem__)
            assert C[i][j]**2 > 2/3
            if .75 <= s[j] <= 1.25:
                assert j not in match.values()
                match[i] = j
    match.update(zip(sorted(set(range(m))-match.keys()),
                     sorted(set(range(m))-set(match.values()))))
    mismatch = sum(x*x for i, row in enumerate(W)
                   for j, x in enumerate(row) if match[lx[i]] != ly[j])
    assert mismatch <= X-sum(C[i][match[i]]**2 for i in range(m))+TOL
    assert mismatch <= 1e8*(V+tx+ty) + TOL
    for h, labels in [(W, lx), (transpose(W), ly)]:
        weights = [sum(dot(row, row) for row, k in zip(h, labels) if k == t)
                   for t in range(m)]
        assert min(weights) >= .125 - TOL
        assert max(weights) <= 4 + 3*V + TOL
    for col in [ly, [0]*len(ly)]:
        D = [[z if lx[i] == col[j] else 0 for j, z in enumerate(row)]
             for i, row in enumerate(A)]
        eta = hs2(diff(A, D))
        assert m-hs2(product(D, transpose(D))) <= 6*eta + TOL
    # A disjoint positive isometry that divides each alphabet atom into two.
    J = [[(.8 if i%2 else .6) if i//2 == j else 0.0 for j in range(len(P))]
         for i in range(2*len(P))]
    JPJ = product(product(J, P), transpose(J))
    check_near(geometry(JPJ)[3], tx)
    delta = RNG.random()*.5
    K = [[(cos(delta) if i%2 else sin(delta)) if i//2 == j else 0.0
          for j in range(len(P))] for i in range(2*len(P))]
    KP = product(product(K, P), transpose(K))
    assert abs(sqrt(2*tx)-sqrt(2*geometry(KP)[3])) <= 6*sqrt(hs2(diff(JPJ, KP)))+TOL
    if len(P) == len(Q):
        assert abs(sqrt(2*tx)-sqrt(2*ty)) <= 6*sqrt(hs2(diff(P, Q)))+TOL
    return X, V


def random_tests():
    balance([.7, .7, .6], [[0], [1], [2]], 2)
    balance([.7, .55, .75, .5, .5], [[0, 1], [2, 3]], 3)
    balance([.45, .45, .1, .8, .2], [[0], [1]], 2)
    for step in range(160):
        n, m = RNG.randrange(3, 13), RNG.randrange(3, 14)
        k = RNG.randint(1, min(n, m))
        left = [RNG.uniform(.2, 1) for _ in range(n)]
        right = [RNG.uniform(.2, 1) for _ in range(m)]
        def unit(x):
            return [z/sqrt(sum(w*w for j, w in enumerate(x) if j%k == i%k))
                    for i, z in enumerate(x)]
        x, y = unit(left), unit(right)
        noise = [0, .0002, .01, .1, 1][step%5]
        a = [[int((i-j)%k == 0)*v*w + noise*RNG.random()
              for j, w in enumerate(y)] for i, v in enumerate(x)]
        X, V = table_test(a)
        if noise == 0:
            check_near(X, k)
            check_near(V, 0)
    print("R1–R13  160 rectangular tables and 3 balancing cases")



def graph_tests():
    # The integer multiplier N clears both 1/N and 1/(N/n) in the two tables.
    for n in range(5, 18, 2):
        edges = list(combinations(range(n), 2))
        N = len(edges)
        G = [[len(set(e) & set(f)) for f in edges] for e in edges]
        assert all(sum(row) == 2*(n-1) for row in G)
        for i, row in enumerate(G):
            for j, a in enumerate(row):
                assert a*a == a + 2*(i == j)
        d = Fraction(1, n**3)
        h = 2*n*(1+2*d)+(N+3)*d*d
        assert (n*(1+2*d)+3*d*d) / h <= Fraction(1, 2)
        for num, den in [(1, 1), (1, n**2)]:
            top = (2*n-1)*den + num
            mid = (n-2)*den + num
            tail = num
            plus = [[N*num*(i == j) + den*(n*(n-2)*(i%n == j%n)+n+1)
                     for j in range(N)] for i in range(N)]
            minus = [[N*num*(i == j) + den*(N*x+1) for j, x in enumerate(row)]
                     for i, row in enumerate(G)]
            tr2 = top**2 + (n-1)*mid**2 + (N-n)*tail**2
            tr4 = top**4 + (n-1)*mid**4 + (N-n)*tail**4
            assert all(sum(row) == N*top for row in plus+minus)
            assert hs2(plus) == hs2(minus) == N**2*tr2
            assert hs2(product(plus, plus)) == hs2(product(minus, minus)) == N**4*tr4
            off = sum(x*x for i, row in enumerate(plus)
                      for j, x in enumerate(row) if i%n != j%n)
            assert Fraction(off, hs2(plus)) == Fraction((n-1)*den*den*(n+1)**2, n*tr2)
            # On the complement of constants, the second eigenvalue is exact.
            r = Fraction(num, den)
            a, b = 1 + Fraction(2, N), 2+4*r+r*r+2*r/N
            sh = 2*(n-1)*a+b+Fraction(1, N)
            assert sh*N*den**2 == tr2
            for i, row in enumerate(minus):
                for j, x in enumerate(row):
                    assert Fraction(x*x, N*N*den*den) == a*G[i][j]+b*(i == j)+Fraction(1, N*N)
            if num == den:
                assert (a*(n-2)+b) / sh == (
                    Fraction(n+5)+Fraction(2*n-2, N))/(Fraction(2*n+5)+Fraction(4*n-1, N))
            if n >= 9:
                q = sqrt(top) - sqrt(mid) - (n/(n-2))*(sqrt(mid)-sqrt(tail))
                assert q < 0
    print("R19 and isospectral pair  14 integer-scaled tests, odd n=5,…,17")


def semigroup(n, D, s):
    """Uniformization expansion of exp(s L_D), independent of the block spectrum."""
    edges = list(combinations(range(n), 2))
    q = n+len(edges)
    H = [[] for _ in range(q)]
    for i in range(n):
        H[i].append((i, D-1))
    for j, edge in enumerate(edges, n):
        for i in edge:
            w = sqrt(D/(n-1))
            H[i].append((j, w))
            H[j].append((i, w))
    step = eye(q)
    total = eye(q)
    for k in range(1, 300):
        step = [[(s/k)*sum(x*step[i][j] for i, x in row) for j in range(q)]
                for row in H]
        total = [[x+y for x, y in zip(a, b)] for a, b in zip(total, step)]
        if k > 10 + 2*s*D and hs2(step) < 1e-33 * hs2(total):
            break
    else:
        raise AssertionError("exponential series")
    return scale(total, exp(-s*D))


def bridge_eigenvalues(n, D):
    for b, mult in [(2, 1), (1-1/(n-1), n-1)]:
        gap = sqrt((D-1)**2+4*D*b)
        hi = 2*D*(b-1)/(D+1+gap)
        yield hi, mult
        yield -D-1-hi, mult
    yield -D, n*(n-3)//2


def sharp_split(n, D):
    """R23a exact mandatory and leftover masses for the cyclic orientation."""
    N = n*(n-1)//2
    sp = list(bridge_eigenvalues(n, D))
    S = sum(k*exp(2*x) for x, k in sp)
    nu, g, edge = [], [], (N-n)*exp(-2*D)
    for k in (0, 2):
        hi, weight = sp[k]
        lo = sp[k+1][0]
        v = (exp(hi)-exp(lo))/(hi-lo)
        nu.append(v)
        g.append(exp(lo)+(D+hi)*v)
        edge += weight*(exp(lo)+(1+hi)*v)**2
    cross = 2*(nu[0]-nu[1])/n
    incidence = 2*N*D/(n-1)*(nu[1]+cross)**2
    different_vertices = (n-1)/n*(g[0]-g[1])**2
    residual = edge + 2*N*(n-2)*D/(n-1)*cross**2
    check_near(S, 2*incidence + different_vertices + residual +
               n*((g[0]+(n-1)*g[1])/n)**2)
    return (incidence+different_vertices)/S, residual/S


def bridge_tests():
    for n in [5, 7, 9, 11]:
        edges = list(combinations(range(n), 2))
        for D in [2*log(n), 2*log(n)**(4/3)]:
            M = semigroup(n, D, 1)
            S = hs2(M)
            sp = list(bridge_eigenvalues(n, D))
            check_near(S, sum(k*exp(2*x) for x, k in sp))
            S4 = hs2(product(M, M))
            check_near(S4, sum(k*exp(4*x) for x, k in sp))
            M2 = semigroup(n, D, .5)
            check_near(hs2(diff(M, product(M2, M2))), 0)
            lam, vec = sym_eigen(M)
            for z, z0 in zip(lam, sorted([exp(t) for t, k in sp for _ in range(k)], reverse=True)):
                check_near(z, z0)
            assert min(lam) > 0
            logs = [log(z) + log(S/S4)/2 for z in lam]
            m = sum(x >= -log(2) for x in logs)
            P = projector(vec[:m])
            l, t, d, T, err = geometry(P)
            for divisor in [2, 16, 128]:
                s = 1/divisor
                K = scale(semigroup(n, D, s), lam[0]**(-s))
                assert min(map(min, K)) >= 0
                # Actual short step squared, independent of the eigendecomposition.
                one = scale(semigroup(n, D, s/2), lam[0]**(-s/2))
                check_near(hs2(diff(K, product(one, one))), 0)
                check_near(sum(dot(a, b) for a, b in zip(P, K)),
                           sum(exp(s*(x-logs[0])) for x in logs[:m]))
                f = [RNG.gauss(0, 1) for _ in P]
                f = [dot(row, f) for row in P]
                g = list(map(abs, f))
                assert sum(x*dot(row, f) for x, row in zip(f, K)) <= (
                    sum(x*dot(row, g) for x, row in zip(g, K)) + TOL)
                D0 = .8*D
                r = sum(-D0 < x < -log(2) for x in logs)
                bound = sum(1-exp(s*(x-logs[0])) for x in logs[:m]) / (
                    1-exp(-s*(logs[0]+D0)))
                assert err <= psi(1)*r+bound+TOL
                assert T <= 2*r + 2*bound/psi(1)+TOL
                F = lambda v: sum(exp(2*v*x) for x in logs)
                lhs = s*s*log(4)**2/4 * sum(exp(2*s*x) for x in logs if x < -log(2))
                assert lhs <= F(s/2)+F(3*s/2)-2*F(s)+TOL
            # Cyclic balanced orientation labels in the same basis as the kernel.
            labels = list(range(n)) + [i if (j-i)%n <= (n-1)//2 else j for i, j in edges]
            for i in range(n):
                check_near(sum(dot(row, row) for a, row in zip(labels, M) if a == i), S/n)
            lower = sqrt(D/(n-1)) * (exp(-1)-exp(-D))/(D-1)
            for j, edge in enumerate(edges, n):
                assert all(M[i][j]+TOL >= lower for i in edge)
            off = sum(x*x for i, row in enumerate(M) for j, x in enumerate(row)
                      if labels[i] != labels[j])
            assert off + TOL >= len(edges)*lower*lower
            assert off <= S - sum(M[i][i]**2 for i in range(n))+TOL
            base, rest = sharp_split(n, D)
            assert base-TOL <= off/S <= base+rest+TOL
            compulsory = sum(M[i][j]**2 for i in range(n) for j in range(n) if i != j)
            compulsory += sum(2*M[i][j]**2 for j, e in enumerate(edges, n)
                              for i in e if i != labels[j])
            check_near(base, compulsory/S)
    print("R14–R15 and R20–R23  8 generators, 24 positive powers, balanced labels")


def rates():
    n = 10**10+1
    for power in [1, 4/3]:
        D = 2*log(n)**power
        sp = list(bridge_eigenvalues(n, D))
        S, Q = (sum(k*exp(j*t) for t, k in sp) for j in [2, 4])
        X = S*S/Q
        u = [(exp(2*x)*S/Q, k) for x, k in sp]
        V = sum(k*z*(z-1)**2 for z, k in u)
        c = log(u[0][0])
        lower = n*D*(exp(-1)-exp(-D))**2 / (2*S*(D-1)**2)
        val = 0.0
        for j in (0, 2):
            hi, mult = sp[j]
            lo, _ = sp[j+1]
            weight = (-1-lo)/(hi-lo)
            val += mult*(weight*exp(hi)+(1-weight)*exp(lo))/n
        upper = 1 - n*val*val/S
        assert .06 < D*lower < .09 and 1 < D*upper < 3
        assert n-45 < X < n-20 and 1.8 < c < 2 and 150 < V < 310
        for j in range(1, 13):
            eta = 2**(-j)
            log_tail = log(sum(k*z**eta for z, k in u if z < .25))
            assert log_tail <= log(2)+2*log(n)-2*eta*D
            if power > 1:
                assert log_tail*eta**3 <= 2
        compulsory, rest = sharp_split(n, D)
        print(f"D={D:.7f}  X−n={X-n:.5f}  V={V:.5f}  c={c:.6f}  "
              f"D·mandatory={D*compulsory:.7f}  D·rest={D*rest:.7f}")
    for D in [2*log(n), 2*log(n)**(4/3), sqrt(n), n, n*n]:
        lo, rest = sharp_split(n, D)
        expected = 1/D + (exp(1)-1)**2/n
        assert .90 < lo/expected <= (lo+rest)/expected < 1.1
    print("R23a, R24, R25  5 growth scales and 24 short-time comparisons")


if __name__ == "__main__":
    random_tests()
    graph_tests()
    bridge_tests()
    rates()
