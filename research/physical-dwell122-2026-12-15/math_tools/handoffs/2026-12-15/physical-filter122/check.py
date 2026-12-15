"""Finite checks for physical-filter122.  Python standard library only."""

from fractions import Fraction as Fr
from itertools import product
from math import fsum, isclose, lcm, log, log1p, prod, sqrt
from random import Random


def close(a, b, tol=1e-10):
    assert isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def check_quantile():
    """F6--F7 for cyclic actions with both fixed points and distinct stabilizers."""
    rng = Random(1220)
    total = 0
    for lengths in ((1, 2, 4, 8), (1, 2, 3, 5), (4, 5, 6, 12), (5, 7, 11)):
        order = lcm(*lengths)
        for rep in range(12):
            upper, lower, charge = 0.0, 0.0, 0.0
            for n in lengths:
                r = [rng.randrange(1, (rep + 1) ** 3 + 1) for _ in range(n)]
                median = sorted(r)[(3 * n - 1) // 4]
                for i in range(n):
                    up = sqrt(max(0, r[i] - median))
                    down = sqrt(max(0, median - r[i]))
                    upper += up
                    lower += down
                    lhs = rhs = 0.0
                    for h in range(order):
                        u, v, w = r[(i + h) % n], r[(i - h) % n], r[(i + 2*h) % n]
                        dh = max(2 * r[i] - u - v, 0)
                        dnext = max(2 * u - r[i] - w, 0)
                        if u >= median:
                            assert median - r[i] <= dnext + max(0, w - median)
                        lhs += sqrt(dh)
                        rhs += sqrt(dnext) + sqrt(max(0, w - median))
                        total += 1
                    assert up <= sqrt(2) * lhs / order + 1e-12
                    assert down <= 4 * rhs / order + 1e-12
                    charge += lhs / order
            assert upper <= sqrt(2) * charge + 1e-9
            assert lower <= 4 * (charge + upper) + 1e-9
    return total


def check_midpoints():
    """F3--F8. Random base table, latent joint shift and latent transpose."""
    rng = Random(1221)
    tested = 0
    for n in (2, 3, 4, 5, 8, 9):
        for _ in range(3):
            table = [[rng.randint(1, 17) for b in range(n)] for a in range(n)]
            # p and q, as vectors on a uniform finite latent space.
            p, q = {}, {}
            for a, b in product(range(n), repeat=2):
                x = [table[(a+i) % n][(b+i) % n] for i in range(n)]
                y = [table[(b+i) % n][(a+i) % n] for i in range(n)]
                p[a, b], q[a, b] = x + y, y + x

            def dot(x, y):
                return sum(a*b for a, b in zip(x, y))

            def dist2(x, y):
                return sum((a-b)**2 for a, b in zip(x, y))

            f = {ab: dot(v, v) for ab, v in p.items()}
            for h in range(n):
                err = cost = term = 0.0
                for a, b in p:
                    i, j, k = (a+h) % n, (b+h) % n, (b-h) % n
                    assert f[i, j] == f[a, b] == dot(q[a, b], q[a, b])
                    base = dot(p[a, b], q[a, b])
                    assert 2*(f[a, b] - base) == dist2(p[a, b], q[a, b])
                    c = dot(p[a, j], q[i, b])
                    assert f[a, j] + f[a, k] - 2*c == dist2(p[a, j], q[i, b])
                    assert max(0, 2*f[a, b] - f[a, j] - f[a, k]) <= 2*abs(f[a, b] - c)
                    err += sqrt(dist2(p[a, (b+2*h) % n], p[a, b]))
                    cost += sqrt(dist2(p[a, j], q[i, b]))
                    term += sqrt(dist2(p[i, b], q[i, b])) + sqrt(dist2(p[i, b], p[a, k]))
                    tested += 1
                assert err <= cost + term + 1e-9
    return tested


def check_four():
    """F10. Unnormalized symmetric tables, matched shifts, marginal contraction."""
    rng = Random(1222)
    tested = 0
    for n in range(2, 7):
        for _ in range(5):
            w = [[rng.randrange(1, 20) for b in range(n)] for a in range(n)]
            m = [[w[a][b] + w[b][a] for b in range(n)] for a in range(n)]
            ztot = sum(map(sum, m))
            for a, c in product(range(n), repeat=2):
                acc = 0
                for b, d in product(range(n), repeat=2):
                    x, y, z = m[a][c]*m[b][d], m[a][d]*m[b][c], m[a][b]*m[c][d]
                    word = (a,b,c,d)
                    matches = [prod(m[u][v] for u,v in zip(word, word[i:]+word[:i]))
                               for i in (1,2)]
                    assert matches == [y*z, x*x]
                    assert 2*(x*x-y*z+y*y-z*x+z*z-x*y) == (x-y)**2 + (y-z)**2 + (z-x)**2
                    acc += x-y
                    tested += 1
                assert acc == m[a][c]*ztot - sum(m[a])*sum(m[c])
    return tested


def sign(j, x):
    return 1 - 2*((j & x).bit_count() % 2)


def words(M, q):
    return list(product(range(M), repeat=q))


def xor_profile(a, M):
    """At theta=1/2 obtain U times sum_S xi_S L_j(a_S), U=2**q."""
    q = len(a)
    profile = [2**q - 3**q] * M
    sub = [0]
    for i in a:
        sub.extend([i ^ t for t in sub])
    for s, j in enumerate(sub[1:], 1):
        profile[j] += M*(1 << (q-s.bit_count()))
    assert sum(profile) == 0
    return profile


def check_shared_table(M, q):
    """All cells, integer arithmetic at theta=1/2, scale 2 U**2."""
    U = 2**q
    m, H = M-1, U-1
    Z = 3*m + U + U**4
    ww = words(M, q)
    n = len(ww)
    pos = {w: i for i, w in enumerate(ww)}
    move = [pos[w[1:]+w[:1]] for w in ww]
    P = [[prod(2 + sign(j,x) for x in w) for j in range(1, M)] for w in ww]
    F = [xor_profile(a, M) for a in ww]
    PS = [sum(v) for v in P]
    assert all(k[0] == t - m*U for k,t in zip(F,PS))
    scale = 2*U**2
    drift, gross, xbase = 0, 0, scale*(M+H+U**4)
    for a in range(n):
        row = []
        pa, fa = P[a], F[a]
        for b in range(n):
            # Product G^q is naturally indexed by XOR of the packed tuples.
            tval = 4*U*PS[a ^ b] + 2*sum(x*y for x,y in zip(pa,P[b])) + scale*(U + U**4)
            gram = sum(x*y for x,y in zip(fa,F[b]))
            assert gram % M == 0
            xval = (xbase + 4*U*F[a ^ b][0] + gram//M
                    + sum((U+x)*(U+y) for x,y in zip(pa,P[b])))
            assert xval == tval, (M,q,a,b,tval,xval)
            gross += xval
            row.append(tval)
        drift += sum(abs(row[b] - row[move[b]]) for b in range(n))
    assert gross == Z*n*n*scale
    actual = Fr(drift, 2*gross)
    upper = 2*Fr(3**q - U - 1, U*Z)
    assert upper*(1 - Fr(U-2,M)) <= actual <= upper
    return n*n, actual/upper


def matmul(a, b):
    cols = list(zip(*b))
    return [[fsum(x*y for x,y in zip(r,c)) for c in cols] for r in a]


def check_actual_path(M, q, theta):
    """Use the original channel and four transfer kernels before simplification."""
    U = 2**q
    H, A, m = U-1, (1+theta)**q, M-1
    R = H - (A-1)/4
    v = [sqrt(R/(M*H))]*M + [sqrt(theta**s.bit_count()/(4*H)) for s in range(1,U)]
    n = len(v)
    close(fsum(t*t for t in v), 1)
    p = 2/sqrt(R)
    assert 0 < p < 1

    def transfer(t):
        return [[(i==j)+(U**t-1)*v[i]*v[j] for j in range(n)] for i in range(n)]

    W = transfer(1)
    roots = matmul(transfer(0.25), transfer(0.75))
    for i,j in product(range(n), repeat=2):
        close(roots[i][j], W[i][j])
    ww = words(M,q)
    matrices, passive = [], []
    for a in ww:
        g = [r[:] for r in W]
        sub = [0]
        for x in a:
            sub.extend([x^t for t in sub])
        for j in range(M):
            for s in range(1,U):
                h = M+s-1
                g[j][h] = g[h][j] = W[j][h]*(1+p*(M*(sub[s]==j)-1))
                assert g[j][h] > 0
        matrices.append(matmul(g,W))
        passive.append([prod(1+theta*sign(j,x) for x in a) for j in range(1,M)])
    total = 0.0
    for i,j in product(range(len(ww)), repeat=2):
        xlaw = (fsum(matrices[i][u][v]*matrices[j][v][u]
                     for u,v in product(range(n), repeat=2))
                + 1 + 0.5*sum((1+x)*(1+y) for x,y in zip(passive[i],passive[j])))
        tlaw = (2*sum(passive[i ^ j]) + sum(x*y for x,y in zip(passive[i],passive[j]))
                + U + U**4)
        close(xlaw, tlaw, 5e-12)
        total += xlaw
    close(total/len(ww)**2, 3*m + U + U**4)
    return len(ww)**2


def check_guard(M, q, k, theta):
    U, m = 2**q, M-1
    H, A = U-1, (1+theta)**q
    R = H-(A-1)/4
    Z = 3*m + U + U**4

    def diag(t):
        return 1 + (U**t-1)*R/(M*H)

    w = M*diag(1)**2*diag(0.5)**2*diag(1/(4*k))**(4*k)
    assert M <= w*(1+1e-12)
    assert w <= (M+U**4-1)*(1+1e-12)
    assert 3*m + 2 <= (w+2*m+1)*(1+1e-12) <= Z*(1+2e-12)
    return w, 2*(M-A)


def check_posterior(M, q, theta):
    """F18--F19, summing over z=a XOR b. Each z has M**q preimages."""
    n, m = M**q, M-1
    w, available = check_guard(M, q, 3, theta)
    assert w <= available
    signs = [[1+theta*sign(j,x) for x in range(M)] for j in range(1,M)]
    total, tv, kl = [0.0]*m, [0.0]*m, [0.0]*m
    first = [[0.0]*M for _ in range(m)]
    for z in product(range(M), repeat=q):
        raw = [prod(s[x] for x in z) for s in signs]
        avg = fsum(raw)/m
        assert 2*m*avg >= w
        for j,x in enumerate(raw):
            val = x/avg
            total[j] += val
            tv[j] += abs(val - x)
            kl[j] -= val*log(avg)
            first[j][z[0]] += val
    delta = ((1+theta)**q - 1)/m
    assert 0 < delta < 1
    d = [0.5*fsum(abs(x/n - 1/M) for x in row) for row in first]
    for j in range(m):
        close(total[j]/n, 1)
        close(tv[j]/(2*n), tv[0]/(2*n))
        close(kl[j]/n, kl[0]/n)
        close(d[j], d[0])
        assert tv[j]/(2*n) <= delta
        assert -1e-10 <= kl[j]/n <= -log1p(-delta)
        assert d[j] >= theta/2-3*delta
    return n*m, tv[0]/(2*n), kl[0]/n, d[0]


def check_correction():
    """F20 as an exact rational inverse for symmetric cyclic perturbations."""
    rng = Random(1223)
    tested = 0
    for n in (2, 3, 4, 8, 16, 37, 64):
        # Units in which r_0=1. Circulant E is a convenient invariant instance.
        err = [Fr(rng.randrange(-8,9), 32*n) for _ in range(n//2+1)]
        E = [[err[min(abs(i-j), n-abs(i-j))] for i in range(n)] for j in range(n)]
        tab = [[Fr(0) for j in range(n)] for i in range(n)]
        for a in range(n):
            s = 2 + E[a][a] - sum(E[a][j] for j in range(n) if a != j)
            assert 1 <= s <= 3
            tab[a][a] += s
            for b in range(a):
                s = 4*(1+E[a][b])
                assert 3 <= s <= 5
                for i,j in product((a,b), repeat=2):
                    tab[i][j] += s/4
        for a,b in product(range(n), repeat=2):
            assert tab[a][b] == 1 + n*(a == b) + E[a][b]
            tested += 1
    return tested


def check_negative_mass():
    """F21--F24 on finite matrix tests, including sign-changing covariances."""
    rng = Random(1224)
    trials = 0
    for n in (4, 6, 8, 10):
        shift = [(i+n//2) % n for i in range(n)]
        W4 = [[(i == j) + 1/n for j in range(n)] for i in range(n)]
        W8 = matmul(W4, W4)
        for _ in range(16):
            f = [rng.randrange(-5, 6) for i in range(n)]
            B = matmul([[row[j]*f[j] for j in range(n)] for row in W4], W4)
            val = fsum(f[i]*(f[j]-f[shift[j]])*W8[i][j]**2
                       for i,j in product(range(n), repeat=2))
            norm = fsum((B[i][j]-B[shift[i]][shift[j]])**2
                        for i,j in product(range(n), repeat=2))
            close(2*val, norm)
            v = [1]*(n//2) + [-1]*(n//2)
            rng.shuffle(v)
            w = v[1:] + v[:1]
            raw = [rng.randrange(1, n+1) for _ in range(n)]
            alpha = [Fr(t, sum(raw)) for t in raw]
            neg_trace = skew_cost = trace = actual = Fr(0)
            for sg, rotation in product((1, 1, -1), (-1, 1)):
                coeff = Fr(1, 4*n*n)
                # Marginals are uniform. The skew term has both sums zero.
                sym = [[sg*coeff*x*y for y in v] for x in v]
                skew = [[rotation*coeff*(v[i]*w[j]-v[j]*w[i])/2
                         for j in range(n)] for i in range(n)]
                d = [[x+y for x,y in zip(r,s)] for r,s in zip(sym,skew)]
                assert all(sum(row)==0 and min(row) >= Fr(-1,n*n) for row in d)
                t = sum(sym[i][i]/alpha[i] for i in range(n))
                trace += t
                neg_trace += max(0, -t)  # exact, sym is rank one
                skew_cost += sum(abs(x) for row in skew for x in row)
                actual += sum(abs(x) for row in d for x in row)
                trials += 1
            assert 0 < trace and 0 < neg_trace
            assert actual <= trace + 2*neg_trace + skew_cost
            assert actual <= 6*n*n*coeff + skew_cost
            assert sum(abs(x) for row in sym for x in row) == n*n*coeff
    return trials


def check_grid():
    start = (0,1,2,3)
    seen, queue = {start: 0}, [start]
    for order in queue:
        for i,j in ((0,1), (2,3), (0,2), (1,3)):
            a = list(order)
            a[i],a[j] = a[j],a[i]
            if tuple(a) not in seen:
                seen[tuple(a)] = seen[order]+1
                queue.append(tuple(a))
    assert len(seen) == 24
    return len(seen), max(seen.values())


def run():
    print("F3-F8 mids, quantile terms:", check_midpoints(), check_quantile())
    print("F10 four-row matched identities:", check_four())
    sizes = ((2,3), (2,4), (2,5), (4,3), (4,4), (8,3))
    comparisons = [check_shared_table(*s) for s in sizes]
    print("F11-F17 all-cell integer comparisons:", sum(t[0] for t in comparisons))
    print("F17 TV / upper:", ", ".join(str(t[1]) for t in comparisons))
    print("F13-F15 raw four-transfer cells:",
          sum(check_actual_path(M,q,t) for M,q in ((2,3),(2,4),(4,3))
              for t in (0.25, 0.5)))
    tests = 0
    for j,q,k,t in product((20,32,48,100), (3,4,6,9,12), (1,2,4,8), (0.25,0.5)):
        M = 2**j
        w, available = check_guard(M,q,k,t)
        if j >= 4*q + 1:
            assert M + 2**(4*q) - 1 <= available
            assert w <= available
        tests += 1
    print("F16-F18 real guard diagrams:", tests)
    for theta in (0.25,0.5):
        cells,tv,kl,d = check_posterior(32,3,theta)
        print(f"F19 M=32 q=3 theta={theta} terms={cells} TV={tv:.9f} KL={kl:.9f} d={d:.9f}")
    print("F20 rational correction cells:", check_correction())
    print("F21-F24 rank-one negative spectrum trials:", check_negative_mass())
    print("F26 permutations and maximum transpositions:", check_grid())


if __name__ == "__main__":
    run()
