"""Finite checks for seed7-proof.md. Python standard library, no I/O except stdout."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial, log, log10, prod


def inverse(p):
    out = [0] * len(p)
    for i, j in enumerate(p):
        out[j] = i
    return out


def successor(m, n):
    return [*range(1, 2*m), 0, *range(2*m+1, 2*(m+n)), 2*m]


def cuts(m, n, pi):
    s = successor(m, n)
    back, pred = inverse(pi), inverse(s)
    new = [back[s[j]] for j in pi]
    h = [pred[j] for j in new]
    remaining = {i for i, j in enumerate(h) if i != j}
    breaks = len(remaining)
    rank = breaks
    while remaining:
        i = next(iter(remaining))
        rank -= 1
        while i in remaining:
            remaining.remove(i)
            i = h[i]
    old_edges = {tuple(sorted((i, j))) for i, j in enumerate(s)}
    new_edges = {tuple(sorted((i, j))) for i, j in enumerate(new)}
    lost = len(old_edges - new_edges)
    assert breaks >= 6 and rank >= 4 and rank % 2 == 0 and lost >= 5
    return breaks, rank, lost


def check_permutations(m, n):
    # Both orientations of the fixed anchor matching are equivalent by half-rotations.
    a, b = 2*m, 2*m+n
    fixed = {0: a, m: b, a: 0, b: m}
    free = sorted(set(range(2*(m+n))) - fixed.keys())
    mins = [10**6] * 3
    for order in permutations(free):
        pi = list(range(2*(m+n)))
        for i, j in fixed.items():
            pi[i] = j
        for i, j in zip(free, order):
            pi[i] = j
        mins = list(map(min, mins, cuts(m, n, pi)))
    assert mins[:2] == [6, 4]
    print(f"m,n={m},{n}   {factorial(len(free))} permutations   "
          f"min directed cuts, rank, undirected cuts = {mins}")


def six_cuts(m, n):
    pi = list(range(2*(m+n)))
    for a, b in ((0, 2*m), (m, 2*m+n)):
        for j in range(m):
            pi[a+j], pi[b+j] = pi[b+j], pi[a+j]
    assert cuts(m, n, pi)[:2] == (6, 4)


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def check_race(m=2, n=3):
    # T_ij = D_i B_ij D_j is positive definite. B_ij lies in [1,2].
    D = (1, 2, 3)
    S = range(len(D))
    B = [[1 + (i == j) for j in S] for i in S]
    T = [[D[i]*B[i][j]*D[j] for j in S] for i in S]
    K = [[[int(i == j) for j in S] for i in S]]
    for _ in range(90):
        K.append(matmul(K[-1], T))
    Z = [sum(k[i][i] for i in S) for k in K]
    pairs = list(product(S, repeat=2))
    a = {}
    ell = m+n
    for q in (m, n):
        # Directly enumerate the ordinary ell-circle, then only replace its two end bonds.
        counts = {z: {} for z in pairs}
        total = 0
        for v in product(S, repeat=ell):
            weight = prod(D[i]**2 * B[i][v[(j+1) % ell]] for j, i in enumerate(v))
            total += weight
            base = weight // (B[v[0]][v[1]] * B[v[q-1]][v[q]])
            for i, j in pairs:
                table = counts[i, j]
                mid = v[1:q]
                table[mid] = table.get(mid, 0) + base * B[i][mid[0]] * B[mid[-1]][j]
        assert total == Z[ell]
        constant = sum(D[i]*D[j]*K[ell-q][i][j] for i, j in pairs)
        for (i, j), table in counts.items():
            a[q, i, j] = Q(sum(table.values()), 4*total)
            assert a[q, i, j] == Q(constant*K[q][i][j], 4*total*D[i]*D[j])
            for mid, w in table.items():
                path = (i,) + mid + (j,)
                raw = prod(T[u][v] for u, v in zip(path, path[1:]))
                assert w*K[q][i][j] == sum(table.values())*raw
    affinity = Q(Z[m+n]**2, Z[2*m]*Z[2*n])
    mu = {(i, j): Q(K[m][i][j]**2, Z[2*m]) for i, j in pairs}
    nu = {(i, j): Q(K[n][i][j]**2, Z[2*n]) for i, j in pairs}
    c, cap = min(a.values()), max(a.values())
    mean = second = barker = jstar = one = reverse = Q(0)
    counts = {k: Q(0) for k in (1, 3, 5)}
    for x, y in product(pairs, repeat=2):
        u, v = mu[x]*nu[y], mu[y]*nu[x]
        A, B0, C, D0 = a[(n,)+x], a[(n,)+y], a[(m,)+y], a[(m,)+x]
        p = A*C/(A*C+B0*D0)
        neutral = Q(prod(K[m][i][j]*K[n][i][j] for i, j in (x, y)), Z[ell]**2)
        assert u*p == affinity*neutral*(1-p)
        one += 2*u*p
        reverse += neutral*(1-p)
        for k in counts:
            m0 = k+2
            for l in range(k+1):
                z = Q(2*l*(m0-l), l*(l-1)+(m0-l)*(m0-l-1))
                assert 0 <= z <= Q(m0+1, m0-1)
                counts[k] += u*comb(k, l)*p**l*(1-p)**(k-l)*z
        cost = 2*(A+B0+C+D0)/(A*C+B0*D0)
        assert 4/cap <= cost <= 4/c
        d = 2*p*(1-p)
        h = d/(1-d)
        move = p*p/(1-d)
        assert u*move == v*(1-move)
        assert h*h*(u+v)**2 == 4*u*v
        mean += u*h
        second += u*(h+2*h*h)
        barker += u*move
        jstar += u*2*d
    assert mean == affinity == one and second <= 3*mean and 2*reverse == 1
    assert set(counts.values()) == {affinity}
    assert affinity <= jstar <= 2*affinity
    assert affinity**2/2 <= barker <= affinity/2
    print(f"ordinary {ell}-circle   ER=1/X={mean} = {float(mean):.10f}   "
          f"ER^2={float(second):.10f}   J={float(jstar):.10f}   Barker={float(barker):.10f}")
    count = 0
    for t in range(2, 20, 2):
        for N in range(2*t, 45):
            R = N-t//2
            X = Q(Z[t]*Z[2*R], Z[N]**2)
            ratio = Q(Z[2*R]*Z[t]**2, Z[R]**2*Z[2*t])
            assert 1 <= X <= ratio <= X**2
            if N == 2*t:
                assert X**2 <= Q(Z[2*N]*Z[t]**2, Z[N]**2*Z[2*t])
            count += 1
    print(f"exact purity-ratio checks = {count}")


def check_rank():
    # Electric energies are integral and magnetic diagonal tilts need not commute
    # with their permutation ordering. The same counting bound is independent of basis.
    p0 = sorted([Q(1, 16**j) for j in range(5) for _ in range(4**j)], reverse=True)
    fac = [Q((11*i+7) % 19+1, 10) for i in range(len(p0))]
    def tilted(r):
        raw = [a*b**r for a, b in zip(p0, fac)]
        return sorted([x/sum(raw) for x in raw], reverse=True), sum(raw)
    u, z0 = tilted(0)
    p, z1 = tilted(1)
    for r in (2, 3, 5):
        v, zr = tilted(r)
        ratio = zr*z0**(r-1)/z1**r
        for i, w in enumerate(p):
            j = i//2
            assert w**r <= ratio*u[j]**(r-1)*v[j]
        assert sum(w**r/u[i//2]**(r-1) for i, w in enumerate(p)) <= 2*ratio
    print(f"rank moment comparison checked at r=2,3,5 on {len(u)} states")


def z_bounds(beta, terms=32):
    term = z = Q(1)
    for j in range(1, terms+1):
        term *= beta**2 / (4*j*(j+1))
        z += term
    r = beta**2/(4*(terms+1)*(terms+2))
    assert 0 < r < 1
    return z, z + term*r/(1-r)


def area(L, beta):
    V = L**3
    z = z_bounds(beta)[0]
    b_hi = z_bounds(beta/2)[1]**2/z
    b = (10**6*b_hi.numerator // b_hi.denominator + 1)
    assert b < 10**6
    values = []
    for q, mult in ((4, 1), (4, factorial(2*L)), (2, factorial(2*L)**2 * 2**(2*L))):
        power = q*(V-1)
        d = int(-log10(mult) - power*log10(b/10**6))
        assert mult * b**power * 10**d < 10**(6*power)
        values.append(d)
    # These are scale diagnostics, in contrast to the integer inequalities above.
    c_log = (-18*float(beta)*V + 2*(V-2*L**2)*log(float(z)))/log(10)
    cap_log = (-6*float(beta)*V - 6*V*log(float(z)))/log(10)
    print(f"L={L} beta={float(beta):.6f}   b<{b/10**6:.6f}   "
          f"certified 10^(-d) with d={values}   "
          f"log10(4/cap)={log10(4)-cap_log:.3f}   log10(16/c)={log10(16)-c_log:.3f}")


if __name__ == "__main__":
    for params in ((2, 3), (2, 4)):
        check_permutations(*params)
    for params in ((2, 3), (2, 4), (3, 9), (5, 19), (16, 113)):
        six_cuts(*params)
    check_race()
    check_rank()
    area(12, Q("2.299188"))
    area(24, Q("2.510363"))
    print(f"conditional p6 >= .9336 gives 1/X >= {.9336**.5:.10f} and Barker >= {.9336/2:.4f}")
