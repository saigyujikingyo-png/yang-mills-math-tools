"""Finite checks of the transverse band estimates. Python standard library only."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import cos, exp, expm1, fsum, log, pi, sqrt
from pathlib import Path
from random import Random
import re


RNG = Random(1202026)


def near(x, y, eps=3e-9):
    assert abs(x-y) <= eps*(1+abs(x)+abs(y)), (x, y)


def mul(seq):
    a = 1
    for x in seq:
        a *= x
    return a


def seam_test(m, q, k):
    """Exact integer transfers with two invariant subspaces and nonzero momenta."""
    n = m*q
    states = range(n)
    x, y, z = 2*q, 3*q, n
    big, mid = x+y+z, x+y
    gaps = [2+i%2 for i in range(k)]
    bands = [1+i%2 for i in range(k)]
    period = sum(gaps)+sum(bands)
    Z = big**period+(m-1)*mid**period+m*(q-1)*x**period

    def shift(a, d):
        return (a//q)*q+(a+d)%q

    def w(t, a, b):
        # x**t I + (mid**t - x**t) E + (big**t - mid**t) Pi.
        u, v = mid**t-x**t, big**t-mid**t
        assert u%q == v%n == 0
        return x**t*(a == b)+(u//q)*(a//q == b//q)+v//n

    # Check L4 for every possible residual seam, including those with nonzero total twist.
    for d in set(gaps):
        M = m*(q-1)*x**d
        for h, r in product(range(q), repeat=2):
            loss = sum(abs(w(d, i, j)-w(d, i, shift(j, h))) *
                       w(period-d, j, shift(i, r))
                       for i, j in product(states, repeat=2))
            assert loss <= 2*M*big**(period-d)
    hist = {}
    fibres = defaultdict(list)
    for point in product(states, repeat=2*k):
        a, b = point[::2], point[1::2]
        mass = mul(w(bands[j], a[j], b[j])*w(gaps[j], b[j], a[(j+1)%k])
                   for j in range(k))
        hist[point] = mass
        key = tuple((i//q, j//q, (j-i)%q) for i, j in zip(a, b))
        fibres[key].append(point)
    assert sum(hist.values()) == Z
    worst, count = Fraction(0), 0
    for h in product(range(q), repeat=k):
        rhs = sum(m*(q-1)*x**gaps[j]*big**(period-gaps[j])
                  for j in range(k) if h[j] != h[(j+1)%k])
        other = 0
        for a, u in hist.items():
            b = tuple(shift(i, h[j//2]) for j, i in enumerate(a))
            other += abs(hist[b]-u)
        assert other <= 2*rhs
        worst = max(worst, Fraction(other, 2*Z))
        count += 1
    # Uniform conditional orbit law, plus a choice of translations depending on all orbits.
    total, adapted = 0, 0
    for key, points in fibres.items():
        assert len(points) == q**k
        mass = sum(hist[p] for p in points)
        h = tuple((i+1)*sum(sum(d) for d in key) for i in range(k))
        for a in points:
            total += abs(hist[a]*q**k-mass)
            b = tuple(shift(v, h[j//2]) for j, v in enumerate(a))
            adapted += abs(hist[a]-hist[b])
    error = Fraction(total, 2*Z*q**k)
    assert Fraction(adapted, 2*Z) <= 2*error
    assert 0 < error <= worst
    return count, len(hist)


def heat_sharpness():
    """A single diffusive angular sector amidst m constant sectors."""
    cases = 0
    for m in [4, 31, 1000]:
        old = 1e6
        for q in [4, 8, 16, 32, 64, 128]:
            kappa = .2
            rate = [q*q*(1-cos(2*pi*j/q))/(2*pi*pi) for j in range(q)]
            root = [exp(-a) for a in rate]
            deficit = sum(v*(1-cos(2*pi*j/q)) for j, v in enumerate(root))
            hot = sum(root[1:])
            assert deficit < old and hot < 2
            old = deficit
            Z = m+sum(v*v for v in root)+expm1(2*kappa)
            root[0] += expm1(kappa)/(m+1)
            k = [sum(v*cos(2*pi*j*l/q) for j, v in enumerate(root))/q for l in range(q)]
            assert min(k) > 0
            direct = q*sum(cos(2*pi*l/q)*v*v for l, v in enumerate(k))
            fourier = sum(v*root[j-1] for j, v in enumerate(root))
            near(direct, fourier)
            tv = q*sum(abs(k[j]**2-k[j-q//2]**2) for j in range(q))/(2*Z)
            assert 2/exp(1)-1e-9 <= direct <= Z*tv+1e-9 <= 2*hot*exp(kappa)+1e-8
            cases += 1
    return cases


def extrapolation():
    # Use expm1 for the two first differences at nearly zero energy.
    used = 0
    for t in [2, 2.01, 2.5, 3, 12, 32, 200]:
        l = t-2
        for j in range(500):
            lam = RNG.uniform(-30, 3) if j < 250 else RNG.uniform(-.03, .03)
            a = expm1(-lam/2)
            num = expm1(l*lam)+2*l*a
            bound = 32*t*t*exp(l*max(0, lam))*a*a
            assert -1e-11 <= num <= bound+1e-11
            used += 1
    for _ in range(50):
        vals = [RNG.uniform(-1, 1) for _ in range(4)]
        dims = [RNG.uniform(1, 3) for _ in range(4)]
        V = mul(dims)
        beta = max(0, max(vals))
        # Recursing in each long axis pays the new four-volume only once.
        for corner in product(*([1, 1.5, 2] if t >= 2 else [t] for t in dims)):
            cur, cost = dims[:], 0
            for i, x in enumerate(dims):
                if x >= 2:
                    cost += (x-2)*mul(cur)/x
                    cur[i] = corner[i]
            assert cost+mul(cur) <= V+1e-8
            assert sum(exp(mul(cur)*z) for z in vals) <= 4*exp(V*beta)+1e-8
        for j in range(6):
            near((V/16**j)**2, V*V/256**j)
    return used


def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mm(a, b):
    c = list(zip(*b))
    return [[dot(row, col) for col in c] for row in a]


def add(*mats):
    return [[sum(xs) for xs in zip(*rows)] for rows in zip(*mats)]


def sub(a, b):
    return [[x-y for x, y in zip(row, col)] for row, col in zip(a, b)]


def had(a, b):
    return [[x*y for x, y in zip(row, col)] for row, col in zip(a, b)]


def hs(a, b):
    return sum(dot(row, col) for row, col in zip(a, b))


def norm2(a):
    return hs(a, a)


def square(a):
    return mm(a, a)


def obs(n, k):
    f = [[[0.]*n for _ in range(n)] for _ in range(k)]
    for i in range(n):
        for j in range(i+1):
            v = [RNG.uniform(-1, 1) for _ in range(k)]
            a = sqrt(dot(v, v))
            for row, z in zip(f, v):
                row[i][j] = row[j][i] = z/a
    return f


def transverse_checks(m, c, average):
    # q=m-1 lets the m-1 equal-trace groups be made without fractional points.
    q, s, A = m-1, .5, 3
    n = m*q
    I = mat(n, lambda i, j: float(i == j))
    one = mat(n, lambda i, j: 1/n)
    E = mat(n, lambda i, j: (i//q == j//q)/q)
    P = sub(E, one)
    L = sub(I, E)
    near(norm2(sub(P, square(P))), 0)

    def W(t, projected=average):
        return mat(n, lambda i, j: exp(c*t)/n+P[i][j]+(
            0 if projected else exp(-2*t)*L[i][j]))

    U = W(s)
    near(norm2(sub(W(s, False), W(s, True))), hs(L, W(1, False)))
    near(norm2(sub(square(U), W(1))), 0)
    near(norm2(sub(square(U), U)), tr(W(2))-2*tr(W(1.5))+tr(W(1)))

    def costs(f, D):
        G = [had(U, v) for v in f]
        F = add(*(square(v) for v in G))
        val = add(*(had(v, v) for v in f))
        J = W(D-2*s)
        energy = hs(had(U, W(D-s)), val)-hs(J, F)
        raw = .5*sum(U[i][j]*U[j][k]*J[k][i] *
                     sum((v[i][j]-v[j][k])**2 for v in f)
                     for i, j, k in product(range(n), repeat=3))
        near(raw, energy)
        R = tr(F)-hs(P, F)
        assert min(R, energy) >= -1e-7
        assert norm2(F) <= tr(W(4*s))+1e-7
        return G, F, R, energy

    f, g = obs(n, 3), obs(n, 2)
    for v in [f, g]:
        G, F, R, energy = costs(v, A)
        J = W(A-2*s)
        near(tr(F), tr(W(2*s)))
        near(energy-R, tr(W(A))-tr(W(2*s))+hs(sub(P, J), F))
        near(norm2(sub(F, P)), norm2(F)+tr(P)-2*hs(P, F))
    G, F, _, e = costs(f, 3*s)
    D, B, _, d = costs(g, 3*s)
    cross = sum(hs(mm(a, b), had(U, had(x, y))) for x, a in zip(f, G)
                for y, b in zip(g, D))
    err = sum(norm2(sub(mm(a, b), had(U, had(x, y)))) for x, a in zip(f, G)
              for y, b in zip(g, D))
    near(err, hs(F, B)+tr(W(2*s))-2*cross)
    assert cross >= tr(W(3*s))-e-d-1e-7
    assert err <= tr(W(4*s))+tr(W(2*s))-2*tr(W(3*s))+2*(e+d)+1e-7
    # L19, L24, and the fourth-norm pinching bound for a positive initial kernel.
    masks = [[int(i//q == j or (i//q == m-1 and i%q == j)) for i in range(n)]
             for j in range(q)]

    def sandwich(H, row):
        return mm([[x*t for x, t in zip(u, row)] for u in H], H)

    J = [sandwich(P, h) for h in masks]
    K = [sandwich(U, h) for h in masks]
    near(norm2(sub(add(*J), P)), 0)
    near(norm2(sub(add(*K), square(U))), 0)
    for v in J:
        near(tr(v), 1)
    T = sub(U, P)
    pinched = sum(norm2(sandwich(T, h)) for h in masks)
    diag = sum(sum(x*y*z*z for x, row in zip(h, square(T)) for y, z in zip(h, row))
               for h in masks)
    near(pinched, diag)
    assert pinched <= norm2(square(T))+1e-7
    U2 = square(U)
    y = [mat(n, lambda a, b: v[a][b]/U2[a][b]) for v in K]
    Y, F, R, energy = costs(y, A)
    assert R <= sum(norm2(sub(v, t)) for v, t in zip(Y, J))+1e-7
    assert sum(norm2(sub(v, t)) for v, t in zip(Y, K)) <= norm2(sub(U, U2))+1e-7
    gap = sub(W(A-s), U)
    Fp = add(*(mm(mm(v, W(A-3*s)), v) for v in Y))
    val = add(*(had(v, v) for v in y))
    near(energy, hs(gap, sub(had(U, val), Fp))+hs(gap, sub(Fp, F))+
         hs(mm(sub(I, U), sub(I, W(A-2*s))), F))



def many_thresholds(n, M):
    """One genuine residual projection. Values on a diagonal land exactly in a tested hat."""
    target = .80+(M//2+.5)*.04/M
    z = sqrt((1/target-1)/(n-1))
    x = z/(1-z)
    U = mat(n, lambda i, j: float(i == j)+x)
    U2 = square(U)
    I = mat(n, lambda i, j: float(i == j))
    R = mat(n, lambda i, j: float(i == j and i < n-1))
    Q = sub(I, R)
    zero = mat(n, lambda i, j: float(max(i, j) < n-1))
    H = had(U, zero)
    B = sub(U, H)
    BP = sub(Q, B)
    masks = [mat(n, lambda i, j: float(i == j and i%(n-1) == b)) for b in range(n-1)]
    K = [mm(mm(U, t), U) for t in masks]
    J0 = [mm(mm(R, t), R) for t in masks]
    assert all(tr(j) == 1 and norm2(sub(square(j), j)) == 0 for j in J0)
    y = [mat(n, lambda i, j: k[i][j]/U2[i][j]) for k in K]
    G = [had(U, f) for f in y]
    G0 = [had(zero, g) for g in G]
    # Compressing both sides loses at most twice the square error of the left compression.
    assert sum(norm2(sub(g, j)) for g, j in zip(G0, J0)) <= 2*sum(
        norm2(sub(g, mm(R, t))) for g, t in zip(G0, masks))+1e-8
    delta = .001/M
    hats, known, masses = [], [], []
    for i in range(n-1):
        row = []
        for j in range(M):
            q = .80+(j+.5)*.04/M
            psi = mat(n, lambda a, b: zero[a][b]*min(
                1., max(0., 2-abs(y[i][a][b]-q)/delta)))
            D = had(U, psi)
            hats.append(psi)
            known.append(D)
            row.append(norm2(D))
            X = sub(J0[i], mat(n, lambda a, b: q*I[a][b]))
            value = sqrt(norm2(mm(D, X)))
            assert .01*sqrt(norm2(D)) <= value+1e-8
            bound = (2*delta*sqrt(norm2(D))+
                     sqrt(norm2(sub(mm(D, G[i]), had(D, y[i]))))+
                     sqrt(norm2(mm(D, sub(G[i], masks[i]))))+
                     2*sqrt(norm2(mm(D, Q))))
            assert value <= bound+1e-8
        masses.append(row)
    assert max(map(max, masses)) >= 1
    assert M*sum(map(min, masses)) <= sum(map(sum, masses))+1e-8
    norm_sq = add(*(had(v, v) for v in hats))
    assert max(map(max, add(*hats))) <= 1+1e-9
    signed = mat(n, lambda i, j: sqrt(1-.25*norm_sq[i][j]))
    F = add(*(square(d) for d in known))
    Fp = add(mat(n, lambda i, j: .25*F[i][j]), square(had(U, signed)))
    assert sum(norm2(mm(d, B)) for d in known) <= norm2(mm(H, B))+1e-8
    p = sum(norm2(mm(d, BP)) for d in known)
    assert p <= 4*hs(Fp, square(BP))+1e-8
    assert p <= 4*norm2(BP)+4*sqrt(norm2(square(BP))*norm2(sub(Fp, I)))+1e-8
    rhs = (1+n*x)**2*sum(norm2(sub(g, m)) for g, m in zip(G, masks))
    g_err = sum(norm2(mm(d, sub(G[j//M], masks[j//M]))) for j, d in enumerate(known))
    assert g_err <= rhs+1e-8
    # Verify the pointwise threshold-crossing alternative inside the old residual cell.
    q = [.80+(row.index(min(row))+.5)*.04/M for row in masses]
    label = mat(n, lambda a, b: next((i+1 for i in range(n-1)
                                     if y[i][a][b] > q[i]), 0))
    for i, j, k in product(range(n-1), repeat=3):
        if label[i][j] != label[j][k]:
            near_cut = any(min(abs(v[i][j]-s), abs(v[j][k]-s)) <= delta for v, s in zip(y, q))
            if not near_cut:
                assert sum((v[i][j]-v[j][k])**2 for v in y) >= 4*delta**2
    return sum(v > 0 for row in masses for v in row)


def h2(p, q):
    return fsum((sqrt(v)-sqrt(q.get(i, 0)))**2 for i, v in p.items()) + fsum(
        z for i, z in q.items() if i not in p)


def norm1(p, q):
    return fsum(abs(v-q.get(i, 0)) for i, v in p.items()) + fsum(
        abs(z) for i, z in q.items() if i not in p)


def marginal(p, key):
    ret = defaultdict(float)
    for point, x in p.items():
        ret[key(point)] += x
    return dict(ret)


def markov(p):
    pa = marginal(p, lambda s: s[0])
    py = marginal(p, lambda s: (s[0], s[1]))
    pz = marginal(p, lambda s: (s[0], s[2]))
    return {(a, y, z): u*v/pa[a] for (a, y), u in py.items()
            for (b, z), v in pz.items() if a == b}


def band_checks(n, k, d):
    """Enumerate visible records, hidden gap points, and labels touching both."""
    states = range(n)
    half = mat(n, lambda i, j: float(i == j)+.2*(1+i+j)/n)
    W = {1: half}
    for i in range(2, d*k+5):
        W[i] = mm(W[i-1], half)
    pts = list(product(states, repeat=d*k))

    def a(point, j=0):
        if d == 4:
            return (point[d*j]+point[d*j+1])%n
        return (point[d*j+d-2]+point[d*j+d-1])%n

    def visible(point):
        return tuple(point[d*j:d*j+d-1] for j in range(k))

    def hidden(point):
        return point[d-1::d]

    def law(grid):
        p = {v: mul(W[j][x][y] for j, x, y in zip(grid, v, v[1:]+v[:1]))
             for v in pts}
        total = fsum(p.values())
        near(total, tr(W[sum(grid)]))
        return p, {v: t/total for v, t in p.items()}

    grid = [1]*(d*k)
    raw, p = law(grid)
    fibre = marginal(p, lambda v: (a(v), hidden(v)))
    channels = [marginal(p, lambda v: (a(v), visible(v)[i], hidden(v))) for i in range(k)]
    for v, prob in p.items():
        cell = a(v), hidden(v)
        rec = fibre[cell]*mul(ch[a(v), y, hidden(v)]/fibre[cell]
                             for ch, y in zip(channels, visible(v)))
        near(prob, rec)
    total_defect = 0.
    for i in range(k):
        cur, left = raw, grid[:]
        for j in [(d*i-1)%(d*k), d*i+d-2]:
            V = W[sum(left)-1]
            target = 2 if d == 4 else 3
            left[j] = target
            other, prob = law(left)
            direct = sum((sqrt(half[u][v])-sqrt(W[target][u][v]))**2 * V[u][v]
                         for u, v in product(states, repeat=2))
            near(h2(cur, other), direct)
            T = norm2(sub(half, W[target]))
            assert direct <= T+sqrt(T*norm2(sub(V, W[target])))+1e-7
            cur = other
        small = channels[i]
        j = 0 if d == 4 else (i+1)%k
        assert left[d*j if d == 4 else d*j+d-2] == 1
        mid = marginal(p, lambda v: (a(v, j), visible(v)[i], hidden(v)))
        alt = marginal(prob, lambda v: (a(v, j), visible(v)[i], hidden(v)))
        near(sum(alt.values()), 1)
        mismatch = sum(t for v, t in p.items() if a(v) != a(v, j))
        assert h2(small, mid) <= 2*mismatch+1e-7
        assert h2(mid, alt) <= h2(p, prob)+1e-7
        assert sqrt(h2(small, alt)) <= sqrt(2*mismatch)+sqrt(h2(p, prob))+1e-7
        M, N = markov(small), markov(alt)
        near(sum(M.values()), 1)
        near(sum(N.values()), 1)
        assert h2(M, N) <= 2*h2(small, alt)+1e-7
        info = sum(u*log(u/N[t]) for t, u in alt.items())
        assert h2(alt, N) <= info+1e-7
        lhs = h2(small, M)
        rhs = (sqrt(max(0, info))+(1+sqrt(2))*sqrt(h2(small, alt)))**2
        assert lhs <= rhs+1e-7
        total_defect += lhs
    joint = marginal(p, lambda v: (a(v), visible(v)))
    pa = marginal(p, a)
    py = [marginal(p, lambda v: (a(v), visible(v)[i])) for i in range(k)]
    q = {(j, Y): pa[j]*mul(row[j, y]/pa[j] for row, y in zip(py, Y))
         for j, Y in joint}
    near(sum(q.values()), 1)
    assert norm1(joint, q) <= 10*total_defect+1e-7
    return len(pts)


def verify_readme():
    path = Path(__file__).with_name("README.md")
    doc = path.read_text(encoding="utf8")
    tags = re.findall(r"\\tag\{L(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, len(tags)+1)), tags
    for target in re.findall(r"\]\(([^)]*\.md)\)", doc):
        assert (path.parent/target).is_file(), target
    print(f"README: {len(tags)} numbered equations, all local references present")


def main():
    tests = [seam_test(*args) for args in [(2, 2, 2), (3, 2, 2), (2, 3, 2),
                                            (2, 2, 3), (2, 3, 3)]]
    print(f"L4–L9: {sum(a for a, _ in tests)} exact shifts over "
          f"{sum(b for _, b in tests)} band records")
    print(f"L10–L14: {extrapolation()} scalar bounds and 50 geometry checks")
    for m, c, average in product([3, 4, 5], [.25, .9, 2.1], [False, True]):
        transverse_checks(m, c, average)
    print("L17–L25: 18 projected and unprojected heat kernels")
    used = sum(many_thresholds(n, m) for n, m in product([4, 6, 8], [1, 2, 5, 16]))
    print(f"L24–L25: 12 multiple-threshold tests with {used} nonempty hats")
    samples = list(product([2, 3], repeat=3))+[(2, 2, 4), (2, 3, 4), (3, 2, 4)]
    total = sum(band_checks(n, k, d) for n, k, d in samples)
    print(f"L26–L28: {total} joint midpoint and endpoint records across {len(samples)} models")
    print(f"Sharpness: {heat_sharpness()} angular diffusion tests")
    verify_readme()


if __name__ == "__main__":
    main()

