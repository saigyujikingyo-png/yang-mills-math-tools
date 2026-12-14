"""One-arm check. Standard library only, no network, no file writes."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import exp, log, pi, sin
from random import Random

RNG = Random(20261214)


def square(a):
    columns = list(zip(*a))
    return [[sum(c * d for c, d in zip(x, y)) for y in columns] for x in a]


def h(t):
    assert t >= 0
    return 1 - max(0, 1 - t) ** 2


def z2_wilson():
    # 2x2 spatial torus, beta=log 2.  Shift the first spatial axis by 1.
    # Site x+2*y.  Two positive edges per site, including distinct wrap edges.
    edges = [(v, v ^ (1 << a)) for v in range(4) for a in range(2)]
    masks = sorted({sum((((g >> v) ^ (g >> w)) & 1) << j
                        for j, (v, w) in enumerate(edges)) for g in range(16)})
    gauge = lambda x: min(x ^ g for g in masks)
    states = sorted({gauge(x) for x in range(256)})
    assert len(masks) == 8 and len(states) == 32
    shift = lambda x: gauge(sum(((x >> j) & 1) << (j ^ 2) for j in range(8)))
    tau = [states.index(shift(x)) for x in states]
    assert all(tau[tau[i]] == i for i in range(32))

    def mag(x):
        good = 0
        for v in range(4):
            ids = [2*v, 2*(v^1)+1, 2*(v^2), 2*v+1]
            good += (sum((x >> j) & 1 for j in ids) % 2 == 0)
        return 2 ** good

    def electric(x, y):
        return sum(4 ** (8 - (x ^ y ^ g).bit_count()) for g in masks)

    # Common factors omitted identically in all kernel entries.
    T = [[mag(x)*mag(y)*electric(x, y) for y in states] for x in states]
    assert len({electric(0, y) for y in states}) > 1
    assert all(T[i][j] == T[tau[i]][tau[j]] for i in range(32) for j in range(32))
    K = square(T)
    Z = sum(v*v for row in K for v in row)
    rho = Q(sum(K[i][j]*K[i][tau[j]] for i in range(32) for j in range(32)), Z)
    assert Q(sum(square(K)[i][tau[i]] for i in range(32)), Z) == rho

    # Two one-step cuts.  Sum over every physical z, including fixed points.
    hist = Counter()
    full_loss = Q(0)
    for x, y in product(range(32), repeat=2):
        a, b = K[x][y], K[x][tau[y]]
        full_loss += max(a-b, 0)**2
        totals = [0, 0]
        for z in range(32):
            f, g = [sum(T[x][v] * T[v][w] for v in (z, tau[z]))
                    for w in (y, tau[y])]
            totals[0] += f
            totals[1] += g
            hist[f, g] += a
        assert totals == [2*a, 2*b]
    assert full_loss / Z == 1-rho
    clipped = sum(Q(a*f, 2*Z) * h(Q(g, f)) for (f, g), a in hist.items())
    wrong = sum(Q(a*f, 2*Z)*Q(2*f*g, f*f+g*g) for (f, g), a in hist.items())
    anti = sum(Q(a*f, 2*Z)*Q(f+g, 2*f) for (f, g), a in hist.items())
    assert anti == (1+rho)/2 and 0 < clipped < rho < 1 and wrong != rho
    print("Z2 2x2x4 exact Wilson, rho =", rho)
    print("  cut credit %.12g, wrong orbit substitution %.12g, rho %.12g"
          % (float(clipped), float(wrong), float(rho)))


def nonabelian_gauge():
    # Natural faithful permutation representation of S3, beta=3 log 2.
    group = list(permutations(range(3)))
    mul = [[group.index(tuple(x[i] for i in y)) for y in group] for x in group]
    inv = [row.index(0) for row in mul]
    weight = [2 ** sum(i == a for i, a in enumerate(x)) for x in group]
    assert mul[1][2] != mul[2][1]
    edges = [(v, v ^ (1 << a)) for v in range(4) for a in range(2)]
    def act(x, g):
        return [mul[mul[g[v]][a]][inv[g[w]]] for a, (v, w) in zip(x, edges)]
    def tr(x):
        return [x[j^2] for j in range(8)]
    def electric(x, y):
        total = 0
        for g in product(range(6), repeat=4):
            b = 1
            for a, c in zip(x, act(y, g)):
                b *= weight[mul[a][inv[c]]]
            total += b
        return total
    diffs = 0
    for _ in range(8):
        x, y = [[RNG.randrange(6) for _ in range(8)] for _ in range(2)]
        r, s = [[RNG.randrange(6) for _ in range(4)] for _ in range(2)]
        values = [electric(x, y), electric(x, tr(y))]
        for d, v in enumerate([y, tr(y)]):
            assert electric(act(x, r), act(v, s)) == values[d]
            assert electric(tr(x), tr(v)) == values[d]
        diffs += values[0] != values[1]
    assert diffs > 0
    # Independent incident gauges would give the same product for every x,y.
    assert all(sum(weight[mul[a][inv[c]]] for a in range(6)) == sum(weight)
               for c in range(6))
    print("S3 exact common-vertex sums over 6^4 gauges, shift distinguished", diffs, "/ 8")


def fourier_check():
    # Two orbits in C12, a strictly positive symmetric PSD transfer.
    m = 12
    half = m//2
    T0 = [[[RNG.randrange(1, 15) for _ in range(m)] for j in range(2)]
          for i in range(2)]
    states = range(2*m)
    shift = lambda x, d: (x//m)*m+(x+d) % m
    B = [[T0[i//m][j//m][(j-i) % m] + 130*(i == j) for j in states] for i in states]
    T = [[sum(a*b for a, b in zip(B[i], B[j])) for j in states] for i in states]
    K = square(T)
    Z = sum(a*a for row in K for a in row)
    rho = [Q(sum(K[i][j]*K[i][shift(j, d)] for i in states for j in states), Z)
           for d in range(m)]
    # Exact spectra in Q(sqrt(3)), with the two coefficients stored separately.
    c0 = [2, 0, 1, 0, -1, 0, -2, 0, -1, 0, 1, 0]
    c1 = [0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1]
    def cosine_sum(vec, q):
        return tuple(sum(vec[d]*row[(d*q) % m] for d in range(m)) / Q(2*m)
                     for row in (c0, c1))
    exact_spectrum = [cosine_sum(rho, q) for q in range(m)]
    assert sum(a for a, _ in exact_spectrum) == 1
    assert sum(b for _, b in exact_spectrum) == 0
    assert 2*sum(a for a, _ in exact_spectrum[1::2]) == 1-rho[half]
    assert sum(b for _, b in exact_spectrum[1::2]) == 0
    w0 = sum(rho)/m
    assert exact_spectrum[0] == (w0, 0)

    clipped = [Q(0) for _ in range(m)]
    anti1 = anti2 = bound = slope = no_cuts = gain = Q(0)
    cross = [0]*m
    orbit_exact = Q(0)
    wrong = Q(0)
    for x, y in product((0, m), states):
        # Simultaneous shift invariance gives a factor m.
        k = [K[x][shift(y, d)] for d in range(m)]
        profiles = [[sum(T[x][z+t]*T[z+t][shift(y, d)] for t in range(m))
                     for d in range(m)] for z in (0, m)]
        assert all(sum(f[d] for f in profiles) == k[d] for d in range(m))
        base = Q(m*k[0]*k[0], Z)
        no_cuts += base*Q(sum(k), m*k[0])**2
        orbit_exact += base*Q(sum(k[d]*k[(d+half)%m] for d in range(m)), sum(a*a for a in k))
        # (A10), first in lag space. No independence between two cuts on one arm.
        for f, g in product(profiles, repeat=2):
            for d in range(m):
                cross[d] += sum(f[t]*g[(t+d) % m] for t in range(m))
        for f in profiles:
            weight = Q(m*k[0]*f[0], Z)
            r = Q(f[half], f[0])
            slope += weight * (1 - 2*r/(1+r))**2
            bound += weight * (1 - min(1, r))**2
            diff = max(0, 1-r)-max(0, 1-Q(k[half], k[0]))
            gain += weight*diff*diff
            anti1 += weight*Q(sum(f), m*f[0])
            anti2 += weight*Q(sum(f), m*f[0])**2
            wrong += weight*Q(sum(f[d]*f[(d+half) % m] for d in range(m)), sum(a*a for a in f))
            for d in range(m):
                clipped[d] += weight*h(Q(f[d], f[0]))
    assert [Q(a, Z) for a in cross] == rho
    assert anti1 == no_cuts == w0 < anti2
    assert wrong != rho[half] == orbit_exact
    assert 1-rho[half] <= 2*slope and 1-rho[half]+gain <= bound == 1-clipped[half]
    assert all(clipped[d]+clipped[-d] <= 2*rho[d] for d in range(m))
    for K2 in range(2, half+1):
        L = (m+K2-1)//K2
        loss = lambda a: sum(1-clipped[(a+i-j) % m]
                              for i, j in product(range(L), repeat=2)) / (L*L)
        assert 1-rho[half] <= loss(0)+loss(half)
        for q in range(K2, half+1):
            assert (sin(pi*q*L/m)/(L*sin(pi*q/m)))**2 <= 0.25 + 1e-14
    print("C12 two-orbit PSD, exact rho =", rho[half])
    print("  clipped %.10g, projected %.10g, observed E[A0^-2] %.10g > w0 %.10g"
          % tuple(map(float, (clipped[half], 1-2*slope, anti2, w0))))


def certificates():
    for _ in range(300):
        m = 12
        k = [RNG.randint(1, 200) for i in range(m)]
        kap = Q(31, 32)
        approx = [Q(RNG.randint(31*32, 32*32), 1024)*x for x in k]
        ratio = Q(k[m//2], k[0])
        q = approx[m//2]/approx[0]
        assert h(kap*q) <= h(ratio) <= h(q/kap)
        assert float(h(q/kap)-h(kap*q)) <= -log(float(kap))+1e-14
        x, y = k[:2]
        a, b = [RNG.randint(-30, 200) for i in range(2)]
        r = h(Q(max(b, 0), a)) if a > 0 else 0
        assert abs(h(Q(y, x))-r)*x <= 2*(abs(x-a)+abs(y-b))
        def defect(vec):
            return sum((u-v)**2 for u, v in zip(vec[:6], vec[6:]))/Q(sum(u*u for u in vec))
        # (E6) tested without square roots by squaring only when needed.
        D, Dp, e2 = defect(k), defect(approx), 2*(1-kap)**2
        for x, y in ((D, Dp), (kap*kap*Dp, D)):
            assert x <= y+e2 or (x-y-e2)**2 <= 4*y*e2
    print("300 perturbations with exact rational (E4),(E5) enclosure,(E6)")


def lock():
    # Exponents of beta for s <= beta^(1/42), t ~ beta^(1/28).
    r, t, k = Q(1, 42), Q(1, 28), 9
    assert 4*r+11*t-Q(1,2) == -Q(1,84)
    assert 6*r+8*t-Q(1,2) < 0 and Q(9,2)*r+(4-k)*t < 0
    assert 3*t-4*r == Q(1,84)
    tests = 0
    for b in range(2, 11):
        for s in range(1, b+1):
            for mask in range(1 << (b-1)):
                points = [0] + [i for i in range(1,b) if (mask >> (i-1)) & 1] + [b]
                if any(y-x > s for x, y in zip(points, points[1:])):
                    continue
                path = [0]
                while path[-1] < b:
                    path.append(next((x for x in points if x-path[-1] >= s), b))
                count = len(path)-1
                assert count*s <= b+s and max(y-x for x, y in zip(path, path[1:])) <= 2*s
                m = 64*b
                aliases = [0]+[RNG.randrange(m) for x in path[1:-1]]+[0]
                for d in (0, m//2):
                    candidates = {0}
                    shifts = [x-y for x, y in zip(aliases, aliases[1:])]
                    shifts[-1] += d
                    for v in shifts:
                        candidates = {(a+v+u) % m for a in candidates for u in range(1-s, s)}
                    assert (0 in candidates) == (d == 0)
                    tests += 1
    # Numerical Gaussian radial product gap in (L3), independent normal draws.
    v, c, dim, n = 0.74, 0.48, 3, 24000
    value = 0
    for _ in range(n):
        a = [RNG.gauss(0, v**0.5) for i in range(dim)]
        b = [x*c/v+RNG.gauss(0, (v-c*c/v)**0.5) for x in a]
        value += exp(-sum(x*x for x in a+b))
    expected = ((1+2*v)**2-4*c*c)**(-dim/2)
    assert abs(value/n-expected) < 0.005
    print("LOCK exact exponents, %d chain tests, Gaussian sanity %.7f vs %.7f"
          % (tests, value/n, expected))


def rare_and_finite():
    # Finite scalar overlap example only, not a Wilson asymptotic.
    # F_d(z)=1 at z=d, theta elsewhere, m=8.  On n distinct nonzero
    # characters the one-arm second moment matrix has constant diagonal
    # and off-diagonal entries.  Compute its least eigenvalue exactly.
    m, n = 8, 4
    for k in range(2, 26):
        theta = Q(1, 2**k)
        total = 1+(m-1)*theta
        factor = (1-theta)**2/(m*m*total)
        diagonal = factor*(1+(m-1)/theta)
        off_diagonal = factor*(1-1/theta)
        least = diagonal+(n-1)*off_diagonal
        least_cross = diagonal**2-off_diagonal**2
        assert least*theta > Q(1,100)
        assert least_cross*theta**2 > Q(1,3000)
        f0 = [1]+[theta]*(m-1)
        assert sum(f/total*total/(m*f) for f in f0) == 1
        assert sum(f/total*Q((1-theta)**2, m*m*f*f) for f in f0) == diagonal
        assert sum(f/total*Q((1-theta)**2, m*m*f*f)*(-1)**z
                   for z, f in enumerate(f0)) == off_diagonal
    print("24 rare-record scalar controls, smallest one-arm eigenvalue at 2^-25", float(least))
    beta, l = Q(1, 32), 128
    q = 18*beta
    C = 36*beta*1024*l**3*q**(l//2-1)/(1-q)
    assert C < Q(1, 10**6) and C*C/2 < Q(5, 10**13)
    print("Wilson 128*(1,4,8,32), beta=1/32, exact log-cost bound < 5e-13")


if __name__ == '__main__':
    z2_wilson()
    nonabelian_gauge()
    fourier_check()
    certificates()
    lock()
    rare_and_finite()
