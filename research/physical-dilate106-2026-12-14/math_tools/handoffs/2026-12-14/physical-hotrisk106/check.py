"""Exact finite controls and deterministic scalar diagnostics for README.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, cos, exp, factorial, fsum, lcm, log, log1p, pi, prod, sqrt


def determinant(a):
    """Bareiss elimination for a positive definite integer matrix."""
    a = [row[:] for row in a]
    previous = 1
    for j in range(len(a) - 1):
        pivot = a[j][j]
        assert pivot > 0
        for k in range(j + 1, len(a)):
            for m in range(j + 1, len(a)):
                value = a[k][m] * pivot - a[k][j] * a[j][m]
                a[k][m], rest = divmod(value, previous)
                assert rest == 0
        previous = pivot
    assert a[-1][-1] > 0
    return a[-1][-1]


def scalar_matrix(t, x, shift, diagonal=False):
    """Mass^2=1. Columns (t,shift),(0,x). Two spectators have lengths 2 and 1."""
    if diagonal:
        assert t % 2 == x % 2 == shift % 2 == 0
    points = [(a, b, c, d)
              for a, b, c, d in product(range(t), range(x), range(2), range(1))
              if not diagonal or (a - b) % 2 == 0]
    lookup = {p: i for i, p in enumerate(points)}
    axes = [(1, -1), (1, 1)] if diagonal else [(1, 0), (0, 1)]
    steps = [(i, j, 0, 0) for i, j in axes] + [(0, 0, 1, 0), (0, 0, 0, 1)]
    a = [[0] * len(points) for _ in points]
    for i, (u, v, y, z) in enumerate(points):
        a[i][i] = 9
        for (du, dv, dy, dz), sign in product(steps, (-1, 1)):
            winding, first = divmod(u + sign * du, t)
            other = (v + sign * dv - winding * shift) % x
            idx = lookup[first, other, (y + sign * dy) % 2, (z + sign * dz) % 1]
            a[i][idx] -= 1
    assert a == [list(col) for col in zip(*a)]
    return determinant(a)


def two_cuts():
    # Z = det^(-1/2) times the same volume factor throughout each comparison.
    checks = 0
    for q, s in product((4, 8, 12), (1, 2)):
        x = s * q
        plain = scalar_matrix(s, x, 0)
        angle = scalar_matrix(s, x, s)
        smaller = scalar_matrix(2 * s, x // 2, 0)
        half = scalar_matrix(s, x, x // 2)
        assert angle == scalar_matrix(2 * s, x, 0, True)
        assert smaller == scalar_matrix(2 * s, x, -2 * s, True)
        assert half == scalar_matrix(x // 2, 2 * s, s)
        assert plain < angle <= smaller < half
        assert (angle == smaller) == (q == 4 and s == 1)
        checks += 1
    # (8) on equal-parity diagonal slices. Physical spacing is 1/L.
    for L, t in ((4, 2), (6, 4), (8, 3), (8, 5)):
        assert scalar_matrix(t, L, L - t) == scalar_matrix(L, 2 * t, L - 2 * t, True)
        checks += 1
    print("massive Gaussian determinants, exact two-cut tests", checks)


def lagrange_and_lcm():
    for W in (8, 12, 16, 32, 48):
        L, R = 1, 0
        while L < W**5:
            R += 1
            L = lcm(L, R)
        assert W**5 <= L <= R * W**5
        assert all(L % comb(R, j) == 0 for j in range(R + 1))
        assert L * (R + 1) >= 2**R
        # Scaled displacement j^2+error, odd nodes are ordinary.
        t = Q(1, 2) + Q(1, 4 * W)
        step = Q(16, L)
        nodes = []
        for j in range(1, W + 1):
            y = t + j * j * step
            if j % 2:
                node = Q(round(L * y), L)
                assert (node * L).denominator == 1
            else:
                node = Q(L, 2 * round(L / (2 * y)))
                assert (Q(L, 2) / node).denominator == 1
            assert abs((node - y) / step) <= Q(1, 4)
            assert t < node <= Q(1, 2) + Q(1, W)
            nodes.append(node)
        weights = []
        for j, x in enumerate(nodes, 1):
            c = prod((y - t) / (y - x) for y in nodes if x != y)
            assert 0 < (-1) ** (j - 1) * c <= 4
            ideal = prod(Q(i * i, abs(i * i - j * j)) for i in range(1, W + 1) if i != j)
            assert ideal == Q(2 * factorial(W) ** 2, factorial(W - j) * factorial(W + j))
            weights.append(c)
        for d in range(min(W, 8)):
            assert sum(c * (y - t) ** d for c, y in zip(weights, nodes)) == int(d == 0)
    for a, count in product(range(4, 80), range(1, 18)):
        values = range(a, a + count + 1)
        assert lcm(*values) * factorial(count) >= prod(values) >= a ** (count + 1)
    print("quadratic interpolation nodes, signed weights and divisibility OK")


def real_area_mesh():
    # Ratios replace logarithms. A net step 2^k/3^l stays between 1/3 and 6.
    for N in range(4, 121):
        pairs = [(Q(2**k, 3**j), k, j)
                 for k in range(1, N+1)
                 for j in range(max(0, int(k*log(2)/log(3))-1), int(k*log(2)/log(3))+2)]
        ratio, k, j = min(pairs, key=lambda v: max(v[0], 1/v[0]))
        assert max(ratio, 1/ratio)**N <= 3 and ratio != 1
        prefix = Q(1)
        taken = 0
        for _ in range(k):
            prefix *= 2
            assert 1 <= prefix < 6
            if prefix >= 3:
                prefix /= 3
                taken += 1
        assert j in (taken, taken+1) and prefix / 3**(j-taken) == ratio
    for count in range(2, 31):
        for t in (Q(1, 7), Q(1, 2), Q(1)):
            for j in range(1, count+1):
                weight = prod((t+i-1)/(i-j) for i in range(1, count+1) if i != j)
                assert abs(weight) <= comb(count, j)
    print("bounded real-area paths and equispaced interpolation OK")


def long_box():
    for T, s, delta, j in product((16, 31, 128), (Q(1), Q(5, 4), Q(2)),
                                  (Q(1, 2), Q(1, 8)), range(3)):
        u = Q(T, 2**j)
        y, z = (2 * s if j else s), (2 * s if j == 2 else s)
        assert u * s * y * z == T * s**3 == u / 2 * (2 * s) * y * z
        assert u >= 4 and s - delta >= Q(1, 2) and u / 2 - delta >= 1
        assert 2 * u - 1 <= 2 * T
        assert u * y * z <= 16 * T and 2 * s * y * z <= 64
    for k in range(30):
        # theta_j^-3 = 64*2^(k-j) in the reverse transport.
        total = sum(4**j * 64 * 2**(k-j) for j in range(k + 1))
        assert total <= 128 * 4**k
    print("long-box times and reverse expansion factors OK")


def matrix_power(a, n):
    def multiply(x, y):
        cols = list(zip(*y))
        return [[sum(v * w for v, w in zip(row, col)) for col in cols] for row in x]
    b = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        b = multiply(b, a)
    return b


def positive_laws(a, half_permutation):
    # Each integer matrix is the positive half-circle kernel at time 1.
    # Accumulate the exact masses via (A^2+B^2) U=2AB, (A^2+B^2) F=(A-B)^2.
    states = range(len(a))
    b = matrix_power(a, 32)
    overlap = [[0, 0, 0] for _ in range(3)]

    def add(i, left, right):
        overlap[i][0] += 2 * left * right
        overlap[i][1] += (left - right)**2
        overlap[i][2] += left * left + right * right

    for x, y in product(states, repeat=2):
        add(0, a[x][y], a[x][half_permutation[y]])
        for z, w in product(states, repeat=2):
            add(1, a[x][y] * a[z][w], a[x][w] * a[z][y])
            add(2, a[x][y] * b[z][w], a[z][w] * b[x][y])
    assert all(0 <= u <= total and u + f == total for u, f, total in overlap)
    ratios = [Q(u, total) for u, _, total in overlap]
    trace = {}
    for t in (2, 4, 33, 64):
        mat = matrix_power(a, t)
        trace[t] = sum(mat[i][i] for i in states)
    seam = sum(matrix_power(a, 2)[i][half_permutation[i]] for i in states)
    assert ratios == [Q(seam, trace[2]), Q(trace[4], trace[2]**2),
                      Q(trace[33]**2, trace[2] * trace[64])]
    return ratios


def finite_wilson():
    # Z_2, spatial lengths (2,1,1), all four axes have the same plaquette weight.
    # Fix a tree link. The slice is a holonomy h and two pairs of spectator loops.
    def face(p):
        return 2 if p == 1 else 1

    signs = (-1, 1)
    pairs = list(product(signs, repeat=2))
    holonomy = [[sum(face(g) * face(g * h * k) for g in signs)
                 for k in signs] for h in signs]
    loops = [[face(x*y) * face(z*w) * face(x*z) * face(y*w)
              for z, w in pairs] for x, y in pairs]
    # Reconstruct every full transfer entry by summing both temporal links.
    # Slice factors from the yz plaquettes, Haar factors and the common
    # 2-to-1 temporal link sum are independent of the slice configurations.
    states = list(product(range(2), range(4), range(4)))
    for (i, j, k), (ii, jj, kk) in product(states, repeat=2):
        h, hh = signs[i], signs[ii]
        x, y = pairs[j]
        z, w = pairs[k]
        xx, yy = pairs[jj]
        zz, ww = pairs[kk]
        calc = 0
        for g, gg in product(signs, repeat=2):
            flux = (g*gg, g*gg*h*hh, x*xx, y*yy, z*zz, w*ww, x*y, z*w, xx*yy, zz*ww)
            calc += prod(map(face, flux))
        assert calc == 2 * holonomy[i][ii] * loops[j][jj] * loops[k][kk]
    h = positive_laws(holonomy, [0, 1])
    c = positive_laws(loops, [pairs.index((y, x)) for x, y in pairs])
    half, r, agreement = (u*v*v for u, v in zip(h, c))
    assert 0 < half < 1 and 0 < r < 1 and 0 < agreement < 1
    print("finite Z2 Wilson, 1024 entries and three positive integrals OK",
          "(p,r,j)", *(round(float(v), 8) for v in (1-half, r, 1-agreement)))


def critical_r(M):
    # A=1. The equation r+1.5 log(2*pi*r)=3 log M is strictly increasing.
    lo, hi = 0.0, 3 * log(M)
    for _ in range(64):
        r = (lo + hi) / 2
        if r + 1.5 * log(2*pi*r) > 3 * log(M):
            hi = r
        else:
            lo = r
    return (lo + hi) / 2


def scalar_weights(M):
    r = critical_r(M)
    t = r / M
    theta = sqrt(r) / M
    step = 2*pi*t
    n = ceil((28 + 3*log(M)) / step)
    # Tail of every real log K^theta.  The max-norm shell j has 24j^2+2 points.
    u = exp(-step)
    j = n + 1
    s2 = j*j / (1-u) + 2*j*u / (1-u)**2 + u*(1+u)/(1-u)**3
    tail = u**j * (24*s2 + 2/(1-u)) / (1-exp(-r))
    assert tail < 1e-8
    two = Counter()
    for y, z in product(range(n + 1), repeat=2):
        two[y*y+z*z] += (1 + int(y > 0)) * (1 + int(z > 0))
    energies = [exp(-sqrt(r*r+step*step*k)) for k in range(3*n*n + 1)]
    vectors = []
    for x in range(n + 1):
        co = cos(2*pi*x*theta)
        parity = (-1)**x
        h, hhalf, htheta, variance, even = [], [], [], [], []
        for yz, count in two.items():
            p = energies[x*x + yz]
            h.append(-count * log1p(-p))
            hhalf.append(-count * log1p(-parity*p))
            htheta.append(-count * log1p(p*p - 2*p*co)/2)
            variance.append(count * (2*pi*x*theta)**2 * p / (1-p)**2)
            even.append(-count * log1p(-p*p) / 2)
        vectors.append(tuple((1 + int(x > 0)) * fsum(v) for v in (h, hhalf, htheta, variance, even)))
    plain, half, moving, variance, even = map(fsum, zip(*vectors))
    assert 0.9 < plain < 1.7 and 0 < half < 0.002 and 0.4 < moving < 1
    assert abs(half - even) < 1e-4
    assert 1 < variance < 4
    print(f"M={M:3}  r={r:.6f}  log K={plain:.6f}  log K(1/2)={half:.2e}"
          f"  log K(sqrt(r)/M)={moving:.6f}  scaled variance={variance:.6f}"
          f"  half-even={half-even:.2e}  log-trace tail<={tail:.2e}")
    return plain, variance


if __name__ == "__main__":
    two_cuts()
    lagrange_and_lcm()
    real_area_mesh()
    long_box()
    finite_wilson()
    readings = [scalar_weights(m) for m in (32, 64, 128)]
    assert all(x > y > 1 for a,b in zip(readings, readings[1:]) for x,y in zip(a,b))

