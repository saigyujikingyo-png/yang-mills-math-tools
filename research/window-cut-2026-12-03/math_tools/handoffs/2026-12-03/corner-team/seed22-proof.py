"""Offline checks for seed22-proof.md. Python 3 standard library, no file writes."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, log, pi, sin, sqrt


def plus(p, i, d=1):
    return tuple(x + d * (j == i) for j, x in enumerate(p))


def face(p, i, j):
    return {(p, i), (p, j), (plus(p, i), j), (plus(p, j), i)}


def check_faces():
    origin = (0, 0, 0)
    f = face(origin, 0, 2) | face(origin, 1, 2)
    f1 = set(f)
    for p, i in f:
        for j in range(3):
            if i != j:
                f1.update(face(p, i, j), face(plus(p, j, -1), i, j))
    assert (len(f), len(f1)) == (7, 44)
    for p in product(range(-2, 3), repeat=3):
        if p != origin:
            assert {(p, 0), (plus(p, 2), 0)} - f
    shifts = {tuple(u - v for u, v in zip(p, q)) for p, i in f for q, j in f if i == j}
    assert shifts == {origin, (1, -1, 0), (-1, 1, 0)} | {
        plus(origin, i, d) for i in range(3) for d in (-1, 1)}
    assert len(shifts) == 9 and 2**len(shifts) == 512
    out = []
    for r in (1, 2, 5, 13):
        edges = set(product(product(range(r), repeat=3), range(3)))
        cross = 0
        for p in product(range(-1, r), repeat=3):
            for i, j in combinations(range(3), 2):
                s = face(p, i, j)
                cross += bool(s & edges) and bool(s - edges)
        assert (len(edges), cross) == (3 * r**3, 12 * r**2 - 3 * r)
        out.append((r, cross))
    print("F, F1 =", len(f), len(f1), "  (side, crossing faces) =", out)


def solve_det(rows, rhs=None):
    """Exact Gaussian elimination with an optional right hand side."""
    n = len(rows)
    a = [[Q(x) for x in row] + [Q(0 if rhs is None else rhs[i])]
         for i, row in enumerate(rows)]
    d = Q(1)
    for j in range(n):
        k = next((i for i in range(j, n) if a[i][j]), None)
        if k is None:
            return Q(0), None
        if k != j:
            a[k], a[j] = a[j], a[k]
            d = -d
        p = a[j][j]
        d *= p
        a[j] = [v / p for v in a[j]]
        for i in range(n):
            if i != j:
                q = a[i][j]
                a[i] = [u - q * v for u, v in zip(a[i], a[j])]
    return d, [row[-1] for row in a]


def check_deconvolution():
    # Eight quaternion unit vectors ±e_i. At beta=log(2), K is rational.
    nodes = list(product(range(4), (-1, 1)))
    k = [[Q(2) ** (s * t * (i == j)) for j, t in nodes] for i, s in nodes]
    assert solve_det(k)[0] == Q(1377, 256)
    ell = [Q(3 * i + 2, i + 5) for i in range(8)]
    eta = [Q(j + 1, 36) for j in range(8)]
    assert sum(eta) == 1

    def posterior(kernel):
        z = [sum(ell[i] * kernel[i][j] for i in range(8)) for j in range(8)]
        joint = [[ell[i] * kernel[i][j] * eta[j] / z[j] for j in range(8)]
                 for i in range(8)]
        assert all(sum(row[j] for row in joint) == eta[j] for j in range(8))
        return [[x / sum(row) for x in row] for row in joint]

    m = posterior(k)
    residual = [Q((-1)**j * (2 * j + 1), 7 + j) for j in range(8)]
    response = [sum(x * y for x, y in zip(row, residual)) for row in m]
    d, recovered = solve_det(m, response)
    assert d > 0 and recovered == residual
    rank_one = posterior([[Q(1)] * 8 for _ in range(8)])
    assert solve_det(rank_one)[0] == 0 and all(row == eta for row in rank_one)
    print("electric det =", solve_det(k)[0], "  exact conditional recovery, beta=0 failure OK")


def info_and_mse(s):
    # Y is uniform on ±1. T|Y and X|Y,T are both nonuniform binary laws.
    # Integrate the conditional log likelihood ratio and posterior mean
    # difference directly. This tests the factor 2 in the entropy identity.
    n = 1600
    step = 24 / n
    root = sqrt(s)
    norm = 1 / sqrt(2 * pi)
    info = 0.0
    mse = 0.0
    for i in range(n + 1):
        o = -12 + i * step
        weight = (1 if i in (0, n) else 2 if i % 2 == 0 else 4) * step / 3
        f = norm * exp(-0.5 * (o - root)**2)
        g = norm * exp(-0.5 * (o + root)**2)

        def density_mean(a):
            p = a * f + (1 - a) * g
            return p, (a * f - (1 - a) * g) / p

        for y in (-1, 1):
            q = 0.5 + 0.1 * y
            p0, m0 = density_mean(0.5 + 0.1 * y + 0.2 * (2 * q - 1))
            for t, mass in ((1, q), (-1, 1 - q)):
                p, m = density_mean(0.5 + 0.1 * y + 0.2 * t)
                w = weight * 0.5 * mass * p
                info += w * log(p / p0)
                mse += w * (m - m0)**2
    return info, mse


def check_gaussian():
    errors = []
    h = 0.0001
    for s in (0.25, 1.0, 2.25):
        info, mse = info_and_mse(s)
        twice_derivative = (info_and_mse(s + h)[0] - info_and_mse(s - h)[0]) / h
        errors.append(abs(twice_derivative - mse))
        assert info > 0 and mse > 0 and errors[-1] < 2e-8
    print("Gaussian side information max |2 I' - E diff^2| = %.3g" % max(errors))


def gram(times, spectrum):
    return [[sum(w * (x**(n - j) - x**(n + j)) for x, w in spectrum)
             for n in times] for j in range(1, len(times) + 1)]


def check_sparse():
    spectrum = [(Q(i, 7), Q(i, 28)) for i in range(1, 8)]
    rows = []
    for times in [(173,), (3, 59), (6, 19, 33), (8, 14, 29, 49)]:
        r = len(times)
        d = solve_det(gram(times, spectrum))[0]
        assert d * (-1)**(r * (r - 1) // 2) > 0
        # Even a positive transfer is insufficient with too few support points.
        assert solve_det(gram(times, spectrum[:r - 1] + spectrum[-1:]))[0] == 0
        rows.append((times, 1 if d > 0 else -1))

    # Independently compute the r=3 cross matrix on a finite positive
    # reversible Markov chain with four Hadamard eigenvectors.
    signs = [(1, u, v, u * v) for u, v in product((-1, 1), repeat=2)]
    eig = (Q(1), Q(1, 8), Q(1, 5), Q(1, 3))
    p = [[sum(x * y * z for x, y, z in zip(a, b, eig)) / 4 for b in signs]
         for a in signs]
    assert all(min(row) > 0 and sum(row) == 1 for row in p)
    powers = [[Q(1), Q(1), Q(1), Q(-1)]]
    for _ in range(18):
        powers.append([sum(x * y for x, y in zip(row, powers[-1])) for row in p])

    def dot(i, j):
        return sum(x * y for x, y in zip(powers[i], powers[j])) / 4

    times = (4, 5, 15)
    m = [[dot(0, n-j) - dot(j, n) for n in times] for j in (1, 2, 3)]
    assert m == gram(times, [(x, Q(1, 4)) for x in eig])
    assert solve_det(m)[0] < 0
    print("sparse cross determinant signs =", rows, "  finite chain and rank loss OK")


def check_residual():
    atoms = [(Q(1, 9), Q(1, 5)), (Q(1, 2), Q(1, 4)), (Q(8, 9), Q(1, 2)),
             (Q(1), Q(1, 20))]
    assert sum(w for _, w in atoms) == 1

    def c(j):
        return sum(w * x**j for x, w in atoms)

    ratios = []
    for n in (1, 2, 3, 7, 19, 91):
        rho = c(2*n+1) / c(2*n)
        dn = rho * (c(n-1)-c(n+1)) - c(n) + c(n+2)
        def norm2(j):
            return sum(w*x**(2*j)*(x-rho)**2 for x, w in atoms)
        r2 = norm2(n)
        assert r2 == c(2*n+2) - rho*c(2*n+1)
        lower = (1+rho) * rho**(-n-1) * r2
        assert dn >= lower > 0 and r2 * norm2(0) >= norm2(n-1) * norm2(1)
        ratios.append(float(dn/lower))
    print("residual secant and tilt exact; smallest D/lower = %.9g" % min(ratios))


def check_quantizer():
    # The first coordinate of a Haar point on S^3 has variance 1/4 and
    # Lipschitz constant 1. Integrate angular bins exactly up to trig roundoff.
    # Check the stronger real scalar Poincare bound before likelihood losses.
    scaled = []
    for m in (1, 2, 3, 8, 31, 512):
        for folds in (1, 3):
            mass = [0.0] * m
            first = [0.0] * m
            for i in range(m * folds):
                a, b = i*pi/(m*folds), (i+1)*pi/(m*folds)
                mass[i % m] += (b - a - (sin(2*b)-sin(2*a))/2) / pi
                first[i % m] += 2*(sin(b)**3-sin(a)**3)/(3*pi)
            assert abs(sum(mass)-1) < 1e-12 and abs(sum(first)) < 1e-12
            mse = 0.25 - sum(z*z/w for z, w in zip(first, mass))
            assert mse * m*m >= 3*(0.25**2)/64
            scaled.append(mse * m*m)
    print("9 translated signs, at most 512 patterns; min M^2*Haar bin MSE = %.9g" % min(scaled))


def check_direction_warning():
    # b,x independent uniform in [0,1]. Conditional covariance of (x,bx).
    for b in (Q(0), Q(1, 3), Q(1)):
        assert solve_det([[Q(1, 12), b/12], [b/12, b*b/12]])[0] == 0
    d = solve_det([[Q(1, 12), Q(1, 24)], [Q(1, 24), Q(1, 36)]])[0]
    assert d == Q(1, 1728)
    print("rotating null vector: det E[conditional covariance] =", d)


if __name__ == "__main__":
    check_faces()
    check_deconvolution()
    check_gaussian()
    check_sparse()
    check_residual()
    check_quantizer()
    check_direction_warning()
