"""Exact finite checks for the marked transfer audit. Python 3.10+, no packages."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, lcm, prod
from pathlib import Path
from hashlib import sha256
import sys


def transpose(a):
    return tuple(zip(*a))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def matmul(a, b):
    bt = transpose(b)
    return tuple(tuple(dot(row, col) for col in bt) for row in a)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def power(a, k):
    assert k >= 1
    if k == 1:
        return a
    b = power(matmul(a, a), k // 2)
    return matmul(b, a) if k % 2 else b


def hs2(a):
    return sum(dot(row, row) for row in a)


def shift(v, i):
    return tuple(v[(j - i) % len(v)] for j in range(len(v)))


def rank_one_cycles():
    """Non-selfadjoint positive C_y, flip, order-three twist and diagonal gauge."""
    signs = (1, -1)
    labels = tuple(product(range(3), signs))
    u0 = (F(1, 3), F(2, 3), F(2, 3))
    v0 = (F(2, 7), F(3, 7), F(6, 7))
    a = F(63, 55)
    big = F(10**14)

    def theta(y):
        return y[0], -y[1]

    def s(y, step=1):
        return (y[0] + step) % 3, y[1]

    def u(y):
        return shift(u0 if y[1] == 1 else v0, y[0])

    def v(y):
        return u(theta(y))

    def g(y, z):
        return a * dot(v(y), u(z)) * big ** (y[1] - z[1])

    c = {y: tuple(tuple(a * i * j for j in v(y)) for i in u(y)) for y in labels}
    q = tuple(tuple(sum(c[y][i][j] for y in labels) / 6
                    for j in range(3)) for i in range(3))
    twist = tuple(tuple(int(i == (j + 1) % 3) for j in range(3)) for i in range(3))
    assert transpose(q) == q and all(sum(row) == 1 for row in q)
    assert q[0][0] > q[0][1] == q[0][2] > 0
    for y, z in product(labels, repeat=2):
        assert transpose(c[y]) == c[theta(y)]
        assert matmul(twist, c[y]) == matmul(c[s(y)], twist)
        assert hs2(c[y]) == a**2 == g(y, theta(y)) * g(theta(y), y)
        assert g(y, z) == g(s(y), s(z)) == g(theta(z), theta(y))
        assert hs2(matmul(c[y], c[z])) == g(y, z)**2 * g(z, theta(z)) * g(theta(y), y)
    wrong_twist = 0
    for k in (2, 3, 4):
        total = 0
        for ys in product(labels, repeat=k):
            m = c[ys[0]]
            for y in ys[1:]:
                m = matmul(m, c[y])
            term = trace(matmul(m, twist))
            open_chain = prod(g(y, z) for y, z in zip(ys, ys[1:]))
            assert term == open_chain * g(ys[-1], s(ys[0]))
            wrong_twist += int(term != open_chain * g(ys[-1], s(ys[0], -1)))
            total += term
        assert total / 6**k == trace(matmul(power(q, k), twist))
    assert wrong_twist > 0
    print("rank-one cycles: exact, wrong twist fails on", wrong_twist, "words")


def square_root_loss():
    """All (2) hold with eta. The discrepancy of length three is >= sqrt(eta)/18."""
    for h in (4, 13, 113, 1000):
        t = F(1, h)
        eta = t**2
        r = 2 * eta / (1 + eta**2)
        a = 3 / (2 + r)
        # The squared overlap with label 3 is (1+r)/2. Every cycle enters
        # and leaves that label equally many times, so evaluate in rationals.
        cross = (1 + r) / 2

        def cycle_sum(x):
            return a**3 * (3 + 6*x*x + 12*cross + 6*x*cross) / 27

        second_eigen = a * (1 - r) / 3
        assert cycle_sum(r) == 1 + second_eigen**3
        assert abs(t*t - r*r) <= eta * (1 + t*t)
        ratio = (cycle_sum(t) - cycle_sum(r)) / t
        assert ratio >= F(1, 18)
        assert abs(ratio - F(3, 8)) <= 2*t
    print("sqrt loss: cubic trace ratio at eta=10^-6 =", float(ratio))


def rare_cycles():
    """Two reflected five-cycles model a TV-small but pointwise large defect."""
    labels = [None] + list(product((1, -1), range(5)))

    def theta(i):
        return None if i is None else (-i[0], (-i[1]) % 5)

    for h in (8, 30, 80):
        p = F(1, 2**h)
        mass = {i: p if i is not None else 1 - 10*p for i in labels}

        def g(i, j):
            jump = i is not None and j == (i[0], (i[1]+1) % 5)
            return 1 + int(jump) / p

        for i, j in product(labels, repeat=2):
            assert g(i, j) == g(theta(j), theta(i))
            assert g(i, theta(i)) == 1
        kernel = tuple(tuple(g(i, j)*mass[j] for j in labels) for i in labels)
        for k in (2, 4, 5):
            # True density is one. Since g >= 1, positive excess is L1 error.
            error = trace(power(kernel, k)) - 1
            if k < 5:
                assert error <= 10 * (2**k - 1) * p
            else:
                assert 10 <= error <= 10 + 300*p
    print("rare cycles: L1(2,4) <= 150p, L1(5) >= 10, p=2^-80")


def reflection():
    """Finite nonabelian model, one shared frame tag per vertex on a ring."""
    group = list(permutations(range(3)))
    size = 4

    def mul(x, y):
        return tuple(x[j] for j in y)

    def inv(x):
        return tuple(x.index(i) for i in range(3))

    def mass(x):
        # A central, inversion-invariant, strictly positive law.
        return F(1 + sum(i == j for i, j in enumerate(x)), 12)

    assert sum(map(mass, group)) == 1
    assert mul(group[1], group[2]) != mul(group[2], group[1])
    frames = tuple(tuple(tuple(group[(2*i + j + 3*l) % 6] for l in range(2))
                         for j in range(2)) for i in range(size))
    edges = tuple(tuple(group[(i + 2*l + 1) % 6] for l in range(2)) for i in range(size))
    weights = tuple((F(i+1, 7), F(6-i, 7)) for i in range(size))

    def local(f, e, i, tag, next_tag, out):
        values = []
        for offset in (0, 1):
            src = f[i][tag][offset]
            dst = f[(i+1) % size][next_tag][offset]
            connector = mul(mul(src, e[i][offset]), inv(dst))
            values.append(mass(mul(out, inv(connector))))
        return sum(values) / 2

    def joint(f, e, w, out):
        return sum(prod(w[i][t[i]] * local(f, e, i, t[i], t[(i+1) % size], out[i])
                        for i in range(size)) for t in product((0, 1), repeat=size))

    def unshared(f, e, w, out):
        return prod(sum(w[i][a] * w[(i+1) % size][b] * local(f, e, i, a, b, out[i])
                        for a, b in product((0, 1), repeat=2)) for i in range(size))

    rf = tuple(tuple(tuple(reversed(t)) for t in frames[-i]) for i in range(size))
    re = tuple(tuple(inv(x) for x in reversed(edges[-i-1])) for i in range(size))
    rw = tuple(weights[-i] for i in range(size))
    different = 0
    for i, j in product(range(6), repeat=2):
        out = tuple(group[x] for x in (i, j, 2, 4))
        rout = tuple(inv(x) for x in reversed(out))
        d = joint(frames, edges, weights, out)
        assert d == joint(rf, re, rw, rout)
        different += int(d != unshared(frames, edges, weights, out))
    assert different
    print("S3 shared-frame reflection: exact, independent copies fail on", different, "tests")


def pressure():
    """Keep the time unit fixed in the two simultaneous space boxes."""
    for shape in ((4, 8, 32), (F(1, 3), F(2, 7), F(7, 6)), (1, 1, 1)):
        widths = (*map(F, shape), *(2*F(a) for a in shape), F(1, 2), F(1), F(2), F(4))
        l0 = lcm(*(a.numerator for a in widths))
        denoms = [F(l0)/a for a in widths]
        assert all(d.denominator == 1 for d in denoms)
        r = 16 * lcm(*(int(d) for d in denoms))
        n = F(r * 3**8, l0)
        assert n % 16 == 0 and all((n*a).denominator == 1 for a in widths)
        d = F(l0**4)/prod(shape)
        assert (d/32).denominator == 1
        # Two unknown extensive constants, two unrelated finite-volume remainders.
        A, L, U, V, C, E = map(F, (53, 71, 5, 9, 11, 17))
        log_e = (A/d - (L + U), 8*A/d - (8*L + V))
        per_unit = (C, E)
        D = tuple(x + y for x, y in zip(log_e, per_unit))
        diff = C - E/8 - D[0] + D[1]/8
        assert diff == U - V/8 == U - (2*V)/16
        assert diff != U - (2*V)/8
        assert 1 - F(1, 2)/8 == F(15, 16)
    print("clock and pressure: three rational shapes, factors 1/8, 1/16, 15/16")



def balance():
    """Genuine reversible four-step chain, marked at its two middle endpoints."""
    for n in (16, 256, 65536):
        # T=(I+phi phi^T)/2, phi=(1,1/sqrt(n),...,1/sqrt(n))/sqrt(2).
        # a_xy is the HS norm of (T e_x)(T^2)_xy(T e_y)^T.
        # Test the two diagonal orbit types using rational squares only.
        m = 1 + n.bit_length()
        assert 1 + F(n, 16**(2*(m-1))) <= 2
        norm0_sq = F(5, 8)
        norm1_sq = F(1, 4) + F(3, 8*n)
        cross_lower_sq = F(9*n, 256) * norm1_sq / norm0_sq
        assert cross_lower_sq >= F(9*n, 1024)
        # For alpha_xy^2 the sum over y gives ||T e_x||^2, and similarly
        # for zeta after exchanging x,y. This is the unitary ground-state gauge.
        assert F(5, 8) + F(3, 8) == 1
        assert F(3, 8) + F(1, 4) + n*F(3, 8*n) == 1
    print("balance: unscaled HS norm >= 24, scaled squared norm <= 2, n=65536")


def component_projectors():
    """Check (A5) with a non-normal order-two subgroup of S3."""
    group = tuple(permutations(range(3)))
    identity = group[0]

    def mul(x, y):
        return tuple(x[j] for j in y)

    def inv(x):
        return tuple(x.index(i) for i in range(3))

    def act(x, f):
        return mul(mul(x, f), inv(x))

    def stabilizer(f):
        return [g for g in group if act(g, f) == f]

    labels = (0, 1)
    xy = tuple(product(labels, group))

    def factor(y, z, a):
        return F(1 + ((8*y + 3*z + 5*group.index(a)) % 11), 101)

    lifted = tuple(tuple(factor(y, z, mul(inv(s), t)) for z, t in xy)
                   for y, s in xy)
    plain = tuple(tuple(sum(factor(y, z, g) for g in group) for z in labels)
                  for y in labels)
    assert lifted != transpose(lifted)

    def projector(subgroup):
        return tuple(tuple(F(int(y == z and mul(s, inv(t)) in subgroup), len(subgroup))
                           for z, t in xy) for y, s in xy)

    proj_all = projector(group)
    assert matmul(proj_all, proj_all) == proj_all
    failures = 0
    for f in (identity, group[1], group[3]):
        orbit = {act(g, f) for g in group}
        sg = stabilizer(f)
        proj = projector(sg)
        assert len(orbit)*len(sg) == len(group)
        assert matmul(proj, proj) == proj and matmul(proj, proj_all) == proj_all
        assert matmul(proj, lifted) == matmul(lifted, proj)
        diff = tuple(tuple(i-j for i, j in zip(r, s)) for r, s in zip(proj, proj_all))
        for k in (2, 3, 5):
            integrals = {a: F(0) for a in group}
            for y0 in labels:
                start = {(y0, identity): F(1)}
                for _ in range(k):
                    end = {state: F(0) for state in xy}
                    for (y, g), mass in start.items():
                        for z, h in xy:
                            end[z, mul(g, h)] += mass * factor(y, z, h)
                    start = end
                for g in group:
                    integrals[g] += end[y0, g]
            value = sum(integrals[g] for fp in orbit for g in stabilizer(fp))
            tk = power(lifted, k)
            assert value == trace(matmul(tk, proj))
            assert trace(power(matmul(lifted, diff), k)) == value-sum(integrals.values())
            assert hs2(tk) <= len(group)*hs2(power(plain, k))
            failures += int(value != len(orbit)*sum(integrals[g] for g in sg))
    assert failures > 0  # Test weights deliberately need not be class functions.
    print("S3 projected cycles: exact, orbit shortcut fails on", failures, "generic tests")



def determinant(a):
    n = len(a)
    return sum((-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
               * prod(a[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def outer_multiplicities():
    # SU(3) semidirect complex conjugation. F=C3, Gamma=C2 acts by inversion.
    orbits = {min(x, tuple(-u % 3 for u in x)) for x in product(range(3), repeat=3)}
    counts = [(1, int(f != (0, 0, 0))) for f in orbits]
    nplus, nminus = map(sum, transpose(counts))
    assert (nplus, nminus) == (14, 13)
    # A two-label finite nonnormal kernel with C2 left symmetry.
    a = ((6, 3), (1, 5))
    b = ((4, 1), (1, 1))
    w = tuple(tuple(F((a if s == t else b)[i][j], 16)
                    for t, j in product(range(2), repeat=2))
              for s, i in product(range(2), repeat=2))
    blocks = tuple(tuple(tuple(F(a[i][j]+sgn*b[i][j], 16)
                              for j in range(2)) for i in range(2))
                   for sgn in (1, -1))
    plus, minus = blocks
    assert matmul(w, transpose(w)) != matmul(transpose(w), w)

    def characteristic(m, z):
        return determinant(tuple(tuple(int(i == j)-z*x for j, x in enumerate(row))
                                 for i, row in enumerate(m)))

    for k in (1, 2, 5):
        wk = power(w, k)
        pk = power(plus, k)
        mk = power(minus, k)
        assert trace(wk) == trace(pk) + trace(mk)
        assert trace(wk)*13 + trace(pk) == nplus*trace(pk) + nminus*trace(mk)
        for z in (F(-1), F(1, 3), F(2), F(7, 3)):
            lhs = characteristic(wk, z)**13 * characteristic(pk, z)
            rhs = characteristic(pk, z)**nplus * characteristic(mk, z)**nminus
            assert lhs == rhs
    print("SU(3) semidirect C2: even 14, odd 13, projected determinants exact")


def electric_split():
    for k in (2, 4, 20):
        for n in (4, 20, 1000):
            a = F(1, n)
            x, b = (1-2*a)**k, (1-a)**k
            eta = 1+x*x-2*b*b
            assert eta >= 0
            assert (1-b)**2+(x-b)**2 <= eta
            assert (1-x)**2 <= 4*eta
    print("electric split: C2 blocks, exact squared differences")



def momentum_lcm():
    for j in range(1, 161):
        l = lcm(*range(1, j+1))
        assert l*(j+1) >= 2**j
        assert all(l % comb(j, k) == 0 for k in range(j+1))
    print("momentum denominators: J=1..160, all binomial coefficients divide lcm")


def rate_exponents():
    n, read, weight, shield = F(1, 10), F(1, 24), F(3, 64), F(3, 32)
    band, last, all_faces = F(1, 32), F(1, 4), F(9, 32)
    assert F(1, 25) < read < weight < shield < n
    assert shield - weight > read
    assert read < 2*band and band < last < all_faces < F(3, 5)
    assert 4*n + 2*all_faces == F(77, 80) < 1
    assert 4*n + 2*band == F(37, 80) < 2*last
    print("rate exponents: 77/80 < 1, 37/80 < 1/2, 1/25 < 1/24")


def source_check(root):
    root = Path(root)
    manifest = root / "SOURCES.sha256"
    assert sha256(manifest.read_bytes()).hexdigest() == (
        "7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329")
    hashes = {line.split(maxsplit=1)[1].strip().removeprefix("./"): line.split()[0]
              for line in manifest.read_text().splitlines() if line.strip()}
    repeat = "PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/"
    paths = ("RG/Block", "RG/Patch", "RG/History", "RG/Activities", "RG/Masks",
             "RG/PathActions",
             "Branch/Transport", "Branch/Covariant", "FullVolume/Cross",
             repeat + "Roost/Foundry", repeat + "Pane/Divisors",
             "PCalc/Band", "PCalc/Loop", "Shoot/Criteria")
    for name in paths:
        path = "YM/" + name + ".lean"
        assert sha256((root / path).read_bytes()).hexdigest() == hashes[path], path
    print("original October sources verified against the manifest:", len(paths))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Tests use assertions. Run without -O.")
    rank_one_cycles()
    square_root_loss()
    rare_cycles()
    reflection()
    pressure()
    balance()
    component_projectors()
    outer_multiplicities()
    electric_split()
    momentum_lcm()
    rate_exponents()
    if len(sys.argv) == 2:
        source_check(sys.argv[1])
    elif len(sys.argv) != 1:
        raise SystemExit("Usage: python3 -B check.py [October source root]")
