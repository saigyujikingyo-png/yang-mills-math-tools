"""Finite checks for R1–R19. Standard library only. No files are written."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, ROUND_HALF_EVEN, localcontext
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import re


counts = Counter()


def check(name, ok, data=None):
    if not ok:
        raise AssertionError((name, data))
    counts[name] += 1


def geometry():
    faces = set()
    for i, j in combinations(range(4), 2):
        for s, t in product((-1, 1), repeat=2):
            face = []
            for a, b in product((1, 2), repeat=2):
                vertex = [0] * 4
                vertex[i], vertex[j] = s * a, t * b
                face.append(tuple(vertex))
            faces.add(frozenset(face))
    check("geometry", len(faces) == 24)
    check("geometry", len(set().union(*faces)) == 96)
    for face in faces:
        d2 = sorted(sum((a - b) ** 2 for a, b in zip(x, y))
                    for x, y in combinations(face, 2))
        check("geometry", d2 == [1, 1, 1, 1, 2, 2])
    for axes in permutations(range(4)):
        for signs in product((-1, 1), repeat=4):
            mapped = {frozenset(tuple(s * v[i] for s, i in zip(signs, axes))
                                for v in face) for face in faces}
            check("geometry", mapped == faces)
    for i in range(4):
        sides = Counter()
        for face in faces:
            side = {(v[i] > 0) - (v[i] < 0) for v in face}
            check("geometry", len(side) == 1)
            sides[side.pop()] += 1
        check("geometry", sides == {-1: 6, 0: 12, 1: 6})

    # Moments of the squared first coordinate on S^3, by beta recursion
    # and independently by the Catalan formula.
    moment = Q(1)
    for k in range(1, 25):
        moment *= Q(2 * k - 1, 2 * k + 2)
        check("geometry", moment == Q(comb(2 * k, k), (k + 1) * 4**k))
        check("geometry", moment**24 == moment**12 * moment**6 * moment**6)

    # The site-plane negative form in §6.1. Here f(x)=x and beta=32 log 2.
    u, v1, v2 = Q(1, 2), Q(1, 4), Q(3, 4)
    center = u * v1 * v2

    def kernel(v, w):
        exponent = 8 * 32 * (u * v * w - center) ** 2
        check("site-RP", exponent.denominator == 1)
        return Q(1, 2**int(exponent))

    k11, k12, k22 = kernel(v1, v1), kernel(v1, v2), kernel(v2, v2)
    check("site-RP", (k11, k12, k22) == (Q(1, 2), 1, Q(1, 512)))
    check("site-RP", k11 + k22 - 2 * k12 == Q(-767, 512))


def spatial_energy(row):
    return sum((v - row[i - 1]) ** 2 for i, v in enumerate(row))


def multiply(a, b):
    columns = tuple(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def ring_transfer(values, weights, width, height, shift=0):
    # One factor of the spatial weight assigned to each row. Conjugating
    # splits the weights equally on both sides as in R8. All entries have
    # been multiplied by the common denominator of one row.
    rows = tuple(product(values, repeat=width))
    limit = 2 * width * (max(values) - min(values)) ** 2
    matrix = []
    for row in rows:
        mass = prod(weights[v] for v in row)
        spatial = spatial_energy(row)
        entries = []
        for other in rows:
            temporal = sum((x - y) ** 2 for x, y in zip(row, other))
            entries.append(mass << (limit - spatial - temporal))
        matrix.append(entries)
    power = matrix
    for _ in range(1, height):
        power = multiply(power, matrix)
    shift %= width
    indices = {row: i for i, row in enumerate(rows)}
    return sum(power[i][indices[row[-shift:] + row[:-shift]]]
               for i, row in enumerate(rows))


def ring_direct(values, weights, width, height, shift=0):
    sites = width * height
    limit = 2 * sites * (max(values) - min(values)) ** 2
    total = 0
    for state in product(values, repeat=sites):
        energy = 0
        for i, x in enumerate(state):
            left = i - 1 if i % width else i + width - 1
            previous = i - width if i >= width else (i+shift) % width - width
            energy += (x - state[left]) ** 2 + (x - state[previous]) ** 2
        total += prod(weights[v] for v in state) << (limit - energy)
    return total


def finite_rings():
    # Two-dimensional periodic tests of the nearest-neighbor identity.
    for values, masses, shapes in (
        ((-1, 0, 1), (1, 2, 3), ((2, 2), (2, 3), (3, 3))),
        ((0, 1, 2, 6), (4, 4, 4, 5), ((2, 2), (2, 3))),
    ):
        weights = dict(zip(values, masses))
        for w, h in shapes:
            z = ring_direct(values, weights, w, h)
            check("transfer", z == ring_transfer(values, weights, w, h))
            check("transfer", z == ring_transfer(values, weights, h, w))
    values = (-4, 0, 4)
    weights = {-4: 7, 0: 7, 4: 8}
    for w, h in ((3, 2), (4, 2)):
        sites = w*h
        scale = 1 << (2*sites*8**2)
        main = sum(m**sites for m in weights.values())
        for shift in range(w):
            z = ring_direct(values, weights, w, h, shift)
            check("twist", z == ring_transfer(values, weights, w, h, shift))
            extra = z - scale*main
            check("R7a", 0 <= extra*2**16 <= scale*sum(weights.values())**sites)


def determinant(matrix):
    total = 0
    for perm in permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(4), 2))
        total += (-1)**inversions * prod(matrix[i][j] for i, j in enumerate(perm))
    return total


def skew():
    # R7b. The integer determinant, not its continuum limit, is needed in
    # the first-order term. Include a change of orientation and a shear.
    base = ((1, Q(1, 3), 0, 0),
            (Q(1, 2), 1, 0, 0),
            (0, 0, Q(3, 2), Q(1, 7)),
            (0, 0, Q(1, 5), Q(4, 3)))
    shear = tuple((a, a+b, c, d) for a, b, c, d in base)
    target = D(23)/14
    for matrix in (base, shear, (base[1], base[0], base[2], base[3])):
        check("skew", abs(determinant(matrix)) == Q(23, 14))
        for n in (18, 32, 64, 128, 160, 320, 640):
            rounded = tuple(tuple(round(n*x) for x in row) for row in matrix)
            count = abs(determinant(rounded))
            v = D(count) / n**4
            check("skew", abs(v-target) < D(4)/n)
            r, N = D(n**4), D(2**n)
            S = N - r + r*(v/r.sqrt()).exp()
            second = S - N - r.sqrt()*v
            check("skew", 0 < second-v*v/2 < D(3)/n**2)
            check("skew", abs(second-target*target/2) < D(10)/n)
            if n == 640:
                wrong = S-N-r.sqrt()*target
                check("skew", abs(wrong-second) > 10)


def three_labels():
    # Exact Gram check and the sign of the square root on a single site.
    # In the reflection-even plane the 2x2 determinant is (1-alpha^2)^2.
    for k in range(1, 13):
        a = Q(1, 2**k)
        det = (1 + a**4) - 2 * a**2
        root_det = 1 - a**2
        check("three-label", det == root_det**2 and det > 0 and 1 - a**4 > 0)
        even_sq = (1 + a**4 + root_det)**2 / (2 + a**4 + 2 * root_det)
        odd_sq = 1 - a**4
        check("three-label", even_sq < odd_sq)

    # A full 27 by 27 R10 matrix with cyclic spatial edges. LDL^T uses no
    # floating point and no square roots.
    states = tuple(product((-1, 0, 1), repeat=3))
    powers = {}
    for x, y in product(states, repeat=2):
        energy_sum = spatial_energy(x) + spatial_energy(y)
        check("three-label", energy_sum % 2 == 0)
        powers[x, y] = energy_sum // 2 + sum((v - w)**2 for v, w in zip(x, y))
    for (x, y), power in powers.items():
        check("three-label", power == powers[x[1:] + x[:1], y[1:] + y[:1]])
    residual = [[Q(1, 4**powers[x, y]) for y in states] for x in states]
    for k, row in enumerate(residual):
        check("three-label", row[k] > 0)
        for i in range(k + 1, len(states)):
            factor = residual[i][k] / row[k]
            for j in range(k + 1, len(states)):
                residual[i][j] -= factor * row[j]

    # Exhaust the exponent gap in §6.2 on connected periodic graphs.
    for shape in ((3,), (4,), (3, 3), (2, 2, 2)):
        vertices = tuple(product(*(range(length) for length in shape)))
        indices = {x: i for i, x in enumerate(vertices)}
        edges = []
        for index, x in enumerate(vertices):
            for axis, length in enumerate(shape):
                y = list(x)
                y[axis] = (y[axis] + 1) % length
                edges.append((index, indices[tuple(y)]))
        size = len(vertices)
        for z in product((-1, 0, 1), repeat=size):
            energy = sum((z[i] - z[j])**2 for i, j in edges)
            check("exponents", (energy == 0) == (len(set(z)) == 1))
            for left, right in ((-1, 0), (0, 1)):
                if z in ((left,)*size, (right,)*size):
                    continue
                exponent = energy + sum((v - left)**2 + (v - right)**2 for v in z)
                check("exponents", exponent >= size + 1)


def budgets():
    # Verify the scale comparisons with integer exponents. We do not
    # construct numbers of size 2^(M^2) or evaluate a tiny Haar quantile.
    for n in (18, 20, 40, 64, 160, 320, 640):
        for volume in (1, 1024):
            m = volume * n**4
            bits = 64 * m               # alpha <= 2^(-bits)
            check("budgets", 2**n - n**4 >= 3)
            check("budgets", (100 * m).bit_length() <= 10 * m * bits)
            for size in (27, n**3, volume * n**3, m):
                # d=3^B <= 2^(2B) and N=2^n. Absolute trace error,
                # square-root compression error and two-hop contradiction.
                check("budgets", 8 * m >= size)
                check("budgets", 4 + max(2 * size, n) < bits // 2)
                check("budgets", 3 + size - 15 * m * bits <= -4 * size * bits)
                check("budgets", 6 + 4 * size < bits)
                check("budgets", 7 < 2 * size * bits)
            check("budgets", (2 * n**5).bit_length() + 20 * n < bits // 2)
            check("budgets", (4 * n * m).bit_length() + 21 * n < bits // 4)
            check("budgets", (8 * m * n**5).bit_length() + 20*n < bits)

    # Nearest interval bound in R19, including centers at half-gap distance.
    locations = (0, 8, 16, 43, 80)
    masses = (7, 7, 7, 7, 8)
    a = Q(1, 2**64)
    for v in range(-8, 89):
        nearby = sum(abs(x - v) < 4 for x in locations)
        check("pressure", nearby <= 1)
        integral = sum(Q(m, 2**((x-v)**2)) for x, m in zip(locations, masses))
        check("pressure", integral <= max(masses) * (1 + len(masses) * Q(1, 2**16)))
    check("pressure", Q(1, 2**16)**4 == a)


def close(label, left, right):
    error = abs(left - right) / max(D(1), abs(left), abs(right))
    check(label, error < D("1e-48"), (left, right, error))


def odd_nearest(value):
    return 2 * int(((value-1) / 2).to_integral_value(rounding=ROUND_HALF_EVEN)) + 1


def heat(n, volume, shape):
    # Compare the two mass populations using the ground-state-normalized
    # spectrum and independently using the unnormalized sums S_t.
    lengths = [int((n * s).to_integral_value(rounding=ROUND_HALF_EVEN)) for s in shape]
    size = prod(lengths)
    rho = D(size) / (volume * n**3)
    N, r = D(2**n), D(n**4)
    delta = rho / r.sqrt()
    a = delta.exp()

    def spectral(t):
        return r + (N - r) * (-delta * t).exp()

    def mass(t):
        return N - r + r * (delta * t).exp()

    k1, k2, k3 = (spectral(t) for t in (1, 2, 3))
    s1, s2 = mass(1), mass(2)
    p, pstar = (-delta).exp() / k1, 1 / k1
    X = 1 / ((N-r)*p**2 + r*pstar**2)
    c = (X * pstar).ln()
    u, ustar = X * p, X * pstar
    V = (N-r)*u*(u-1)**2 + r*ustar*(ustar-1)**2
    L = X.ln()
    check("shape", 3 <= min(lengths) and size <= volume*n**4)
    close("shape", delta, D(n*size) / (D(volume*n**4) * r.sqrt()))
    close("R13", X, k1*k1/k2)
    close("R13", N-X, r*(N-r)*(a-1)**2 / s2)
    close("R13", c, delta + (s1/s2).ln())
    close("R13", V, X*(k1*k3/k2**2-1))
    close("R13", V, X*r*(N-r)*a*(a-1)**2/s2**2)
    check("R13", 0 < c < delta)
    for t, s in ((D(1), D(32)), (D(1)/7, D(5)/2), (D(2), D(2))):
        mid = (t+s)/2
        gap = (spectral(t)*spectral(s)/spectral(mid)**2).ln()/2
        gap2 = (D(1) + r*(N-r)*((delta*t/2).exp() -
                (delta*s/2).exp())**2/mass(mid)**2).ln()/2
        close("R13", X*gap, X*gap2)
        if n >= 320:
            target = rho**2*(t-s)**2/8
            check("R14", abs(X*gap-target) < D("0.001")*max(D(1), target))
    # A one-block mismatch in the midpoint destroys the cancellation.
    if n >= 32:
        midpoint = D(33)/2
        wrong = X * (spectral(midpoint)/spectral(midpoint + D(1)/n)).ln()
        check("midpoint", wrong > 1000)
        check("midpoint", abs(wrong/(N*delta/n)-1) < D("0.001"))
        left, right = 2*round(Q(n, 14)), 2*round(Q(5*n, 4))
        middle = (left+right)//2
        check("midpoint", 2*middle == left+right)
        paired = X*(spectral(D(left)/n)*spectral(D(right)/n) /
                    spectral(D(middle)/n)**2).ln()/2
        target = rho**2*(D(left-right)/n)**2/8
        check("midpoint", abs(paired/target - 1) < D("0.01"))

    # Clamp the leading exponent with one long integer moment.
    k = n**4
    log_long = mass(k).ln()
    check("long-root", (log_long - s1.ln()) / (k-1) <= delta <= log_long/k)
    if n >= 320:
        for ratio in ((N-X)/rho**2, c/delta, V/rho**2, (k1-k2)/(N*delta)):
            check("R14", abs(ratio-1) < D("0.001"), ratio)
        check("T2", (2 + V/c**2).ln()/L < D("0.11"))

    def probe(q):
        check("R15", 1 <= q <= n**4 and q % 2 == 1)
        M = ((N-r)*u**q + r*ustar**q) / X
        direct = mass(q)/s1 * (s1/s2)**(q-1)
        close("R15", M, direct)
        kq = spectral(q)
        tv = ((N-r)*abs((-delta*q).exp()/kq-p) + r*abs(1/kq-pstar))/2
        close("R15", tv, r*(delta*q).exp()/mass(q) - r*a/s1)
        check("R15", 0 <= tv <= 1 and M >= 1)
        return M, tv

    for b0 in (1, 2, 3):
        q = 2 * int((b0*L/2).to_integral_value(rounding=ROUND_CEILING)) + 1
        moment, distance = probe(q)
        if n >= 320:
            m_target = (q-1)*(q-2)*rho**2/(2*N)
            d_target = (q-1)*rho*r.sqrt()/N
            check("R16", abs((moment-1)/m_target - 1) < D("0.02"))
            check("R16", abs(distance/d_target - 1) < D("0.02"))
    if n >= 32:
        for y in (D(-2), D(0), D("1.5")):
            q = odd_nearest((((N-r)/r).ln()+y)/delta)
            moment, distance = probe(q)
            if n >= 128:
                check("R17", abs(moment/(1+y.exp()) - 1) < D("0.001"))
                check("R17", abs(distance - y.exp()/(1+y.exp())) < D("0.001"))
    return N-X, c/delta, V, (2+V/c**2).ln()/L


def heat_sweep():
    rows = []
    with localcontext() as context:
        context.prec = 280
        skew()
        for n in (18, 32, 64, 128, 160, 320, 640):
            ref = heat(n, 1, (D(1), D(1), D(1)))
            other = heat(n, 1024, (D(4), D(8), D(32)))
            check("shape", ref == other)
            heat(n, 1, (D(7)/6, D(5)/3, D(13)/17))
            heat(n, 1024, (D(3), D(6), D(27)))
            heat(n, 1024, (D(7), D(9), D(30)))
            rows.append((n, *ref))

        # Slow-growth alternative, including a jump of floor(log_2 n).
        def rank(n):
            r = D((n.bit_length()-1)**4)
            a = (1/r.sqrt()).exp()
            return (n-r+r*a)**2/(n-r+r*a*a)

        for k in (32, 64, 128, 256):
            n = 2**k
            for base in (n-2, n, n+2):
                check("slow", abs(rank(base+2)-rank(base)-2) < D("0.001"))
    return rows


def check_package():
    here = Path(__file__).resolve().parent
    readme = (here / "README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{R(\d+[a-z]?)\}", readme)
    expected = [str(i) for i in range(1, 20)]
    expected[7:7] = ["7a", "7b"]
    check("package", tags == expected, tags)
    links = re.findall(r"\[[^]\n]+\]\(([^)\n]+)\)", readme)
    check("package", links == ["check.py"], links)
    for link in links:
        path = (here / link).resolve()
        check("package", path.parent == here and path.is_file())


def main():
    check_package()
    geometry()
    finite_rings()
    three_labels()
    budgets()
    rows = heat_sweep()
    print("n      N-X          c/delta      V            log(2+V/c^2)/L")
    for n, *row in rows:
        print(f"{n:3d}    " + "    ".join(f"{x:.8f}" for x in row))
    print(" ".join(f"{key}={value}" for key, value in counts.items()))
    print(f"PASS {sum(counts.values())} finite checks")


if __name__ == "__main__":
    main()
