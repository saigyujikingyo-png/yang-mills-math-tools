"""Deterministic finite checks for KERNEL, SWAP, SKELETON, HEAT and GAPLESS.

Run with python3 -B check.py.  Only the Python standard library is needed.
The finite tests check identities and constants, not the limiting theorems.
"""
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import cosh, exp, factorial, isclose, log, prod, sinh, sqrt
from random import Random

rng = Random(5801212)


def matrix_product(first, second):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*second)]
            for row in first]


def chain(matrices):
    out = matrices[0]
    for matrix in matrices[1:]:
        out = matrix_product(out, matrix)
    return out


def pair_lift(kernel):
    pairs = list(product(range(2), repeat=2))
    return [[kernel[x][y] * kernel[w][v] for y, v in pairs] for x, w in pairs]


def check_pair_products():
    patterns = 0
    for _ in range(16):
        n = 5
        good, rest, full, contraction = [], [], [], []
        for _ in range(n):
            columns = [rng.randrange(6, 18) for _ in range(2)]
            good_kernel = [[(i + 1) * c + rng.randrange(2) for c in columns]
                           for i in range(2)]
            kernel = [[x + rng.randrange(5) for x in row] for row in good_kernel]
            a, k = pair_lift(good_kernel), pair_lift(kernel)
            d = [[u-v for u, v in zip(row, partial)] for row, partial in zip(k, a)]
            good.append(a)
            rest.append(d)
            full.append(k)
            contraction.append(Fr(abs(a[1][1] - a[1][2]), a[1][1] + a[1][2]))
        overall = chain(full)
        sum_plus = sum_minus = 0
        for flags in product(range(2), repeat=n):
            z = chain([(good[i] if mark else rest[i]) for i, mark in enumerate(flags)])
            weight = prod(contraction[i] for i, mark in enumerate(flags) if mark)
            plus, minus = z[1][1] + z[1][2], z[1][1] - z[1][2]
            assert abs(minus) <= weight * plus
            sum_plus += plus
            sum_minus += minus
            patterns += 1
        assert sum_plus == overall[1][1] + overall[1][2]
        assert sum_minus == overall[1][1] - overall[1][2]
    return patterns


def check_frozen_orbits():
    # A nine-site inhomogeneous positive chain.  The two copies can fail
    # separately.  Their union of failed sites must equal {4}.
    factors = [[[rng.randrange(1, 10) for _ in range(3)] for _ in range(3)]
               for _ in range(8)]
    passed = list(product(range(2), repeat=2))
    failed = [pair for pair in product(range(3), repeat=2) if 2 in pair]
    domains = [failed if i == 4 else passed for i in range(9)]

    def mass(sequence):
        return prod(factors[i][u][v] for i, (u, v) in
                    enumerate(zip(sequence, sequence[1:])))

    # Direct unconditioned count restricted to the chosen union.
    raw_den, raw_num, configurations = 0, 0, 0
    for pairs in product(*domains):
        a, b = zip(*pairs)
        weight = mass(a) * mass(b)
        raw_den += weight
        raw_num += weight * (a[0]-b[0]) * (a[-1]-b[-1])
        configurations += 1

    frozen = ((0,), (3, 4, 5), (8,))
    flat_frozen = [u for group in frozen for u in group]
    orbits = set()
    for pairs in product(*(domains[i] for i in flat_frozen)):
        data = dict(zip(flat_frozen, pairs))
        orbit = tuple(tuple(sorted(tuple(data[i][r] for i in group) for r in (0, 1)))
                      for group in frozen)
        orbits.add(orbit)

    def integrate(assigned):
        sequence = [None] * 9
        for index, value in zip(flat_frozen, assigned):
            sequence[index] = value
        total = 0
        for dynamic in product(range(2), repeat=4):
            for index, value in zip((1, 2, 6, 7), dynamic):
                sequence[index] = value
            total += mass(sequence)
        return total

    den, num = Fr(0), Fr(0)
    for orbit in orbits:
        multiplicity = prod(1 if left == right else 2 for left, right in orbit)
        weights = {}
        for signs in product(range(2), repeat=3):
            first = tuple(v for group, sign in zip(orbit, signs) for v in group[sign])
            second = tuple(v for group, sign in zip(orbit, signs) for v in group[1-sign])
            weights[signs] = integrate(first) * integrate(second)
        d_a = orbit[0][0][0] - orbit[0][1][0]
        d_b = orbit[2][0][0] - orbit[2][1][0]
        for signs, weight in weights.items():
            assert weight == weights[tuple(1-i for i in signs)]
            den += Fr(multiplicity * weight, 8)
            num += Fr(multiplicity * weight * (-1)**(signs[0]+signs[2]) * d_a*d_b, 8)
    assert den == raw_den and num == raw_num and raw_num != 0
    return configurations, len(orbits), float(num/den)


def check_sign_inequality():
    # Allow multibody interactions.  The end spins may exert order-one fields.
    trials = 32
    for _ in range(trials):
        n = 6
        interior = tuple(range(1, n - 1))
        terms = {}
        for r in (2, 4, 6):
            for indices in combinations(range(n), r):
                amp = 0.002 if r > 2 else 0.014
                if indices in ((0, 1), (4, 5)):
                    amp = 0.8
                terms[indices] = rng.uniform(-amp, amp)

        def potential(x):
            return sum(c * prod(x[i] for i in group) for group, c in terms.items())

        b = [[0.0 if i == j else 4 * sum(abs(c) for group, c in terms.items()
                                          if i in group and j in group)
              for j in range(n)] for i in range(n)]
        assert max(sum(b[i][j] for j in interior) for i in interior) < 0.8
        z = {}
        for start, end in product((-1, 1), repeat=2):
            z[start, end] = sum(exp(potential((start,) + mid + (end,)))
                                for mid in product((-1, 1), repeat=n-2))
        mixed = abs(log(z[1, 1] * z[-1, -1] / (z[1, -1] * z[-1, 1])))
        v = [b[i][-1] for i in interior]
        bound = b[0][-1]
        for _ in range(150):
            bound += sum(b[0][i] * x for i, x in zip(interior, v))
            v = [sum(b[i][j] * x for j, x in zip(interior, v)) for i in interior]
        assert mixed <= bound + 1e-11
    return trials


def add_axis(point, axis):
    return tuple(x + int(i == axis) for i, x in enumerate(point))


def quaternion_product(a, b):
    p, x, y, z = a
    q, i, j, k = b
    return (p*q-x*i-y*j-z*k, p*i+q*x+y*k-z*j,
            p*j+q*y+z*i-x*k, p*k+q*z+x*j-y*i)


def quaternion():
    q = [rng.gauss(0, 1) for _ in range(4)]
    length = sqrt(sum(x*x for x in q))
    return tuple(x/length for x in q)


def adjoint(q, v):
    qi = (q[0], -q[1], -q[2], -q[3])
    return quaternion_product(quaternion_product(q, (0.0,)+v), qi)[1:]


def path_filling(offset, i, shape):
    # Start with the tree path followed by i and record every elementary face.
    walk = [j for j, count in enumerate(offset) for _ in range(count)] + [i]
    last = len(walk) - 1
    faces = []

    def transpose(k):
        root = tuple(walk[:k].count(j) for j in range(4))
        u, v = sorted((walk[k], walk[k+1]))
        assert u != v
        faces.append((root, u, v))
        walk[k], walk[k+1] = walk[k+1], walk[k]

    while last > 0 and walk[last-1] > i:
        transpose(last-1)
        last -= 1
    if offset[i] + 1 == shape[i]:
        for h in range(shape[i]):
            j = walk.index(i, h)
            while j > h:
                transpose(j-1)
                j -= 1
        target = [i] * shape[i]
        target += [j for j, count in enumerate(offset) if j != i for _ in range(count)]
    else:
        target = sorted(walk)
    assert walk == target
    assert len(faces) == len(set(faces))
    return faces


def check_tree_chart():
    total, count, longest = 0, 0, 0
    for shape in ((2, 3, 4, 3), (3, 4, 2, 5), (4, 5, 6, 7)):
        d = [quaternion() for _ in range(4)]
        field = {}
        identity = (1., 0., 0., 0.)

        def connection(x, i):
            return d[i] if x[i]+1 == shape[i] else identity

        def variation(x, i):
            local = tuple(u % m for u, m in zip(x, shape))
            tree = (local[i]+1 < shape[i] and not any(local[i+1:]))
            terminal = (local[i]+1 == shape[i] and not any(local[j] for j in range(4)
                                                            if j != i))
            if tree or terminal:
                return (0., 0., 0.)
            if (x, i) not in field:
                field[x, i] = tuple(rng.uniform(-1, 1) for _ in range(3))
            return field[x, i]

        def curl2(root, i, j):
            assert root[i]+1 <= shape[i] and root[j]+1 <= shape[j]
            assert root[i]+1 != shape[i] or root[j]+1 != shape[j]
            a = variation(root, i)
            b = adjoint(connection(root, i), variation(add_axis(root, i), j))
            c = variation(root, j)
            f = adjoint(connection(root, j), variation(add_axis(root, j), i))
            return sum((u+v-w-y)**2 for u, v, w, y in zip(a, b, c, f))

        for point in product(*(range(m) for m in shape)):
            for i in range(4):
                faces = path_filling(point, i, shape)
                v2 = sum(x*x for x in variation(point, i))
                bound = len(faces) * sum(curl2(*face) for face in faces)
                assert v2 <= bound + 1.e-10
                assert len(faces) <= (sum(shape) if point[i]+1 < shape[i]
                                      else shape[i]*sum(shape))
                total += len(faces)
                count += 1
                longest = max(longest, len(faces))
    return count, total, longest


def check_reflection():
    for n in (4, 6, 8, 10, 14):
        for _ in range(4):
            occupied = {tuple(rng.randrange(n) for _ in range(4)) for _ in range(n)}
            pivot = next(iter(occupied))
            for axis in range(4):
                width = 1
                while width < n:
                    # Reflect a half-circle with the occupied run at its start.
                    p = pivot[axis]
                    base = [x for x in occupied if (x[axis]-p) % n < n//2]
                    occupied = set(base)
                    for x in base:
                        flip = list(x)
                        flip[axis] = (2*p - 1 - x[axis]) % n
                        occupied.add(tuple(flip))
                    width = min(n, 2*width)
                    updated = list(pivot)
                    updated[axis] = (p - width//2) % n
                    pivot = tuple(updated)
            assert len(occupied) == n**4
    n = 4
    incidence = Counter()
    for root in product(range(n), repeat=4):
        for i, j in combinations(range(4), 2):
            transverse = [u for u in range(4) if u not in (i, j)]
            for signs in product(range(2), repeat=2):
                corner = list(root)
                for u, sign in zip(transverse, signs):
                    corner[u] = (corner[u] + sign) % n
                incidence[tuple(corner), i, j] += 1
    assert len(incidence) == 6*n**4 and set(incidence.values()) == {4}
    return len(incidence)


def check_heat():
    # The fundamental SU(2) function q -> q_0 has eigenvalue -3 for Delta.
    # Left multiplication by an imaginary unit permutes quaternion coordinates
    # with signs.  Squaring and summing over words gives this recurrence.
    max_error = 0.0
    for tau in (0.005, 0.48, 1.0, 3.2):
        for _ in range(10):
            point = quaternion()
            squares = [x*x for x in point]
            coefficients = [1, 0, 0, 0]
            series = 0.0
            for k in range(100):
                series += tau**k/factorial(k)*sum(c*x for c, x in zip(coefficients, squares))
                coefficients = [sum(coefficients)-x for x in coefficients]
            series *= exp(-3*tau)
            answer = 0.25 + exp(-4*tau)*(squares[0]-0.25)
            max_error = max(max_error, abs(answer-series))
    assert max_error < 1.e-12

    # Finite posterior, including the acceptance probability w(q).
    transition = [[Fr(1, 2), Fr(1, 3), Fr(1, 6)], [Fr(1, 7), Fr(2, 7), Fr(4, 7)]]
    rho = [Fr(2, 5), Fr(3, 5)]
    w = [Fr(99, 100), Fr(94, 100), Fr(97, 100)]
    prob_g = [sum(rho[r]*transition[r][i] for r in range(2)) for i in range(3)]
    good = 1/sum(p/wi for p, wi in zip(prob_g, w))
    nu = [good*p/wi for p, wi in zip(prob_g, w)]
    posterior = [[rho[r]*transition[r][i]/prob_g[i] for r in range(2)] for i in range(3)]
    base = matrix_product(posterior, transition)
    kernel = [[w[i]*base[i][j]+(1-w[i])*int(i == j)
               for j in range(3)] for i in range(3)]
    assert all(nu[i]*kernel[i][j] == nu[j]*kernel[j][i]
               for i, j in product(range(3), repeat=2))
    f = [-4, 5, 9]
    energy = sum(nu[i]*kernel[i][j]*(f[i]-f[j])**2
                 for i, j in product(range(3), repeat=2))/2
    variance = sum(rho[r]*(sum(p*x*x for p, x in zip(row, f))
                           - sum(p*x for p, x in zip(row, f))**2)
                   for r, row in enumerate(transition))
    assert energy == good * variance
    return max_error


def check_scales_and_gapless():
    s = Fr(1, 16)
    assert 4*s == 1-12*s and 2 + 29*s - 4 == -Fr(3, 16)
    assert 2*9*Fr(1, 20)-1 == -Fr(1, 10)
    assert 2 + 12*Fr(1, 20) - 3 == -Fr(2, 5)
    for n in (20, 34, 48):
        for omega in (1/n, 3/n, 0.7):
            g = [cosh((n/2-t)*omega)/(2*sinh(omega)*sinh(n*omega/2)) for t in range(n)]
            for t in range(n):
                value = 2*cosh(omega)*g[t] - g[t-1] - g[(t+1) % n]
                assert isclose(value, int(t == 0), abs_tol=1e-11)


if __name__ == "__main__":
    print("KERNEL paired patterns:", check_pair_products())
    print("SWAP raw configurations, frozen orbits, signed ratio:", check_frozen_orbits())
    print("SWAP multibody interpolation tests:", check_sign_inequality())
    print("SKELETON edges, face swaps, longest fill:", check_tree_chart())
    print("SKELETON reflection and distinct unit faces:", check_reflection())
    print("HEAT posterior exact, maximal derivative-series residual:", check_heat())
    check_scales_and_gapless()
    print("Scale exponents and GAPLESS recurrence: OK")
