"""Exact co-plaquette graph and endpoint-resolvent checks for a split Wilson bridge."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, sqrt


def graph(size, h, a, s, t):
    rows = defaultdict(Counter)
    faces = 0

    def face(edges, weight):
        nonlocal faces
        faces += 1
        assert len(set(edges)) == len(edges)
        for x in edges:
            rows[x]  # retain a free zero-weight end rotor
        if weight:
            for x, y in combinations(edges, 2):
                rows[x][y] += a * weight
                rows[y][x] += a * weight

    for x in product(range(size), repeat=3):
        shifts = [tuple((v + (i == j)) % size for j, v in enumerate(x)) for i in range(3)]
        for r in range(1, h):
            for i, j in combinations(range(3), 2):
                face([('S', r, x, i), ('S', r, shifts[i], j),
                      ('S', r, shifts[j], i), ('S', r, x, j)], 1)
        for i, xp in enumerate(shifts):
            for r in range(1, h - 1):
                face([('S', r, x, i), ('S', r + 1, x, i),
                      ('T', r, x), ('T', r, xp)], 1)
            for end, r, w in [('L0', 1, 1-s), ('L1', 1, s),
                              ('R0', h-1, 1-t), ('R1', h-1, t)]:
                face([('S', r, x, i), (end, 0, x), (end, 0, xp)], w)
    assert faces == 3 * size**3 * (2*h + 1)
    assert len(rows) == (4*h - 1) * size**3
    return rows


def quotient(h, a, s, t):
    table = defaultdict(Counter)
    for r in range(1, h):
        table['S', r]['S', r] = 12*a
    for r in range(1, h - 1):
        left, right, time = ('S', r), ('S', r+1), ('T', r)
        for x, y in [(left, right), (right, left)]:
            table[x][y] = a
            table[x][time] = 2*a
            table[time][x] = 6*a
        table[time][time] = 6*a
    for name, r, w in [('L0', 1, 1-s), ('L1', 1, s), ('R0', h-1, 1-t), ('R1', h-1, t)]:
        time, plane = (name, 0), ('S', r)
        table[time][time] = 6*a*w
        table[time][plane] = 6*a*w
        table[plane][time] = 2*a*w
    return table


def inverse_column(rows, end):
    keys = list(rows)
    mat = [[Q(x == y)-rows[x][y] for y in keys] + [Q(x == end)] for x in keys]
    for pivot in range(len(mat)):
        scale = mat[pivot][pivot]
        assert scale > 0
        mat[pivot] = [v/scale for v in mat[pivot]]
        for i, row in enumerate(mat):
            if i != pivot:
                coeff = row[pivot]
                mat[i] = [v-coeff*u for v, u in zip(row, mat[pivot])]
    return dict(zip(keys, [row[-1] for row in mat]))


def parameters(beta, h):
    a = beta/2
    v = 12*a*a/(1-6*a)
    eta, d = a+v, 1-12*a-2*v
    assert d-2*eta == (1-18*a)*(1-2*a)/(1-6*a) > 0
    previous, det = Q(1), d
    for _ in range(2, h):
        previous, det = det, d*det-eta*eta*previous
    endpoint = eta**(h-2)/det
    return endpoint, eta, d


def verify(size, h, beta, s, t):
    rows = graph(size, h, beta/2, s, t)
    table = quotient(h, beta/2, s, t)
    for x, row in rows.items():
        lumped = Counter()
        for y, val in row.items():
            assert rows[y][x] == val
            lumped[y[:2]] += val
        assert lumped == table[x[:2]]
        assert sum(row.values()) <= 9*beta
    endpoint = inverse_column(table, ('S', h-1))['S', 1]
    upper = parameters(beta, h)[0]
    assert 0 < endpoint <= upper
    assert (endpoint == upper) == (s in (0, 1) and t in (0, 1))
    starts = [x for x in rows if x[:2] == ('S', 1)]
    distances = {x: 0 for x in starts}
    queue = deque(starts)
    while queue:
        x = queue.popleft()
        for y in rows[x]:
            if y not in distances:
                distances[y] = distances[x]+1
                queue.append(y)
    assert {distances[x] for x in rows if x[:2] == ('S', h-1)} == {h-2}
    for name, weight in [('R0', 1-t), ('R1', t)]:
        if weight:
            assert {distances[x] for x in rows if x[0] == name} == {h-1}


def exp_lower(x):
    """Taylor's theorem at zero with positive order-eight remainder for exp(-x)."""
    term = result = Q(1)
    for j in range(1, 8):
        term *= -x/j
        result += term
    return result


def check_four_end_and_purity():
    # Symmetric strictly positive definite transfer, independent of the lattice counts.
    kernel = [[Q(3), Q(1), Q(2)], [Q(1), Q(5), Q(2)], [Q(2), Q(2), Q(6)]]
    def multiply(left, right):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*right)] for row in left]

    power = multiply(multiply(kernel, kernel), kernel)
    def four_end(matrix):
        return max((matrix[i][k]*matrix[j][l])/(matrix[i][l]*matrix[j][k])
                   for i, j, k, l in product(range(3), repeat=4))

    upper = four_end(power)
    for _ in range(4):
        trace = sum(power[i][i] for i in range(3))
        purity = sum(z*z for row in power for z in row)/trace**2
        assert four_end(power) <= upper and purity >= 1/upper
        power = multiply(power, kernel)


def example(size, h, beta, exp_cut):
    endpoint, eta, d = parameters(beta, h)
    raw = 12*beta**2 * size**3 * endpoint/(1-3*beta)**2
    mean_osc = beta**2*(3+24/(1-3*beta))
    bound = Q(3, 4)*size**3*mean_osc**2*endpoint
    assert bound/raw == (beta*(27-9*beta)/4)**2 < 1
    assert exp_lower(bound) > exp_cut
    rate = float(2*eta)/(float(d)+sqrt(float(d*d-4*eta*eta)))
    print(f'{size:2d} {h:2d} {str(beta):>5s} {float(raw):.10f} {float(bound):.10f}'
          f' {exp(-float(bound)):.10f} {exp(-2*float(bound)):.10f} {rate:.10f}')


if __name__ == '__main__':
    check_four_end_and_purity()
    for args in [(3, 3, Q(1, 20), Q(1, 3), Q(2, 5)),
                 (4, 5, Q(1, 12), Q(0), Q(1)), (4, 4, Q(1, 10), Q(1, 2), Q(1, 2))]:
        verify(*args)
    print(' L  h  beta B_raw        B            exp(-B)      exp(-2 B)    r')
    for args in [(12, 5, Q(1, 20), Q(99857, 100000)), (24, 9, Q(1, 12), Q(99626, 100000)),
                 (48, 18, Q(1, 10), Q(99937, 100000))]:
        example(*args)
