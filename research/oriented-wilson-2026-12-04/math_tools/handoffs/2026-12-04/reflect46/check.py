"""Exact finite checks for the two diagonal cuts and the twisted heat trace."""

from fractions import Fraction as Q
from itertools import combinations, product


def matrix_product(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def powers(a, stop):
    size = len(a)
    result = [[[int(i == j) for j in range(size)] for i in range(size)]]
    for _ in range(stop):
        result.append(matrix_product(result[-1], a))
    return result


def check_lattice():
    count = 0
    for length in range(4, 32, 2):
        half = length // 2
        cells = list(product(range(length), repeat=2))
        even = {(x, y) for x, y in cells if (x + y) % 2 == 0}
        covered = [((j + k) % length, (k - j) % length)
                   for j in range(length) for k in range(half)]
        assert len(covered) == len(even) and set(covered) == even
        for slope in (-1, 1):
            # The normal is (1, slope). The clover uses both signs on each axis.
            anchors = [(0, 0), (half, half)] if slope == -1 else [
                (j, -j % length) for j in range(length)]
            support = {(x + dx + slope * (y + dy)) % length
                       for x, y in anchors
                       for dx, dy in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]}
            assert support == {0, 1, length - 1}
            for n in range(1, half):
                closed_half = {(n - j) % length for j in range(half + 1)}
                assert support <= closed_half
                for x, y in cells:
                    image = ((n - slope*y) % length, (slope*(n - x)) % length)
                    layer = (x + slope*y - n) % length
                    if layer == 0:
                        assert image == (x, y)
                    if layer == half:
                        assert image == ((x + half) % length, (y + half) % length)
                count += 1
        # A raw word from diagonal block zero uses layers -1 through 3.
        for r in range(2, half - 1):
            n = r + 1
            assert n - half <= -1 and 3 <= n
            assert {0, 2}.isdisjoint({(2*r) % length, (2*r + 2) % length})
            assert sorted(2*n - x for x in range(-1, 4)) == list(range(2*r - 1, 2*r + 4))
        # Directly evaluate both cyclic norm sums and the parity recombination.
        values = {(x, y): (5*x*x + 7*y + 3*x*y) % 19 - 9 for x, y in cells}
        def pair(f, g, dx=0, dy=0):
            return sum(f[x, y]*g[(x + dx) % length, (y + dy) % length] for x, y in cells)
        b = {(x, y): Q(values[x, y] + values[(x+half) % length, (y+half) % length], 2)
             for x, y in cells}
        # yy and cc omit the two square roots of H separately.
        yy = {(x, y): sum(b[(x+j) % length, (y-j) % length] for j in range(half))
              for x, y in cells}
        cc = {(x, y): sum(yy[(x+j) % length, (y+j) % length] for j in range(half))
              for x, y in cells}
        assert pair(yy, yy) == half*sum(pair(b, b, j, -j) for j in range(half))
        assert pair(cc, cc) == half*sum(pair(yy, yy, j, j) for j in range(half))
        m = Q(sum(values.values()), length)
        assert all((cc[x, y] + cc[(x+1) % length, y])/half == m for x, y in cells)
    return count


def check_endpoint_conditioning():
    length, arc = 6, 3
    half = length // 2
    transfer = [[1 + 3*(i == j) + ((i - j) % length in (1, length - 1))
                 for j in range(length)] for i in range(length)]
    kernel = powers(transfer, arc)[-1]
    pairs = tuple(product(range(length), repeat=2))
    reflected = lambda i: (i + half) % length
    weights = {(i, j): kernel[i][j] * kernel[i][reflected(j)] for i, j in pairs}
    normalizer = sum(weights.values())
    # This reader includes an internal oriented link as well as the endpoints.
    def reader(a, b, c, d):
        diff = (b - a) % length
        return (diff == 1) - (diff == length - 1) + ((d - a) % length)**2 + (b == c)
    inserted = {(a, d): sum(transfer[a][b]*transfer[b][c]*transfer[c][d]*reader(a, b, c, d)
                             for b, c in pairs) for a, d in pairs}
    mean = {(i, j): Q(inserted[i, j], kernel[i][j]) for i, j in pairs}
    even = {(i, j): (mean[i, j] + mean[i, reflected(j)])/2 for i, j in pairs}
    odd = {(i, j): (mean[i, j] - mean[i, reflected(j)])/2 for i, j in pairs}
    def inner(x, y):
        return sum(weights[key]*x[key]*y[key] for key in pairs)/normalizer
    assert all(weights[i, j] == weights[i, reflected(j)] == weights[reflected(i), j]
               for i, j in pairs)
    assert all(odd[i, j] == -odd[reflected(i), j] == -odd[i, reflected(j)] for i, j in pairs)
    assert inner(odd, even) == 0 and inner(odd, odd) > 0 and inner(even, even) > 0
    direct = Q(sum(inserted[i, j]*inserted[i, reflected(j)] for i, j in pairs), normalizer)
    assert direct == inner(even, even) - inner(odd, odd)
    assert inner(odd, odd) == (inner(mean, mean) - direct)/2
    return inner(odd, odd)


def check_axial_heat():
    eigenvalues = [Q(1), Q(3, 4), Q(3, 4), Q(1, 2), Q(1, 3), Q(1, 5)]
    parity = [1, -1, 1, -1, 1, -1]
    count = 0
    for length in range(4, 26, 2):
        z = sum(x**length for x in eigenvalues)
        eta = {}
        direct = [Q(0)] * length
        for i, a in enumerate(eigenvalues):
            for j, b in enumerate(eigenvalues):
                if parity[i] == parity[j]:
                    continue
                amplitude = Q(1 + (i + j) % 3, 5)
                s = min(a, b)/max(a, b)
                mass = amplitude**2 * (a**(length-2) + b**(length-2))/(2*z)
                eta[s] = eta.get(s, Q(0)) + mass
                for r in range(1, length):
                    direct[r] += amplitude**2 * a**(r-1) * b**(length-r-1)/z
        assert eta[1] > 0 and sum(eta.values()) == direct[1]
        summed = Q(0)
        for s, mass in eta.items():
            heat = 2*sum(s**j for j in range(length-1))/(1+s**(length-2))
            assert heat <= length-1 and (s == 1 or heat*(1-s) <= 2)
            if s <= Q(1, 2):
                assert heat <= 4
            summed += mass*heat
            count += 1
        assert summed == sum(direct[1:])
    return count


def check_matching_signal():
    k = [[4, 1], [1, 3]]
    for length in range(4, 26, 2):
        upper = [int(j == 0) for j in range(length)]
        amplitudes = []
        for j in range(length):
            kernel = 1
            for s in range(length):
                defect = int(s == j)
                kernel *= k[defect][upper[s]]*k[defect][upper[s-1]]
            amplitudes.append(kernel)
        off = amplitudes[2]
        assert amplitudes == [12*off, 12*off] + [off]*(length-2)


def check_negative_narrow_band():
    # Momentum pi/2 is a non-real half-turn-odd character at L=12.
    length = 12
    half = length//2
    internal = [[3, 1], [1, 2]]
    states = list(product(range(length), range(2)))
    circle = [[1 + 3*(i == j) + ((i-j) % length in (1, length-1))
               for j in range(length)] for i in range(length)]
    transfer = [[circle[i][j]*internal[a][b] for j, b in states] for i, a in states]
    # Store L*K as integers; phi is the character times internal state zero.
    twice_sine = [0, -2, 0, 2]
    insertion = [[twice_sine[(i - j) % 4] if a == b == 0 else 0
                  for j, b in states] for i, a in states]
    thermal = powers(transfer, half)
    inner = powers(internal, half)
    spectral = [3**j * inner[j][0][0] for j in range(half + 1)]
    def twisted_trace(mat):
        return sum(mat[i][(i+length) % (2*length)] for i in range(2*length))
    z = twisted_trace(thermal[half])
    assert all(insertion[i][j] == -insertion[j][i] == -insertion[(i+length) % (2*length)][j]
               for i, j in product(range(2*length), repeat=2))
    results = []
    for r in range(2, half-1):
        early, late = r-1, half-r-1
        left = matrix_product(insertion, thermal[early])
        right = matrix_product(insertion, thermal[late])
        # Every insertion is exactly T_ab * F_ab (times L), including when F_ab is zero.
        square = -Q(twisted_trace(matrix_product(left, right)), length**2*z)
        assert square == -Q(2*spectral[early]*spectral[late], z)
        assert square <= -Q(2*spectral[1]**(half-2), z) < 0
        results.append(square)
    return results


def check_local_faces():
    pair_count = 0
    for length, times in product((4, 6, 8), (4, 6, 8)):
        periods = (length, length, length, times)
        half = length//2
        vertices = tuple(product(*(range(p) for p in periods)))
        def advance(site, direction):
            x = list(site)
            x[direction] = (x[direction] + 1) % periods[direction]
            return tuple(x)
        def face(site, i, j):
            return {(site, i), (advance(site, i), j), (advance(site, j), i), (site, j)}
        active = set()
        for site in vertices:
            x, y, z, t = site
            if x == y and t % 2 == 0:
                active.add((site, 2))
            if (x-y) % length == half and z % 2 == 0:
                active.add((site, 3))
        assert all(len(active & face(site, i, j)) <= 1
                   for site in vertices for i, j in combinations(range(4), 2))
        for span in (1, 2, times):
            pairs = set()
            window = [(times-1+t) % times for t in range(span)]
            for s, z, t in product(range(length), range(length), window):
                a, = active & face((s, s, z, t), 2, 3)
                for j in (s, (s+half) % length):
                    b, = active & face(((j+half) % length, j, z, t), 2, 3)
                    assert (a, b) not in pairs
                    pairs.add((a, b))
            assert len(pairs) == 2*length*length*span
            pair_count += len(pairs)
    for beta in (Q(2), Q(5, 2), Q(12), Q(73, 2), Q(1000)):
        denominator = (4+6*beta)*(3+12*beta)
        assert 108*beta**2-denominator == (beta-2)*(36*beta+6)
        assert beta**2*3/denominator >= Q(1, 36)
    assert 2*Q(1, 36)**2 == Q(1, 648) and 2*Q(1, 4)**2 == Q(1, 8)
    return pair_count


def circular_product(a, b):
    size = len(a)
    return [sum(a[j]*b[(k-j) % size] for j in range(size)) for k in range(size)]


def check_additive_current():
    count = 0
    for length in range(4, 22, 2):
        half = length//2
        for regularize in (False, True):
            # D*T_epsilon has integer entries because epsilon/L = 1/D.
            scale = length*10*half*5**(half-1) if regularize else 1
            row = [int(regularize)]*length
            row[0] += 3*scale
            row[1] += scale
            row[-1] += scale
            signed = [0]*length
            signed[1], signed[-1] = row[1], -row[-1]
            data = [[1] + [0]*(length-1)]
            for _ in range(half):
                data.append(circular_product(data[-1], row))
            z = length*data[half][half]
            assert 2*length <= Q(z, scale**half) <= 2*length + Q(1, 5)
            for r in range(1, half):
                first = circular_product(signed, data[r-1])
                second = circular_product(signed, data[half-r-1])
                c = Q(length*circular_product(first, second)[half], z)
                assert Q(39, 41) <= c <= 1
                if not regularize:
                    assert c == 1
                count += 1
    return count


if __name__ == "__main__":
    print("diagonal reflections checked:", check_lattice())
    print("half-turn-odd wall square in the finite bridge:", check_endpoint_conditioning())
    print("ordinary-axis spectral shells checked:", check_axial_heat())
    check_matching_signal()
    print("two-route endpoint defect checked on L=4 through 24")
    print("narrow-slab reflection squares:", [str(x) for x in check_negative_narrow_band()])
    print("one-to-one pairs of original active links checked:", check_local_faces())
    print("distinct current pairs checked:", check_additive_current())
