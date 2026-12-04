"""Exact checks for reciprocal time filters and the phase-localized spin example."""

from fractions import Fraction as F
from itertools import product
from math import comb, isqrt


def polynomial(coefficients, x):
    value = F(0)
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def reciprocal_sum(coefficients, span):
    result = [F(0)] * (span + 1)
    for index, coefficient in enumerate(coefficients):
        result[index] += coefficient
        result[span - index] += coefficient
    return result


def window(x):
    """A trapezoid with support [1/4, 3/4], plateau [3/8, 5/8]."""
    return max(0, min(1, 8 * (x - F(1, 4)), 8 * (F(3, 4) - x)))


def bernstein_coefficients(degree):
    coefficients = [F(0)] * (degree + 1)
    for j in range(degree + 1):
        weight = window(F(j, degree)) * comb(degree, j)
        for l in range(degree - j + 1):
            coefficients[j + l] += weight * comb(degree - j, l) * (-1) ** l
    return coefficients


def check_window():
    checked = 0
    for degree in (4, 7, 12):
        coefficients = bernstein_coefficients(degree)
        order = degree - (3 * degree // 4)
        for span in (degree + 2, 5 * degree, 18 * degree):
            folded = reciprocal_sum(coefficients, span)
            assert folded == folded[::-1] and sum(folded) == 0
            tail = span - degree
            maximum = F(tail, tail + order) ** tail * F(order, tail + order) ** order
            for i in range(33):
                x = F(i, 32)
                original = polynomial(coefficients, x)
                approximation = polynomial(folded, x)
                assert 0 <= original <= 1
                assert (original - window(x)) ** 2 <= F(16, degree)
                assert abs(approximation - original) <= 2 ** degree * maximum
                if x:
                    assert x ** span * polynomial(folded, 1 / x) == approximation
                checked += 1
    return checked


def check_thermal_filter():
    spectrum = (F(1), F(3, 4), F(3, 4), F(1, 3), F(0))
    # Real symmetric insertion, including equal-energy and zero-eigenvalue entries.
    insertion = [[F(1 + (i + j) % 3 - 2 * ((i * j) % 3), 3)
                  for j in range(len(spectrum))] for i in range(len(spectrum))]
    checked = 0
    for coefficients, span in (([1, -1], 3), ([0, 2, -3, 1], 6),
                               (bernstein_coefficients(4), 7)):
        folded = reciprocal_sum(coefficients, span)
        for buffer, step, spare in product((1, 2), (1, 2), (0, 3)):
            length = 2 * buffer + (2 * span + spare) * step
            z = sum(value ** length for value in spectrum)

            def correlation(time):
                return sum(x ** (length - time) * y ** time * insertion[i][j] ** 2
                           for i, x in enumerate(spectrum)
                           for j, y in enumerate(spectrum)) / z

            moments = [correlation(buffer + n * step) for n in range(2 * span + 1)]
            ordinary = sum(c * d * moments[i + j] for i, c in enumerate(folded)
                           for j, d in enumerate(folded))
            upward = F(0)
            reverse = F(0)
            for i, x in enumerate(spectrum):
                for j, y in enumerate(spectrum):
                    if not 0 < y < x:
                        continue
                    ratio = y / x
                    weight = x ** length * insertion[i][j] ** 2 * ratio ** buffer / z
                    forward = weight * polynomial(folded, ratio ** step) ** 2
                    upward += forward
                    reverse += forward * ratio ** (spare * step)
            assert ordinary == upward + reverse
            assert upward <= ordinary <= 2 * upward
            if spare == 0:
                assert ordinary == 2 * upward
            checked += 1
    return checked


def matrix_product(left, right):
    return [[sum(x * y for x, y in zip(row, column)) for column in zip(*right)]
            for row in left]


def identity(size):
    return [[F(i == j) for j in range(size)] for i in range(size)]


def trace(matrix):
    return sum(matrix[i][i] for i in range(len(matrix)))


def spin_trace(diagonal, gaps, powers):
    """Trace of products in the actual sign basis, with multiplication insertions."""
    result = identity(len(diagonal))
    for gap in gaps:
        weighted = [[d * entry for entry in row] for d, row in zip(diagonal, powers[gap])]
        result = matrix_product(result, weighted)
    return trace(result)


def check_spin_model(size, period):
    a = F(1, size)
    slow = 1 - a
    fast = F(1, 2)
    sectors = 2 ** size
    length = size * period
    eta = [1 - a * a * F(j, sectors) for j in range(sectors)]
    total = sum(e ** length for e in eta)
    w0 = 1 / total
    assert F(1, sectors) <= w0 <= F(1, sectors) / (1 - a * a) ** length

    signs = list(product((1, -1), repeat=2))
    basis = list(product((0, 1), repeat=2))
    transfer = [[(1 + slow * y * u) * (1 + fast * z * v) / 4 for u, v in signs]
                for y, z in signs]
    powers = [identity(4)]
    for _ in range(length):
        powers.append(matrix_product(powers[-1], transfer))
    zspin = trace(powers[length])
    assert zspin == (1 + slow ** length) * (1 + fast ** length)
    eigen = [slow ** i * fast ** j for i, j in basis]
    root = isqrt(size)
    assert root * root == size
    active = [F(root * y + z) for y, z in signs]
    quiet = [F(z) for _, z in signs]

    # Compute the two loss Grams directly from all matrix elements of the
    # real multiplication operators in the orthonormal two-spin sign basis.
    thermal = {slow: F(0), fast: F(0)}
    vacuum = {slow: F(0), fast: F(0)}
    for diagonal, hot_weight, at_origin in ((active, w0, True), (quiet, 1 - w0, False)):
        for i, (iy, iz) in enumerate(basis):
            for j, (jy, jz) in enumerate(basis):
                if eigen[i] <= eigen[j]:
                    continue
                element = sum(value * y ** (iy + jy) * z ** (iz + jz)
                              for value, (y, z) in zip(diagonal, signs)) / 4
                if not element:
                    continue
                ratio = eigen[j] / eigen[i]
                loss = (1 - ratio ** 2) * element ** 2
                thermal[ratio] += hot_weight * eigen[i] ** length * loss / zspin
                if at_origin and i == 0:
                    vacuum[ratio] += loss
    assert thermal == {slow: (2 - a) * w0 / (1 + slow ** length),
                       fast: F(3, 4) / (1 + fast ** length)}
    assert vacuum == {slow: 2 - a, fast: F(3, 4)}
    assert sum(thermal.values()) >= F(3, 8)
    angle = vacuum[slow] / sum(vacuum.values())
    assert F(8, 11) - angle == 12 * a / (11 * (11 - 4 * a))

    for n in range(1, length):
        gaps = (n, length - n)
        hot_moment = (w0 * spin_trace(active, gaps, powers)
                      + (1 - w0) * spin_trace(quiet, gaps, powers)) / zspin
        assert a * hot_moment == (w0 * (slow ** n + slow ** (length - n)) / (1 + slow ** length)
                                  + a * (fast ** n + fast ** (length - n)) / (1 + fast ** length))

    for gaps in ((2, 3, length - 5), (1, 2, 3, length - 6)):
        fast_moment = spin_trace(quiet, gaps, powers) / zspin
        if len(gaps) % 2:
            assert fast_moment == 0
        else:
            assert fast_moment == ((fast ** sum(gaps[::2]) + fast ** sum(gaps[1::2]))
                                   / (1 + fast ** length))
        full = w0 * spin_trace(active, gaps, powers) / zspin + (1 - w0) * fast_moment
        # Every marked term in the monomial expansion contains the active flag.
        assert abs(full - fast_moment) <= w0 * (1 + root) ** len(gaps)
    return thermal[slow] / sum(thermal.values()), angle


def check_strictly_positive_model(size, period):
    a = F(1, size)
    sectors = 2 ** size
    length = size * period
    slow, fast, b = 1 - a, F(1, 2), 1 - a * a
    t = F(sectors - 1, sectors)
    zcenter = 1 + (sectors - 1) * b ** length
    stationary_components = ((F(1), t), (b, 1 - t))

    def center_entry(time, i, j):
        ui = sectors - 1 if i == 0 else 1
        uj = sectors - 1 if j == 0 else 1
        projection = F(ui * uj, sectors * (sectors - 1))
        return b ** time * (i == j) + (1 - b ** time) * projection

    # The rare indicator is a rank-one multiplication operator. Its ordinary
    # correlation closes a Markov cycle at the origin for each marked time.
    def at_origin(time):
        return center_entry(time, 0, 0)

    thermal_scalar = size * (at_origin(length) - slow ** 2 * at_origin(length - 2) * at_origin(2))
    thermal_scalar /= (1 + slow ** length) * zcenter
    thermal_spectral = sum(x ** length * tx * ty * (1 - (slow * y / x) ** 2)
                           for x, tx in stationary_components for y, ty in stationary_components)
    thermal_spectral *= size / ((1 + slow ** length) * zcenter)
    assert thermal_scalar == thermal_spectral
    assert 0 < thermal_scalar <= size * (1 - slow ** 2 * b ** 2) / zcenter
    ground = size * t * (1 - slow ** 2 * at_origin(2))
    assert ground == size * t * (1 - slow ** 2 * (b ** 2 + (1 - b ** 2) * t))

    if size == 4:
        signs = list(product((1, -1), repeat=2))
        states = [(i, y, z) for i in range(sectors) for y, z in signs]
        root = isqrt(size)

        def kernel(time, left, right):
            i, y, z = left
            j, u, v = right
            return (center_entry(time, i, j) * (1 + y * u * slow ** time)
                    * (1 + z * v * fast ** time) / 4)

        assert all(kernel(1, i, j) > 0 for i in states for j in states)
        zfull = (1 + slow ** length) * (1 + fast ** length) * zcenter
        values = [root * (i == 0) * y + z for i, y, z in states]
        for n in (1, length // 2):
            observed = a * sum(kernel(n, i, j) * kernel(length - n, j, i) * fi * fj
                               for i, fi in zip(states, values)
                               for j, fj in zip(states, values)) / zfull
            pair = at_origin(n) * at_origin(length - n) / zcenter
            folded = pair * (slow ** n + slow ** (length - n)) / (1 + slow ** length)
            folded += a * (fast ** n + fast ** (length - n)) / (1 + fast ** length)
            assert observed == folded
    fast_hot = F(3, 4) / (1 + fast ** length)
    return thermal_scalar / (thermal_scalar + fast_hot), ground / (ground + F(3, 4))


if __name__ == "__main__":
    points = check_window()
    traces = check_thermal_filter()
    for n in (4, 9):
        hot, ground = check_spin_model(n, period=2)
        print(f"N={n}: thermal band fraction {float(hot):.8f}, vacuum {ground}")
        hot_strict, ground_strict = check_strictly_positive_model(n, period=2)
        print(f"Strictly positive kernel: thermal {float(hot_strict):.8f}, vacuum {ground_strict}")
    print(f"Verified {points} rational filter evaluations and {traces} thermal identities.")
    print("Frozen-center vacuum: 8/11 minus 12a/[11(11-4a)]. Both vacuum fractions tend to 8/11.")
