"""Replay the time-zero threshold and signed temporal Gram controls."""

from fractions import Fraction as F
from math import ceil, comb, cos, exp, expm1, factorial, fsum, log, pi, sin, sqrt, tan


def rising(value, count):
    result = 1
    for j in range(count):
        result *= value + j
    return result


def determinant(matrix):
    rows = [list(row) for row in matrix]
    product = 1
    for j in range(len(rows)):
        for i in range(j, len(rows)):
            if rows[i][j]:
                break
        else:
            return 0
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            product *= -1
        pivot = rows[j][j]
        product *= pivot
        for i in range(j + 1, len(rows)):
            factor = rows[i][j] / pivot
            for k in range(j + 1, len(rows)):
                rows[i][k] -= factor * rows[j][k]
    return product


def simpson(function, left, right, intervals):
    assert intervals % 2 == 0
    step = (right - left) / intervals
    total = function(left) + function(right)
    for i in range(1, intervals):
        total += (4 if i % 2 else 2) * function(left + step * i)
    return total * step / 3


def exact_grams():
    # Strict Gamma determinants, including nonintegral weights.
    for shape in (F(1, 3), F(1), F(3, 2), F(3)):
        for size in range(1, 8):
            moment = [[rising(shape, i + j) for j in range(size)]
                      for i in range(size)]
            expected = 1
            for j in range(size):
                expected *= factorial(j) * rising(shape, j)
            assert determinant(moment) == expected
            # The identity holds for every spatial-moment sequence a.
            proxy = [F((-1) ** r, 3 + r) for r in range(size)]
            response = [
                [sum(comb(j, k) * proxy[j - k] * moment[i][k]
                     for k in range(j + 1)) for j in range(size)]
                for i in range(size)
            ]
            assert determinant(response) == proxy[0] ** size * expected


def hermite(order, x):
    # Probabilists' Hermite polynomial, with Gaussian exp(-x²/2).
    old, current = 1.0, x
    if order == 0:
        return old
    for k in range(1, order):
        old, current = current, x * current - k * old
    return current


def box_moments(size, transverse_only=False):
    # Integrate (-Laplacian)^r d_y d_z exp(-|x|²/2) on the actual box.
    one_axis = []
    for left in (0.0, 0.5):
        one_axis.append([
            simpson(lambda x: hermite(order, x) * exp(-x * x / 2), left, 1, 128)
            for order in range(2 * size)
        ])
    x_integral, transverse_integral = one_axis
    result = []
    for r in range(size):
        integral = 0.0
        for a in range(r + 1):
            for b in range(r - a + 1):
                c = r - a - b
                if transverse_only and c:
                    continue
                coefficient = comb(r, a) * comb(r - a, b) * (-1) ** r
                integral += (coefficient * x_integral[2 * a]
                             * transverse_integral[2 * b + 1]
                             * transverse_integral[2 * c + 1])
        result.append(integral)
    assert result[0] > 1 / 80
    return result


def box_control(size, spatial, radial_shape):
    shape = 1.0
    H = [[rising(shape, i + j) for j in range(size)] for i in range(size)]
    C = [[sum(comb(j, k) * spatial[j - k] * H[i][k] for k in range(j + 1))
          for j in range(size)] for i in range(size)]
    det = determinant(C)
    assert abs(det / (spatial[0] ** size * determinant(H)) - 1) < 1e-8
    # Determinant and trace give an illustrative conservative lower estimate.
    frobenius_squared = sum(x ** 2 for row in C for x in row)
    trace_W = sum(H[i][i] / 4 for i in range(size))
    trace_D = sum(pi ** 1.5 / 2 * rising(shape + radial_shape, 2 * i) for i in range(size))
    return 2 * det ** 2 / (frobenius_squared ** (size - 1) * trace_W * trace_D)


def bessel_jets(nodes, v0, degree):
    return [[sum((x ** n) * v0 ** (n - k) * comb(n, k) / factorial(n) ** 2
                 for n in range(k, degree + 1)) for k in range(len(nodes))]
            for x in nodes]


def angle_control():
    all_nodes = [F(0), F(1, 16), F(1, 9), F(1, 4), F(1, 2)]
    for size in range(1, len(all_nodes) + 1):
        nodes = all_nodes[:size]
        lower = F(1)
        for i in range(size):
            for j in range(i + 1, size):
                lower *= nodes[j] - nodes[i]
            lower /= factorial(i) ** 2
        assert determinant(bessel_jets(nodes, F(9, 4), size - 1)) == lower
        last = lower
        for degree in range(size, size + 4):
            value = determinant(bessel_jets(nodes, F(9, 4), degree))
            assert value >= last
            last = value

    offsets = [F(0), F(1, 2), F(5, 4)]
    jets = bessel_jets([s * s / 4 for s in offsets], F(1), 18)
    transpose = list(map(list, zip(*jets)))
    weights = []
    for column in range(3):
        replaced = [row[:] for row in transpose]
        for i in range(3):
            replaced[i][column] = F(i == 2)
        weights.append(float(determinant(replaced) / determinant(transpose)))
    u, qx, qy, qz = 1.25, 0.4, 0.3, 0.7
    target = (u + qx * qx + qy * qy) ** 2
    for count in (256, 1024, 4096):
        time = 1 / tan(2 * pi / count)  # R=1 and m0=1
        scale = sqrt(time / 2)
        energy = sqrt((1 + u / time) ** 2 + (qx * qx + qy * qy + qz * qz) / scale ** 2)
        values = []
        for s in map(float, offsets):
            terms = [exp(-s * energy * cos(2 * pi * i / count))
                     * cos(s * qz / scale * sin(2 * pi * i / count))
                     for i in range(count)]
            values.append(fsum(terms) / count)
        scaled = (time / 2) ** 2 * fsum(weight * mean for weight, mean in zip(weights, values))
        print(f"Actual N-angle second direction, N={count}: {scaled:.8f}, limit={target:.8f}")
    assert abs(scaled - target) < 0.01


def angular_averages(p):
    # Spherical means of |exp(i p_y)-1|² and its product with the z shift.
    if abs(p) < 0.7:
        p2 = p * p
        single = sum(2 * (-1) ** (n + 1) * p2 ** n / factorial(2 * n + 1)
                     for n in range(1, 11))
        double = sum(4 * (-1) ** n * (2 ** n - 2) * p2 ** n / factorial(2 * n + 1)
                     for n in range(2, 11))
        return single, double
    sinc = sin(p) / p
    diagonal = sin(sqrt(2) * p) / (sqrt(2) * p)
    return 2 * (1 - sinc), 4 * (1 - 2 * sinc + diagonal)


def exact_mass_kernel(time, intervals):
    # nu=dm on [1,2].  (m/E)dm=dE, so both mass integrals are exact.
    def terms(q):
        p = q * sqrt(2 / time)
        first = sqrt(1 + p * p)
        width = 3 / (sqrt(4 + p * p) + first)
        excess = p * p / (first + 1)

        def time_factor(t):
            return exp(-t * excess) * (-expm1(-t * width)) / t

        single, double = angular_averages(p)
        full = time_factor(time)
        visible = time_factor(time / 2) ** 2 / width
        return q * q * single * full, q * q * double * full, q * q * double * visible

    integrals = [simpson(lambda q: terms(q)[i], 0, 22, intervals) for i in range(3)]
    mother, full, visible = integrals
    return time * full / mother, time * time * visible / (4 * mother)


def sparse_log_partition(t):
    largest_index = ceil(max(30, 3 * sqrt(t / log(2))))
    log_weights = [-j * log(2) - t / j for j in range(1, largest_index + 1)]
    peak = max(log_weights)
    tail_ratio = exp(-largest_index * log(2) - peak)
    assert tail_ratio < 1e-11
    return peak + log(sum(exp(term - peak) for term in log_weights))


def phase_controls():
    # Exact rank-one dual certificate and a full-support uniform phase.
    C, W = F(3, 4), F(7, 6)
    for witness in (F(-2), F(1, 2), C / W):
        dual = 2 * C * witness - W * witness ** 2
        assert C ** 2 / W - dual == W * (witness - C / W) ** 2
    assert (F(0) + F(1)) / 2 == F(1, 2)  # E[xi], the mixed threshold atom.

    # Real response determinant after two frozen contrasts.
    C00, C01, C10, C11 = F(3, 5), F(2, 5), F(-1, 7), F(5, 13)
    alpha, beta = F(4, 7), F(-1, 4)
    z = C11 - alpha * C10 - beta * C01 + alpha * beta * C00
    assert (C00 * z - (C01 - alpha * C00) * (C10 - beta * C00)
            == C00 * C11 - C01 * C10)

    # A positive scalar gap and continuous data in each finite test.
    for q in (4, 16, 64):
        visibility = lambda xi: 1 - (1 - xi) ** q
        assert visibility(F(0)) == 0 and visibility(F(1, 2)) >= 1 - F(1, 16)
        # Integral of the square, using exactly the same two copied fields.
        integral = 1 - F(2, q + 1) + F(1, 2 * q + 1)
        assert 0 < integral < 1


def pair_boxes():
    # For harmonic homogeneous h_l, apply -Laplacian to h_l P(|y|²) G.
    for dimension, harmonic_degree in ((6, 2), (5, 1)):
        polynomials = [[F(1)]]
        h = F(1, 16)
        intervals = []
        for i in range(1, 8):
            coefficients = polynomials[-1]
            result = [F(0)] * (len(coefficients) + 1)
            for power, value in enumerate(coefficients):
                if power:
                    result[power - 1] -= power * (4 * (power - 1)
                                                  + 4 * harmonic_degree + 2 * dimension) * value
                result[power] += (4 * power + 2 * harmonic_degree + dimension) * value
                result[power + 1] -= value
            polynomials.append(result)
            transverse = 4 if dimension == 6 else 2
            low = 2 * (i - h) ** 2 + transverse * (1 - h) ** 2
            high = 2 * (i + h) ** 2 + transverse * (1 + h) ** 2
            if dimension == 5:
                high += 2 * h * h
            intervals.append((low, high))
            assert all(a[1] < b[0] for a, b in zip(intervals, intervals[1:]))

            centers = [2 * j * j + transverse for j in range(1, i + 1)]
            expected = (-1) ** (i * (i - 1) // 2)
            for j in range(i):
                for k in range(j + 1, i):
                    expected *= centers[k] - centers[j]
            pair_matrix = [[sum(v * x ** degree for degree, v in enumerate(polynomial))
                            for polynomial in polynomials[:i]] for x in centers]
            assert determinant(pair_matrix) == expected


def main():
    exact_grams()
    phase_controls()
    angle_control()
    pair_boxes()
    print("Exact Gamma, triangular, and two-particle box determinants for K=1..7 and phase checks passed.")
    spatial = box_moments(4)
    angular = box_moments(4, transverse_only=True)
    for k in range(1, 5):
        axial = box_control(k, spatial, 2.5)
        rotated = box_control(k, angular, 2)
        print(f"One physical box, K={k}: estimates / m0, axial={axial:.8g}, rotated={rotated:.8g}")

    for t in (50, 200, 800, 3200):
        full, visible = exact_mass_kernel(t, 480)
        fine = exact_mass_kernel(t, 960)
        assert max(abs(a - b) for a, b in zip((full, visible), fine)) < 1e-8
        print(f"T={t}: full(T Q/D)={full:.8f}, broad(T² I/(4D))={visible:.8f}")
    assert abs(full - 1) < 0.002 and abs(visible - 1) < 0.003

    expected = -2 * (sqrt(2) - 1) * sqrt(log(2))
    for t in (10_000, 1_000_000, 10_000_000):
        log_factor = 2 * sparse_log_partition(t / 2) - sparse_log_partition(t)
        scaled = log_factor / sqrt(t)
        print(f"Atomic accumulation, T={t}: log visibility / sqrt(T)={scaled:.8f}, limit={expected:.8f}")
    assert abs(scaled - expected) < 0.003


if __name__ == "__main__":
    main()
