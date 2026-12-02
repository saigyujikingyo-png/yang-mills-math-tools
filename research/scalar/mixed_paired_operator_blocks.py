"""Finite Wilson face truncations and electric spatial readouts; no sampling."""

import math

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import gammainc, ive


def cutoff_coefficients(beta, degree):
    """SU(2) character coefficients of the positive degree-D face weight."""
    power = np.zeros(degree + 1)
    power[0] = 1
    factor = math.exp(-2 * beta)
    coefficients = factor * power
    for k in range(1, degree + 1):
        following = power.copy()
        following[1:] += power[:-1] / 2
        following[:-1] += power[1:] / 2
        power = following
        factor *= beta / k
        coefficients += factor * power
    return coefficients


def wilson_coefficients(beta, degree):
    dimensions = np.arange(1, degree + 2)
    return 2 * dimensions * ive(dimensions, beta) / beta


def ring_spectrum(beta_e, beta_s, degree, exact):
    """Single magnetic square with four dynamical electric links, Gauss sector."""
    if exact:
        electric = wilson_coefficients(beta_e, degree)
        magnetic = wilson_coefficients(beta_s, 2 * degree)
    else:
        electric = cutoff_coefficients(beta_e, degree)
        magnetic = cutoff_coefficients(beta_s, degree)
    electric_half = (electric / np.arange(1, degree + 2)) ** 2
    matrix = np.zeros((degree + 1, degree + 1))
    for i in range(degree + 1):
        for j in range(i + 1):
            weight = magnetic[i - j : i + j + 1 : 2].sum()
            matrix[i, j] = matrix[j, i] = electric_half[i] * weight * electric_half[j]
    return eigvalsh(matrix)[::-1]


def face_tail(beta, degree):
    return gammainc(degree + 1, 2 * beta)


def lost_weight(probability, number):
    return -math.expm1(number * math.log1p(-probability))


def rate(z):
    return z * math.asinh(z) - math.hypot(1, z) + 1


def spin_error(length, beta, threshold):
    return 3 * length**3 * (threshold + 1) * math.exp(
        -6 * beta * rate(threshold / (3 * beta))
    )


def coarse_plaquettes(length, block):
    """Count fine plaquettes all of whose edges belong to the coarse grid."""
    covered = 0
    for x in np.ndindex(length, length, length):
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            xi, xj = list(x), list(x)
            xi[i] = (xi[i] + 1) % length
            xj[j] = (xj[j] + 1) % length
            edges = [(x, i), (xi, j), (xj, i), (x, j)]
            covered += all(
                all(site[d] % block == 0 for d in range(3) if d != axis)
                for site, axis in edges
            )
    return covered


def four_end_laws(a, projection):
    size = len(a)
    basis = []
    for i in range(size):
        for j in range(i):
            vector = np.zeros((size, size))
            vector[i, j], vector[j, i] = 1/math.sqrt(2), -1/math.sqrt(2)
            basis.append(vector.ravel())
    basis = np.stack(basis, axis=1)

    def restrict(left, right):
        return basis.T @ np.kron(left, right) @ basis

    k = a @ a
    coarse = projection @ k @ projection
    loss = a @ (np.eye(size) - projection) @ a
    residual = restrict(loss, k) + restrict(k, loss) - restrict(loss, loss)
    wedge_a = restrict(a, a)
    independently = wedge_a @ (np.eye(len(residual)) - restrict(projection, projection)) @ wedge_a
    assert np.allclose(residual, independently, rtol=1e-11, atol=1e-14)
    assert eigvalsh(residual)[0] > -1e-12
    edge = eigvalsh(restrict(k, k))[-1]
    coarse_edge = eigvalsh(restrict(coarse, coarse))[-1]
    remainder = eigvalsh(residual)[-1]
    assert edge <= coarse_edge + remainder + 2e-13
    return edge, coarse_edge, remainder


def main():
    print("L beta D per_face one_step all_faces_cube")
    for length, beta, degree in [(3, 2.299188, 22), (6, 2.510363, 20),
                                  (6, 2.510363, 24), (6, 2.510363, 31)]:
        tail = face_tail(beta, degree)
        print(length, beta, degree, f"{tail:.9g}", f"{lost_weight(tail, 6*length**3):.9g}",
              f"{lost_weight(tail, 6*length**4):.9g}")
        coefficients = cutoff_coefficients(beta, degree)
        assert np.all(coefficients >= 0)
        assert abs(coefficients @ np.arange(1, degree + 2) - (1 - tail)) < 2e-14

    beta = 2.510363
    reference = ring_spectrum(beta, beta, 30, True)[:3]
    assert np.allclose(reference, ring_spectrum(beta, beta, 38, True)[:3], atol=1e-16)
    ratio = reference[1] / reference[0]
    print("ring D Wilson_ratio polynomial_ratio discrepancy certified_bound")
    for degree in [3, 5, 8, 12]:
        eigenvalues = ring_spectrum(beta, beta, degree, False)[:3]
        approximate = eigenvalues[1] / eigenvalues[0]
        bound = lost_weight(face_tail(beta, degree), 5)
        assert np.all(eigenvalues <= reference + 4e-16)
        assert abs(approximate - ratio) <= bound + 4e-14
        print(degree, f"{ratio:.10f}", f"{approximate:.10f}",
              f"{abs(ratio-approximate):.7g}", f"{bound:.7g}")

    slope = 11 / (3 * math.pi**2)
    print("physical exponents", slope * (12 * math.log(6) - 10),
          6 * slope * rate(2) - 3, 6 * slope * rate(6.5 / 3) - 3)
    print("hard spin error", spin_error(6, beta, 16))
    projection = np.kron(np.eye(2), np.full((2, 2), 0.5))
    b = np.array([[0.4, 0.1, 0.6, 0.2], [0.3, 0.7, 0.1, 0.2],
                  [0.5, 0.2, 0.3, 0.1], [0.2, 0.2, 0.1, 0.9]])
    print("four-end full coarse residual", four_end_laws(b.T @ b, projection))
    rank_one = np.outer(b[0], b[0])
    assert max(abs(x) for x in four_end_laws(rank_one, projection)) < 2e-14
    r = ive(2, beta) / ive(1, beta)
    for length, block in [(12, 2), (18, 3)]:
        covered = coarse_plaquettes(length, block)
        assert covered == 0
        print("electric", length, block, "retained fine plaquettes", covered,
              "one-step edge", r**4, "coarse edge", r**(4*block), "remainder", r**6)


if __name__ == "__main__":
    main()
