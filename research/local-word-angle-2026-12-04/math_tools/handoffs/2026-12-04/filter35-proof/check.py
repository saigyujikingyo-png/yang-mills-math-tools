"""Exact finite checks for the filtered Wilson thermal Gram comparison."""

from fractions import Fraction as F
from itertools import product
from math import prod


def determinant(rows):
    matrix = [list(map(F, row)) for row in rows]
    out = F(1)
    for col in range(len(matrix)):
        pivot = next((i for i in range(col, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            matrix[pivot], matrix[col] = matrix[col], matrix[pivot]
            out = -out
        diagonal = matrix[col][col]
        out *= diagonal
        for row in range(col + 1, len(matrix)):
            scale = matrix[row][col] / diagonal
            for j in range(col + 1, len(matrix)):
                matrix[row][j] -= scale * matrix[col][j]
    return out


def polynomial(coefficients, x):
    return sum(a * x**j for j, a in enumerate(coefficients))


def spin_transfer(w, n, x, y):
    return (1 + x * y * w**n) / 2


def spin_trace(length, n, r, u, amplitude):
    states = list(product([-1, 1], repeat=2))
    trace = F(0)
    for x, y in product(states, repeat=2):
        hx = x[0] + amplitude * x[1]
        hy = y[0] + amplitude * y[1]
        near = spin_transfer(r, n, x[0], y[0]) * spin_transfer(u, n, x[1], y[1])
        far = (spin_transfer(r, length - n, y[0], x[0])
               * spin_transfer(u, length - n, y[1], x[1]))
        trace += hx * hy * near * far
    return trace / ((1 + r**length) * (1 + u**length))


def check_circles():
    count = 0
    for length in [4, 6, 10, 20, 34]:
        r, u = F(1, 2), F(length - 1, length)
        amplitude = F(1, length**5)
        modes = [(r, 1 / (1 + r**length)), (u, amplitude**2 / (1 + u**length))]

        def w(n):
            return sum(mass * (s**n + s**(length - n)) for s, mass in modes)

        for n in [-1, 0, 1, 2, length // 2, length - 1]:
            assert spin_trace(length, n, r, u, amplitude) == w(n)
            count += 1
        loss = [(s, mass * (1 - s*s)) for s, mass in modes]
        assert sum(v / s for s, v in loss) <= 2 * sum(v for _, v in loss)
        assert w(-1) - w(1) == sum(v * (1 / s - s**(length - 1)) for s, v in loss)
        # The degree-one cancellation leaves only the slow ordered transition.
        filtered = sum((s-r)**2 * v for s, v in loss)
        assert filtered == loss[1][1] * (u-r)**2 > 0
        assert length * (1/u - 1) < 2  # -log u <= 1/u - 1

        for a, b in product([-1, 1], repeat=2):
            plus = spin_transfer(r, 1, a, 1) * spin_transfer(r, 1, 1, b)
            minus = spin_transfer(r, 1, a, -1) * spin_transfer(r, 1, -1, b)
            variance = 4 * plus * minus / (plus + minus)**2
            assert variance >= F(9, 25)
        for degree in range(1, min(4, (length - 2)//2) + 1):
            for coeff in product([-1, 0, 2], repeat=degree+1):
                target = sum(polynomial(coeff, s)**2 * v for s, v in loss)
                raw = sum(a*b*(w(i+j) - w(i+j+2))
                          for i, a in enumerate(coeff) for j, b in enumerate(coeff))
                reverse = sum(polynomial(coeff, 1/s)**2 * s**(length-2) * v
                              for s, v in loss)
                assert target - raw == reverse >= 0
                count += 1
    return count


def check_multichannel_circle():
    # Three real ordered transition rows with different spatial mixing.
    rows = [(F(1, 4), (1, -2)), (F(3, 5), (2, 3)), (F(7, 8), (-1, 2))]
    coeff = [(F(-2), F(1)), (F(3), F(2)), (F(1), F(-1)), (F(-1), F(-3))]
    length = 16

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    def bilinear(n, a, b):
        return sum((s**n + s**(length - n)) * dot(v, a) * dot(v, b)
                   for s, v in rows)

    raw = sum(bilinear(i+j, a, b) - bilinear(i+j+2, a, b)
              for i, a in enumerate(coeff) for j, b in enumerate(coeff))
    forward, reverse = F(0), F(0)
    for s, v in rows:
        spatial = [dot(v, c) for c in coeff]
        forward += (1-s*s) * polynomial(spatial, s)**2
        reverse += (1-s*s) * s**(length-2) * polynomial(spatial, 1/s)**2
    assert forward == raw + reverse and reverse > 0


def check_filter_weights():
    support = [F(1, 19), F(1, 3), F(2, 3), F(31, 32)]
    count = 0
    for weights in product([F(1, 8), F(1, 3), F(2)], repeat=4):
        norm = sum(weights)
        inverse = sum(w/s for s, w in zip(support, weights)) / norm
        for degree in range(1, 6):
            coefficients = [F(j+1, (degree+1)*(degree+2)//2) for j in range(degree+1)]
            q = [polynomial(coefficients, s) for s in support]
            assert sum(w*s**(2*degree) for w, s in zip(weights, support)) >= norm / inverse**(2*degree)
            assert all(s**degree <= p <= 1 for s, p in zip(support, q))
            qw = [w*p*p for w, p in zip(weights, q)]
            assert sum(qw) >= polynomial(coefficients, 1 / inverse)**2 * norm
            for order in range(4):
                filtered = [w*(1-s)**(2*order) for w, s in zip(qw, support)]
                assert sum(filtered[2:])*sum(qw) <= sum(qw[2:])*sum(filtered)
                count += 1
    for m in range(51):
        for s in [F(i, 120) for i in range(121)]:
            assert (m+2)*s**m*(1-s*s) <= 2
            count += 1
    return count


def transverse(v):
    norm = sum(t*t for t in v)
    return [[(norm if i == j else 0) - v[i]*v[j] for j in range(3)]
            for i in range(3)]


def check_maxwell():
    vectors = list(product([-2, -1, 1, 2], repeat=3))
    count = 0
    for v, w in product(vectors, repeat=2):
        a, b = transverse(v), transverse(w)
        schur = [[a[i][j]*b[i][j] for j in range(3)] for i in range(3)]
        assert schur[0][0] > 0
        assert schur[0][0]*schur[1][1] > schur[0][1]**2
        assert determinant(schur) > 0
        count += 1
    # Three actual q=(theta,theta,theta) choices, all at total k=0.
    # x=e^-omega fixes cos(theta)=1-(x+x^-1-2)/6, so all three are admissible.
    photons = [F(1, 2), F(1, 3), F(1, 4)]
    energies = [x*x for x in photons]
    assert all(-1 < 1 - (x + 1/x - 2)/6 < 1 for x in photons)
    weights = [F(3, 2) * (1-s*s) * ((1-x)/(1+x))**2 for s, x in zip(energies, photons)]
    gram = [[F(4 if i == j else 1, 9) for j in range(3)] for i in range(3)]
    moments = [[sum(w*s**(i+j) for s, w in zip(energies, weights))
                for j in range(3)] for i in range(3)]
    vandermonde = prod(energies[j]-energies[i] for j in range(3) for i in range(j))
    assert determinant(moments) == prod(weights)*vandermonde**2 > 0
    matrix = [[moments[i//3][j//3]*gram[i%3][j%3] for j in range(9)] for i in range(9)]
    assert determinant(matrix) == determinant(moments)**3 * determinant(gram)**3 > 0
    return count


def check_missing_mode():
    for volume in [3, 8, 16, 31]:
        zero_mode = [F(1) for _ in range(volume)]
        projector = [[F(int(i == j)) - F(1, volume) for j in range(volume)]
                     for i in range(volume)]
        assert all(sum(a*b for a, b in zip(row, zero_mode)) == 0 for row in projector)
        assert all(abs(F(int(i == j))-projector[i][j]) == F(1, volume)
                   for i in range(volume) for j in range(volume))


if __name__ == "__main__":
    print("thermal trace and reflected forms:", check_circles())
    check_multichannel_circle()
    print("multichannel forward/reverse identity passed")
    print("inverse and monotone filters, reverse-factor budget:", check_filter_weights())
    print("transverse Schur products:", check_maxwell())
    print("three genuine total-zero-momentum nodes give a positive 9 by 9 Gram")
    check_missing_mode()
    print("four spatial zero-mode controls passed")
