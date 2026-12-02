"""Check the two conditional projections on an exactly summed periodic spin chain."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def check():
    n = 6
    spins = list(product((-1, 1), repeat=n))
    visible = defaultdict(lambda: [0, 0, 0])
    localized = {}
    for x in spins:
        chain = 3 ** sum(x[i] == x[(i+1) % n] for i in range(n))
        for y in spins:
            weight = chain * 2 ** sum(a == b for a, b in zip(x, y))
            row = visible[y]
            row[0] += weight
            row[1] += weight * x[0]
            row[2] += weight * x[3]
            means = []
            for i in (0, 3):
                powers = [3 ** ((x[(i-1) % n] == v) + (x[(i+1) % n] == v))
                          * (2 if y[i] == v else 1) for v in (-1, 1)]
                means.append(Fraction(powers[1] - powers[0], sum(powers)))
            localized[x, y] = (weight, *means)
    z = sum(row[0] for row in visible.values())
    projected_cross = sum(Fraction(a*b, total) for total, a, b in visible.values()) / z
    raw_cross = near_cross = residual_cross = near_var = long_var = Fraction(0)
    for (x, y), (weight, phi, psi) in localized.items():
        total, a, b = visible[y]
        m, v = Fraction(a, total), Fraction(b, total)
        prob = Fraction(weight, z)
        raw_cross += prob * x[0] * x[3]
        near_cross += prob * phi * psi
        residual_cross += prob * (phi-m) * (psi-v)
        near_var += prob * (phi-psi)**2
        long_var += prob * (m-v)**2
    assert raw_cross == near_cross == Fraction(16, 65)
    assert near_cross - projected_cross == residual_cross != 0
    assert near_var > long_var > 0
    print("periodic spin control: separated local means", raw_cross,
          "full-column projected cross", projected_cross)

    for n in range(4, 17):
        for x in (Fraction(0), Fraction(1, 7), Fraction(2, 5), Fraction(1)):
            kernel = [x**k + x**(n-k) for k in range(n+1)]
            for k in range(1, n):
                assert kernel[k] == kernel[n-k]
                assert all(kernel[j] >= kernel[k] for j in range(1, min(k, n-k)+1))


if __name__ == "__main__":
    check()
