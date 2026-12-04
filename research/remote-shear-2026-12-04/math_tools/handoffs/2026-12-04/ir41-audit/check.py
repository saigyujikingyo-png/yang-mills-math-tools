"""Independent fixed-displacement checks. Run from any directory; no files are written."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import argparse
import hashlib
import json


def moment_coefficients(order):
    # Apply (r^-1 d/dr)^k to w at zero transverse displacement.
    kernel = {(0, 0): 1}
    for _ in range(order):
        updated = Counter()
        for (q, power), coeff in kernel.items():
            updated[q + 1, power + 1] += coeff
            if power:
                updated[q, power + 2] += power * coeff
        kernel = updated
    # The true two time-arm differences integrate the second time derivative.
    answer = Counter()
    for (q, power), coeff in kernel.items():
        answer[q + 2, power] += coeff
        answer[q + 1, power + 1] += 2 * power * coeff
        answer[q, power + 2] += power * (power + 1) * coeff
    return dict(answer)


def moments():
    assert moment_coefficients(1) == {(3, 1): 1, (2, 2): 2, (1, 3): 2}
    assert moment_coefficients(2) == {(4, 2): 1, (3, 3): 5, (2, 4): 12, (1, 5): 12}
    assert moment_coefficients(3) == {
        (5, 3): 1, (4, 4): 9, (3, 5): 39, (2, 6): 90, (1, 7): 90,
    }
    # Leading k=1,2 constants for w(r)=r^-8 after both true time differences.
    normalized = []
    for k in (1, 2):
        double_factorial = factorial(2 * k) // (2**k * factorial(k))
        total = sum(coeff * factorial(7 + q) // factorial(7)
                    for (q, _), coeff in moment_coefficients(k).items())
        normalized.append(F(double_factorial * total, 72))
    p2, p4 = normalized
    assert (p2, p4, (p4 - p2**2) / 4) == (F(110, 9), 520, F(7505, 81))
    print("spatial moments verified; t^4 e2 / R^4 for Maxwell tends to", (p4 - p2**2) / 4)


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def shear(a, b):
    return a[0]*b[0] - a[1]*b[1]


def e2(raw):
    same, near, far = raw
    return 1 - 2 * near**2 / (same * (same + far))


def maxwell_raw(time):
    return [sum(c * F(1, ((time + j)**2 + z*z)**4) for j, c in enumerate((1, -2, 1)))
            for z in (0, 1, 2)]


def box_counterexamples():
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    directions = [tuple(sign * x for x in axis) for axis in basis for sign in (-1, 1)]
    photons = [(n, u, cross(n, u)) for n in directions for u in basis
               if sum(x*y for x, y in zip(n, u)) == 0]
    assert len(photons) == 12
    photon_weights = Counter()
    for (n, u, v), (m, s, r) in product(photons, repeat=2):
        photon_weights[n[2] + m[2]] += (shear(u, s) + shear(v, r))**2
    assert [photon_weights[j] for j in range(-2, 3)] == [0, 16, 32, 16, 0]
    scalar_weights = Counter()
    for n, m in product(directions, repeat=2):
        if shear(n, m):
            scalar_weights[n[2] + m[2]] += shear(n, m)**2
    assert scalar_weights == {0: 8}
    # For a=kt>600, 2<s<3 gives exp[-a(s-2)] < 2^-240.
    # For j<=s<j+1, j>=3, successive majorants have ratio at most 9*2^-600.
    assert F(7, 5)**2 < 2 and F(5, 4)**4 * F(11, 9)**6 < 9
    tail = F(5**6 * 3**4, 64 * 2**240) + F(2 * 9**6 * 4**4, 64 * 2**600)
    assert tail < F(1, 10**65)
    time = 40000
    exact = time**2 * e2(maxwell_raw(time))
    assert 0 < exact < F(6, 10**8)
    for length, floor in ((200, 97), (400, 6)):
        assert F(6 * time, length) >= 600
        # Archimedean 3.14 < pi < 22/7; x^2/2-x^4/24 <= 1-cos(x).
        lower_x = 2 * F(314, 100) / length
        upper_x = 2 * F(22, 7) / length
        difference = lower_x**2 / 2 - upper_x**4 / 24
        bound = time**2 * difference**2 / (4 * (1 + tail))
        assert bound > floor
        print(f"Maxwell L={length} t^2 e2 > {floor}; rational lower bound {float(bound):.8f}")
    print(f"same infinite vacuum t^2 e2 = {float(exact):.12g}; scalar lowest weights {scalar_weights}")


def plaquette_masks(width):
    # All geometries use one labelled (4,2) array of positive oriented links.
    def bit(x, y, direction):
        return 1 << (2*(2*x + y) + direction)

    masks = []
    for x, y in product(range(4), range(2)):
        next_x = x - (x % width) + ((x + 1) % width)
        next_y = 1 - y
        masks.append(bit(x, y, 0) ^ bit(next_x, y, 1) ^ bit(x, next_y, 0) ^ bit(x, y, 1))
    return masks


def seam_bridge():
    small, large = plaquette_masks(2), plaquette_masks(4)
    assert [i for i, (p, q) in enumerate(zip(small, large)) if p != q] == [2, 3, 6, 7]
    assert small[0] == large[0] and small[1] == large[1]
    bins = Counter()
    for state in range(2**16):
        value = lambda mask: 1 - 2 * ((state & mask).bit_count() % 2)
        old_count = sum(value(p) > 0 for p in small)
        new_count = sum(value(p) > 0 for p in large)
        numerator = value(small[0])
        denominator = 2 + value(small[0]) * value(small[1])
        bins[old_count, new_count, numerator, denominator] += 1
    records = list(bins)

    def mean(geometry, observable):
        weights = [bins[r] * 2**r[geometry] for r in records]
        return sum(w * observable(r) for w, r in zip(weights, records)) / F(sum(weights))

    def score(r):
        return r[2]

    def denom(r):
        return r[3]

    q0 = mean(0, score) / mean(0, denom)
    q1 = mean(1, score) / mean(1, denom)
    assert q1 < q0
    for kappa in (F(1, 3), F(1), F(7)):
        def small_weight(r):
            ratio = F(2**r[1], 2**r[0])
            return ratio / (kappa + ratio)

        def large_weight(r):
            return 1 - small_weight(r)

        def centered(r):
            return score(r) - q0 * denom(r)

        def covariance_term(geometry, weight):
            bridge_value = mean(geometry, lambda r: weight(r)*centered(r)) / mean(geometry, weight)
            return bridge_value - mean(geometry, centered)

        old_term = covariance_term(0, small_weight)
        new_term = covariance_term(1, large_weight)
        assert (old_term - new_term) / mean(1, denom) == q1 - q0
    print("65536 exact Z2 Wilson link arrays; two-box q0, one-box q1, drift:", q0, q1, q1 - q0)


def wilson_event(check_archive):
    # Outward enclosure of six existing t=2 intervals in units 10^-6.
    # Columns are D, (3/4)D-F1 and (3/4)D-F2.
    intervals = {
        4: [(F("129.221"), F("525.989")), (F("-20.622"), F("246.274")),
            (F("-45.165"), F("404.708"))],
        6: [(F("214.937"), F("427.940")), (F("30.677"), F("172.597")),
            (F("148.650"), F("329.150"))],
    }
    if check_archive:
        path = Path(__file__).resolve().parent.parent / "oblique-shear/report.json"
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest == "62505eb4fd8d550efa2df6a12aa4664deb263efe84c9ba0da5a001b2cd55180b"
        report = json.loads(path.read_text(), parse_float=F)
        for side, columns in intervals.items():
            for j, (lo, hi) in enumerate(columns):
                assert lo <= 10**6 * report[str(side)]["low"][0][j]
                assert hi >= 10**6 * report[str(side)]["high"][0][j]
    for side, (d, h1, h2) in intervals.items():
        mesh = F(1) if side == 4 else F(1, 2)
        endpoint_d = d[0] if h1[0] < 0 else d[1]
        average_loss = F(1, 4) + h1[0] / endpoint_d
        lower = 4 * mesh * average_loss
        fraction_first_mode = average_loss / mesh
        endpoint_far = endpoint_d * (1 - fraction_first_mode * (2 - 2*(1-mesh)**2))
        assert 0 < fraction_first_mode < 1
        assert h2[0] <= F(3, 4) * endpoint_d - endpoint_far <= h2[1]
        assert lower > (F(361, 1000) if side == 4 else F(643, 1000))
        # A single nonzero cosine gives exactly zero optimal two-neighbour residual.
        same, cosine = (F(134), F(-1)) if side == 4 else (F(230), F(1, 2))
        double_cosine = 2 * cosine**2 - 1
        observed = (same, same * (F(3, 4) - cosine), same * (F(3, 4) - double_cosine))
        assert all(lo < value < hi for (lo, hi), value in zip((d, h1, h2), observed))
        if check_archive:
            assert all(10**6 * report[str(side)]["low"][0][j] < v < 10**6 * report[str(side)]["high"][0][j]
                       for j, v in enumerate(observed))
        assert e2((same, same * cosine, same * double_cosine)) == 0
        print(f"archived SU(2) L={side}, t=2: t^2 B/D >= {float(lower):.8f}; e2=0 compatible")


def one_wall():
    for side, epsilon_squared, gram, target in (
        (4, F("6.8703e-127"), F("7.32392e-19"), F("5.2696e-85")),
        (6, F("5.8968e-269"), F("9.40744e-19"), F("1.8580e-156")),
    ):
        assert (18 * side**3 * target)**2 < epsilon_squared * gram**2
    print("single-wall negative-time six source/reader lower budgets squared exactly")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", action="store_true", help="also read and check the original interval archive")
    args = parser.parse_args()
    moments()
    box_counterexamples()
    seam_bridge()
    wilson_event(args.archive)
    one_wall()
