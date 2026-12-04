"""Exact finite checks for layer translation, noisy observations, and the fixed response data."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

from maxwell import main as verify_maxwell, plane_paths


def transfer_moments():
    for period in [8, 12, 32, 64]:
        for s in [F(0), F(1, 7), F(3, 4), F(99, 100), F(1)]:
            moment = [s ** k + s ** (period - k) for k in range(period + 1)]
            for d in range(period + 1):
                assert moment[0] - moment[d] == (1 - s ** d) * (1 - s ** (period - d))
                assert moment[0] - moment[d] <= min(d, period - d) * (moment[0] - moment[1])
            for j in range((period - 3) // 4 + 1):
                gain = moment[j] - moment[j + 1]
                norm = moment[2*j] - 2*moment[2*j+1] + moment[2*j+2]
                assert F(0) <= norm <= gain
    print("periodic spatial displacement and forward time difference inequalities passed")


def reflection_of_face():
    def vertex_shift(v, axis, sign):
        result = list(v)
        result[axis] += sign
        return tuple(result)

    def plaquette(start, axis):
        return [start, vertex_shift(start, axis, 1),
                vertex_shift(vertex_shift(start, axis, 1), 2, 1), vertex_shift(start, 2, 1)]

    for x in [0, 1]:
        for axis in [0, 1]:
            for z in [-1, 0, 1]:
                original = plaquette((x, 0, z), axis)
                reflected = [(i, j, -k) for i, j, k in original]
                target = plaquette((x, 0, -z - 1), axis)
                reversed_loop = list(reversed(target))
                assert any(reflected == reversed_loop[k:] + reversed_loop[:k] for k in range(4))
    print("xz and yz reflection keep both transverse anchor points and reverse the loop")


def noisy_plane_counterexample():
    r, h = F(1, 2), 4
    walls_corr = 2 * r ** h / (1 + r ** (2*h))
    assert walls_corr == F(32, 257)
    rows = []
    for j in (1, 2):
        a = (r ** j - r ** (2*h - j)) / (1 - r ** (2*h))
        b = (r ** (h-j) - r ** (h+j)) / (1 - r ** (2*h))
        for s0, s1 in product([-1, 1], repeat=2):
            direct = (r ** j * s0 + r ** (h-j) * s1) / (1 + r ** h * s0 * s1)
            assert direct == a * s0 + b * s1
        rows.append([a, b])
    assert rows[0][0] * rows[1][1] > rows[0][1] * rows[1][0]
    for width in [2, 4, 8, 16]:
        n = width ** 2
        half = n // 2
        prob_error = sum(F(comb(n, k) * 3 ** k, 4 ** n) for k in range(half))
        prob_error += F(comb(n, half) * 3 ** half, 2 * 4 ** n)
        assert prob_error <= F(3, 4) ** half
    print("positive time-transfer counterexample, two independent time directions, exact majority tail passed")


def upstream_thresholds():
    path = Path(__file__).resolve().parent.parent / "filter35-measure" / "report.json"
    if not path.exists():
        print("optional earlier two-box report is absent")
        return
    report = json.loads(path.read_text(), parse_float=F)
    for label in ["4", "6"]:
        size = int(label)
        packed = report["boxes"][label]["all_sources"]
        raw = packed["transformed_response_six_se"]
        frobenius_upper = F(0)
        for row in range(2):
            a, v = raw[2 * row : 2 * row + 2]
            b = [v[i] + a[i]/20 for i in (0, 1)]
            frobenius_upper += max(map(abs, a)) ** 2 + max(map(abs, b)) ** 2
        value = packed["det_lower"] ** 2 / (size * frobenius_upper * packed["trace_D_upper"])
        print("whole-table sufficient remote mirror norm threshold", label, float(value))
        assert value > (F(16, 10**7) if size == 4 else F(10, 10**7))


def small_walk():
    for n in range(7):
        end = {}
        for moves in product([(1,0),(-1,0),(0,1),(0,-1)], repeat=n):
            pt = (sum(item[0] for item in moves), sum(item[1] for item in moves))
            end[pt] = end.get(pt, 0) + 1
        for pt, count in end.items():
            assert plane_paths(n, *pt) == count
    print("planar path formula checked against enumeration")


if __name__ == "__main__":
    transfer_moments()
    reflection_of_face()
    noisy_plane_counterexample()
    upstream_thresholds()
    small_walk()
    verify_maxwell()
