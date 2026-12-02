"""Rational lower bounds for one Wilson edge, using the 17 exterior chords."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, log10
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "math_tools"))
from tool import wilson_face_moments


def check_geometry(periods):
    def move(vertex, axis, step=1):
        return tuple((entry + (step if i == axis else 0)) % periods[i]
                     for i, entry in enumerate(vertex))

    origin = (0,) * 4
    right = move(origin, 0)
    centre = {(origin, 0), (origin, 1), (right, 1), (move(origin, 1), 0)}
    future = (move(right, 3), 1)
    paths = []
    for start, axis in centre:
        for normal in range(4):
            if normal == axis:
                continue
            for sign in (-1, 1):
                side = move(start, normal, sign)
                spoke = start if sign > 0 else side
                path = {(spoke, normal), (move(spoke, axis), normal), (side, axis)}
                if not path & centre:
                    paths.append(path)
    edges = set.union(*paths)
    vertices = {y for x, i in edges for y in (x, move(x, i))}
    rim = {edge for edge in edges if edge[1] < 2 and edge[0][2:] == (0, 0)}
    tree = {edge for edge in edges if edge[1] >= 2} | (rim - {min(rim)})
    reached = {origin}
    for _ in vertices:
        for x, i in tree:
            y = move(x, i)
            if x in reached or y in reached:
                reached.update((x, y))
    chords = edges - tree
    assert reached == vertices and len(tree) == len(vertices) - 1
    assert (len(paths), len(edges), len(vertices), len(chords)) == (20, 44, 28, 17)
    assert future in chords and all(sum(edge in path for path in paths) == 1
                                    for edge in chords)


def exp_upper(x):
    y = x / 64
    assert 0 < y < 1
    partial = sum(y**j / factorial(j) for j in range(9))
    tail = y**9 / factorial(9) / (1 - y / 10)
    return (partial + tail)**64


def certificate(beta, radius, threshold, *, spherical=False):
    plus = wilson_face_moments(beta, [5 * beta] * 4, 1)
    minus = wilson_face_moments(beta, [5 * beta, 3 * beta, 5 * beta, 5 * beta], 1)
    contrast = Q(plus["mean"][0]) - Q(minus["mean"][1])
    curvature = 3 * (beta + 2 * beta**2)
    if spherical:
        curvature = (3 * beta + 2 * beta**2) / (1 - radius**2 / 6)**2
    gap = contrast - Q(17, 5) * curvature * radius**2
    assert gap > 0
    h = 6 * beta
    scale = 10**8
    sqrt_lower = Q(isqrt(int(h * scale**2)), scale)
    density = Q(5, 4) * h * sqrt_lower / exp_upper(2 * h)
    ball = Q(7, 33) * radius**3 * (1 - radius**2 / 6)**2
    bound = (density * ball)**17 * gap**2 / 2
    assert bound > threshold
    print(f"beta={beta} r={radius} contrast lower={float(contrast):.10f} "
          f"averaged contrast lower={float(gap):.8f} "
          f"log10(lower)={log10(bound.numerator)-log10(bound.denominator):.6f}")


if __name__ == "__main__":
    for periods in product((4, 5), repeat=4):
        check_geometry(periods)
    certificate(Q("2.299188"), Q(1, 78), 2 * Q(1, 10**287))
    certificate(Q("2.510363"), Q(1, 88), 7 * Q(1, 10**308))
    certificate(Q("2.299188"), Q(1, 52), Q(1, 10**278), spherical=True)
    certificate(Q("2.510363"), Q(1, 58), 7 * Q(1, 10**299), spherical=True)
