"""Exact Wilson staple checks and a finite double-column bridge certificate."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import cos, pi

from columns.certificate import exp_upper
from scalar.strong_layers import edges_of_face


ONE = (1, 0, 0, 0)


def multiply(a, b):
    w, x, y, z = a
    u, i, j, k = b
    return (w*u - x*i - y*j - z*k, w*i + x*u + y*k - z*j,
            w*j - x*k + y*u + z*i, w*k + x*j - y*i + z*u)


def conjugate(a):
    return (a[0], -a[1], -a[2], -a[3])


def plaquette(configuration, edges):
    bottom, left, right, top = (configuration.get(edge, ONE) for edge in edges)
    return multiply(multiply(bottom, right), multiply(conjugate(top), conjugate(left)))[0]


def check_background(length=6):
    endpoints = (((0, 0, 0), 0), ((0, 1, 0), 0))
    faces = [edges_of_face(site, axes, length)
             for site in product(range(length), repeat=3)
             for axes in combinations(range(3), 2)]
    common = [face for face in faces if all(e in face for e in endpoints)]
    assert len(common) == 1
    exclusive = [[face for face in faces if e in face and face not in common]
                 for e in endpoints]
    assert list(map(len, exclusive)) == [3, 3]
    half = Q(1, 2)
    roots = [ONE, (-half, half, half, half), (-half, -half, -half, -half)]
    assert multiply(roots[1], roots[1]) == roots[2]
    controls = {}
    for e, three_faces in zip(endpoints, exclusive):
        for face, value in zip(three_faces, roots):
            opposite, = (edge for edge in face if edge != e and edge[1] == e[1])
            assert opposite not in controls
            controls[opposite] = value
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    for x, y in product(basis, repeat=2):
        config = dict(controls)
        config[endpoints[0]], config[endpoints[1]] = x, y
        for three_faces in exclusive:
            assert sum(plaquette(config, face) for face in three_faces) == 0
        assert plaquette(config, common[0]) == sum(a*b for a, b in zip(x, y))
    return len(controls)


def check_packing(length):
    """Check that no Wilson face contains dynamic edges from two different pairs."""
    if length < 4 or length % 4:
        raise ValueError("The shifted rows close with period a multiple of four.")
    owner = {}
    for x, y, z in product(range(length), repeat=3):
        base = 2 * (z % 2)
        if y % 4 in (base, base + 1):
            owner[((x, y, z), 0)] = (x, y - y % 4 + base, z)
    pairs = set(owner.values())
    assert len(owner) == length**3 // 2 and len(pairs) == length**3 // 4
    faces_per_pair = {pair: 0 for pair in pairs}
    common_per_pair = {pair: 0 for pair in pairs}
    for site in product(range(length), repeat=3):
        for axes in combinations(range(3), 2):
            incident = [owner[e] for e in edges_of_face(site, axes, length) if e in owner]
            assert len(set(incident)) <= 1
            if incident:
                faces_per_pair[incident[0]] += 1
                common_per_pair[incident[0]] += int(len(incident) == 2)
    assert set(faces_per_pair.values()) == {7} and set(common_per_pair.values()) == {1}
    return len(pairs)


def check_even_chessboard(length):
    """An exact shared-edge reflection-positive Ising ring at a non-dyadic length."""
    weight = 3
    partition = (weight + 1)**length + (weight - 1)**length
    all_equal = 2 * weight**length
    for specified in range(length + 1):
        free = length - specified
        numerator = weight**specified * ((weight + 1)**free + (weight - 1)**free)
        assert numerator**length <= all_equal**specified * partition**free


def bridge_block(beta):
    """Smallest b>=2 certified by (exp(8*beta)-1) [4*beta/(4*beta+3)]^(b-2)<=1/2."""
    beta = Q(beta)
    if beta <= 0:
        raise ValueError("Use a positive Wilson coupling.")
    amplitude = exp_upper(8 * beta) - 1
    ratio = 4*beta / (4*beta + 3)
    low, high = -1, 1
    while amplitude * ratio**high > Q(1, 2):
        high *= 2
    while high - low > 1:
        mid = (low + high) // 2
        if amplitude * ratio**mid <= Q(1, 2):
            high = mid
        else:
            low = mid
    return high + 2


def main():
    assert check_background() == 6
    print("six distinct retained edges cancel both external fields exactly")
    for length in (4, 8, 12):
        print("L", length, "independent pairs", check_packing(length))
    for length in (6, 10, 12):
        check_even_chessboard(length)
    for beta in (Q(1), Q(13, 5), Q(8), Q(16)):
        print("beta", beta, "block with bridge coefficient at most 1/2", bridge_block(beta))
    for steps in (1, 4, 8, 32):
        cost = 1.5 * steps * (1 - cos(pi / steps))
        assert cost <= 3*pi**2/(4*steps)
        print("opposing unit fields, steps", steps, "action in the maximizing set", cost)


if __name__ == "__main__":
    main()
