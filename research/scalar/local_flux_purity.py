"""Exact finite-group transfer checks and deterministic four-torus homology checks."""

from itertools import combinations, product
from math import exp, expm1, log, pi, tan

import numpy as np

from .cubic_pressure_response import walsh, z2_cube_data


def center_characters(endpoints):
    """Center exchange on the rooted quotient used in z2_cube_data."""
    sites = list(product(range(2), repeat=3))
    root_paths = {0: 0}
    queue = [0]
    tree = set()
    for vertex in queue:
        for axis in range(3):
            edge = 3 * vertex + axis
            start, end = endpoints[edge]
            assert start == vertex
            if end not in root_paths:
                tree.add(edge)
                root_paths[end] = root_paths[start] ^ (1 << edge)
                queue.append(end)
    chords = sorted(set(range(len(endpoints))) - tree)
    cuts = [sum(1 << (3 * v + i) for v in range(8) if sites[v][i]) for i in range(3)]
    classes = np.zeros(1 << len(chords), dtype=np.uint8)
    shifts = np.zeros(8, dtype=int)
    for i, edge in enumerate(chords):
        start, end = endpoints[edge]
        cycle = root_paths[start] ^ root_paths[end] ^ (1 << edge)
        charge = sum(((cycle & cut).bit_count() % 2) << a for a, cut in enumerate(cuts))
        size = 1 << i
        classes[size:2 * size] = classes[:size] ^ charge
        for z in range(8):
            shifts[z] |= ((z & charge).bit_count() % 2) << i
    assert np.array_equal(np.bincount(classes), np.full(8, len(classes) // 8))
    states = len(classes)
    configurations = np.zeros(states, dtype=np.uint32)
    for i, edge in enumerate(chords):
        size = 1 << i
        configurations[size:2 * size] = configurations[:size] ^ (1 << edge)
    indices = np.arange(states)
    weight_count = np.zeros((len(endpoints) + 1, states), dtype=np.uint8)
    byte_pop = np.array([v.bit_count() for v in range(256)], dtype=np.uint8)
    for vertex_flip in range(1 << 7):
        signs = vertex_flip << 1
        cut = sum(
            (1 << e) for e, (start, end) in enumerate(endpoints)
            if ((signs >> start) ^ (signs >> end)) & 1
        )
        differences = configurations ^ cut
        weight = byte_pop[(differences & 255)] + byte_pop[(differences >> 8) & 255] + byte_pop[differences >> 16]
        weight_count[weight, indices] += 1
    assert np.all(weight_count.sum(axis=0) == 1 << 7)
    return classes, shifts, weight_count


def finite_torus(beta, data, center):
    lengths, action, _ = data
    classes, shifts, weight_count = center
    states = len(lengths)
    character_matrix = np.array([[(-1) ** ((e & z).bit_count()) for e in range(8)] for z in range(8)])
    electric = np.tanh(beta) ** lengths
    magnetic = np.exp(-beta * action)
    magnetic_hat = walsh(magnetic) / states
    assert np.max(abs(magnetic_hat[classes != 0])) < 1e-11
    # Direct fixed-charge traces in the electric basis. M D M is isospectral to sqrt(D) M^2 sqrt(D).
    trace_one = np.bincount(classes, weights=electric * magnetic_hat[0])
    pair = magnetic_hat ** 2
    convolution = walsh(walsh(pair) * walsh(electric)) / states
    trace_two = np.bincount(classes, weights=electric * convolution)
    assert min(trace_one) > 0 and min(trace_two) > 0
    # Independent positive endpoint calculation with one temporal twist.
    # Positive rooted Haar sum, also for combined twists below the Fourier cancellation floor.
    position_kernel = (1 + np.tanh(beta)) ** 24 * (
        np.exp(-2 * beta * np.arange(25)) @ weight_count
    ) / (1 << 7)
    assert np.allclose(position_kernel, walsh(electric), rtol=2e-9, atol=2e-10)
    configs = np.arange(states)
    twisted_one = position_kernel[shifts] * magnetic.mean()
    def marked_twist(weight_at_zero):
        magnetic_cross = walsh(magnetic_hat * (walsh(weight_at_zero) / states))
        return np.array([
            np.dot(magnetic_cross, position_kernel * position_kernel[configs ^ shift]) / states
            for shift in shifts
        ])

    twisted_two = marked_twist(magnetic)
    assert min(twisted_one) > 0 and min(twisted_two) > 0
    assert np.allclose(twisted_one, character_matrix @ trace_one, rtol=5e-8, atol=1e-12)
    assert np.allclose(twisted_two, character_matrix @ trace_two, rtol=5e-8, atol=1e-12)
    assert np.all(trace_one[1:] <= trace_one[0]) and np.all(trace_two[1:] <= trace_two[0])
    u_all = trace_two.sum() / trace_one.sum() ** 2
    u_neutral = trace_two[0] / trace_one[0] ** 2
    # Mark the spatial plaquette average at one of two time slices.
    scalar = 1 - action / 24
    inserted = marked_twist(magnetic * scalar)
    label_probability = twisted_two / twisted_two.sum()
    neutral_mean = inserted.sum() / twisted_two.sum()
    response = (inserted - twisted_two * neutral_mean) / twisted_two.sum()
    replica = np.dot(response, response)
    delta = inserted[0] / twisted_two[0] - neutral_mean
    assert abs(response.sum()) < 1e-14 and label_probability[0] >= 1 / 8
    assert delta ** 2 <= (7 / 8) * replica / label_probability[0] ** 2 + 1e-16
    # A second evaluation by varying real local sources in the two independent replicas.
    step = 0.0002
    plus = marked_twist(magnetic * np.exp(step * scalar))
    minus = marked_twist(magnetic * np.exp(-step * scalar))
    symmetric_response = (plus / plus.sum() - minus / minus.sum()) / (2 * step)
    assert np.max(abs(symmetric_response - response)) < 1e-9
    return (u_all, u_neutral, trace_one[0] / trace_one.sum(), twisted_one[1] / twisted_one[0],
            delta, replica)


def toggle(items, value):
    if value in items:
        items.remove(value)
    else:
        items.add(value)


def wrapping_surface(shape, axis):
    """A minimal (time,axis) sheet plus deterministic elementary cube boundaries."""
    def shifted(x, i):
        y = list(x)
        y[i] = (y[i] + 1) % shape[i]
        return tuple(y)

    def pair(a, b):
        return min(a, b), max(a, b)

    timespace = pair(0, axis)
    sites = list(product(*(range(n) for n in shape)))
    surface = {(x, timespace) for x in sites if all(x[i] == 0 for i in range(4) if i not in timespace)}
    assert len(surface) == shape[0] * shape[axis]

    def check():
        boundary = set()
        image = set()
        for x, (a, b) in surface:
            for edge in ((x, a), (shifted(x, a), b), (shifted(x, b), a), (x, b)):
                toggle(boundary, edge)
            if (a, b) == timespace:
                toggle(image, (x[0], x[axis]))
        assert not boundary
        assert len(image) == shape[0] * shape[axis] <= len(surface)

    check()
    for j in (1, 5, 12, 19):
        x = sites[(j * j) % len(sites)]
        directions = [i for i in range(4) if i != j % 4]
        for a, b in combinations(directions, 2):
            free = next(i for i in directions if i not in (a, b))
            toggle(surface, (x, (a, b)))
            toggle(surface, (shifted(x, free), (a, b)))
        check()


def signed_lift():
    """A finite positive reversible double cover with a controllable flux splitting."""
    vertex_count = 12
    i, j = np.indices((vertex_count, vertex_count))
    base = np.exp(1.1 * np.cos(2 * pi * (i - j) / vertex_count))
    base /= base.sum(axis=1, keepdims=True)
    theta = np.linalg.eigvalsh(base)[-2]
    rows = []
    for defect in (0.1, 0.01, 0.001):
        leakage = np.full_like(base, defect / 10)
        leakage[1, 5] = leakage[5, 1] = defect
        even = base
        odd = base * (1 - 2 * leakage)
        # Laziness makes every eigenvalue of the full Markov kernel positive.
        even = (np.eye(vertex_count) + even) / 2
        odd = (np.eye(vertex_count) + odd) / 2
        eigens, vectors = np.linalg.eigh(odd)
        neutral_gap = (1 - theta) / 2
        assert neutral_gap < 2 * (2 - eigens[-1] - eigens[-2]) + 1e-12
        # Check the count bound for the whole spectrum using many block cutoffs.
        neutral = 1 - np.linalg.eigvalsh(even)
        charged = 1 - eigens
        for e in np.linspace(0.01, 0.40, 23):
            for d in (2.1 * e, 2.7 * e, 0.9):
                if d > 2 * e:
                    assert (d - 2 * e) * np.count_nonzero(charged <= e) <= d * np.count_nonzero(neutral < d) + 1e-12
        assert np.allclose(vectors.T @ vectors, np.eye(vertex_count), atol=1e-12)
        rows.append((defect, 1 - eigens[-1], 1 - eigens[-2], neutral_gap))
    return rows


def local_walsh_check():
    """A nonlinear gauge-invariant function on two squares sharing an edge."""
    # Each of two unshared edges carries a diagonal SU(2) matrix, all other lifts are 1.
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (2, 4), (4, 5), (5, 1)]
    first = sum(1 << bit for bit in (0, 1, 2, 3))
    second = sum(1 << bit for bit in (1, 4, 5, 6))
    values = []
    for configuration in range(1 << len(edges)):
        p = 0.4 * (-1) ** ((configuration & first).bit_count())
        q = 0.7 * (-1) ** ((configuration & second).bit_count())
        values.append(np.sin(p * q + p - q + 0.3))
    hat = walsh(values) / len(values)
    cycle_space = {0, first, second, first ^ second}
    for mask, coefficient in enumerate(hat):
        boundary = set()
        for bit, (start, end) in enumerate(edges):
            if mask & (1 << bit):
                toggle(boundary, start)
                toggle(boundary, end)
        assert (not boundary) == (mask in cycle_space)
        if boundary:
            assert abs(coefficient) < 1e-13
    assert sum(abs(hat)) <= 2 * max(abs(x) for x in values)


def main():
    local_walsh_check()
    for axis in (1, 2, 3):
        wrapping_surface((3, 4, 5, 3), axis)
    data = z2_cube_data()
    center = center_characters(data[2])
    print("4D Z2, 2^3 spatial sites, temporal traces at n=1,2")
    print("beta, full purity, neutral purity, neutral weight, twist ratio for axis 1, "
          "two-slice local periodic-minus-neutral plaquette, equal-label replica value")
    for beta in (0.25, 0.5, 1.2, 2.299188, 3.0):
        print(f"{beta:g}", *(f"{v:.12g}" for v in finite_torus(beta, data, center)))
    print("Double cover: defect, charged bottom, charged second block energy, neutral gap")
    for row in signed_lift():
        print(*(f"{x:.10g}" for x in row))
    print("Antipodal sphere: dimension of odd first space, odd/neutral energy")
    for rank in (4, 16, 128):
        print(rank, (rank - 1) / (2 * rank))
    beta = 0.002
    q = 80 * exp(1) * np.tanh(beta)
    print(f"4D SU2 analytic example: beta={beta:g}, q={q:.12g}, flux energy/L >= {-log(q):.10g}")
    side = 8
    source = 0.0005
    beta = 0.001
    marks = 2
    q = 80 * exp(1) * tan(beta + marks * source)
    d = 12 * side ** 4 * q ** (side * side) / (80 * (1 - q))
    shift = 2 * source ** (-marks) * exp(marks * source + d) * expm1(d)
    print(f"4D SU2 local two-plaquette bound on 8^4: D={d:.12g}, "
          f"shift<={shift:.12g}, replica<={4 * shift ** 2:.12g}")


if __name__ == "__main__":
    main()
