"""Verify the non-Abelian block action and its slack on whole periodic lattices."""

from itertools import combinations
from math import prod

import numpy as np
from scipy.special import ive

from scalar.column_pair import multiply


def product(left, right):
    parts = multiply(np.moveaxis(left, -1, 0), np.moveaxis(right, -1, 0))
    return np.stack(parts, axis=-1)


def straight_word(links, directions, strides):
    shape = links[0].shape
    result = np.zeros(shape)
    result[..., 0] = 1.
    location = [0] * len(links)
    axes = tuple(range(len(links)))
    for direction in directions:
        edge = np.roll(links[direction], tuple(-x for x in location), axis=axes)
        result = product(result, edge)
        location[direction] += strides[direction]
    return result


def squared_chord(first, second):
    return .5 * np.sum((first - second) ** 2, axis=-1)


def face(links, i, j, lengths, strides):
    bottom = [i] * lengths[i]
    left = [j] * lengths[j]
    first = straight_word(links, bottom + left, strides)
    second = straight_word(links, left + bottom, strides)
    return squared_chord(first, second)


def check_swaps(links, i, j, lengths, strides):
    ni, nj = lengths[i], lengths[j]
    path = [j] * nj + [i] * ni
    previous = straight_word(links, path, strides)
    initial = previous.copy()
    increments = []
    for _ in range(ni * nj):
        k = next(k for k in range(len(path)-1) if path[k:k+2] == [j, i])
        path[k:k+2] = [i, j]
        current = straight_word(links, path, strides)
        increments.append(current - previous)
        previous = current
    endpoint = squared_chord(initial, previous)
    slack = sum(squared_chord(a, b) for a, b in combinations(increments, 2))
    elementary = face(links, i, j, [1]*len(links), strides)
    tiled = sum(np.roll(elementary, (-s*strides[i], -t*strides[j]), axis=(i, j))
                for s in range(ni) for t in range(nj))
    np.testing.assert_allclose(endpoint + slack, ni * nj * tiled, atol=8e-12)
    tile_squares = sum(np.roll(elementary ** 2, (-s*strides[i], -t*strides[j]),
                               axis=(i, j)) for s in range(ni) for t in range(nj))
    assert np.all(slack + 1e-12 >= ni * nj * tile_squares / 8)
    return float(endpoint.sum()), float(slack.sum())


def haar_links(shape, seed):
    rng = np.random.default_rng(seed)
    links = rng.normal(size=(len(shape), *shape, 4))
    return links / np.linalg.norm(links, axis=-1, keepdims=True)


def check_block(links, lengths):
    dimensions = len(links)
    strides = [1] * dimensions
    total_fine = total_coarse = total_weighted_slack = 0.
    for i, j in combinations(range(dimensions), 2):
        factor = (lengths[i] * lengths[j]) ** 2
        bare = face(links, i, j, strides, strides).sum()
        endpoint, slack = check_swaps(links, i, j, lengths, strides)
        np.testing.assert_allclose((endpoint+slack)/factor, bare, atol=2e-10)
        total_fine += bare
        total_coarse += endpoint/factor
        total_weighted_slack += slack/factor
    print(f"block {lengths}, fine action {total_fine:.9f}, "
          f"weighted blocked action {total_coarse:.9f}, "
          f"squared differences {total_weighted_slack:.9f}")
    return total_coarse


def check_composition(links):
    strides = [1] * len(links)
    intermediate = [straight_word(links, [i, i], strides) for i in range(len(links))]
    for i, j in combinations(range(len(links)), 2):
        large = face(links, i, j, [4]*len(links), strides)
        # Rebuild the second block on actual length-two links and lattice step two.
        small = face(links, i, j, [2]*len(links), strides)
        direct = face(intermediate, i, j, [2]*len(links), [2]*len(links))
        np.testing.assert_allclose(direct, large, atol=2e-13)
        second_value, second_slack = check_swaps(intermediate, i, j,
                                                [2]*len(links), [2]*len(links))
        np.testing.assert_allclose(second_value+second_slack, 16*small.sum())


def check_sharpness():
    b, d = 2, 4
    for angle in (.1, .01, .001):
        links = np.zeros((d, 2, 2, 2, 2, 4))
        links[..., 0] = 1.
        for i in range(2):
            links[i, ..., 0] = np.cos(angle)
            links[i, ..., i+1] = np.sin(angle)
        fine = face(links, 0, 1, [1]*d, [1]*d).sum()
        blocked = face(links, 0, 1, [b]*d, [1]*d).sum() / prod([b]*d)
        ratio = (np.sin(b*angle)/np.sin(angle))**4/b**d
        np.testing.assert_allclose(blocked/fine, ratio, rtol=3e-10)
        print(f"weak coherent angle {angle:g}, blocked/fine {ratio:.9f}")


def check_free_time_kernel():
    """Character sums at finite B, with the analytic high-spin bound in the note."""
    levels = np.arange(1, 301)
    multiplicities = (levels+1.)**2
    heat_excess = np.dot(multiplicities, np.exp(-levels*(levels+2.)))
    assert heat_excess < .25
    last_error = np.inf
    for inertia in (16, 64, 256, 1024):
        eigenvalues = ive(levels+1, inertia)/ive(1, inertia)
        excess = np.dot(multiplicities, eigenvalues**(2*inertia))
        error = abs(excess-heat_excess)
        assert excess < .25 and error < last_error
        last_error = error
        print(f"time inertia {inertia}, tested character sum {excess:.8f}, "
              f"heat limit {heat_excess:.8f}")
    assert last_error < .001


if __name__ == "__main__":
    field = haar_links((4, 4, 4, 4), 47721)
    check_block(field, [2, 2, 2, 2])
    check_composition(field)
    check_block(haar_links((3, 3, 3, 4), 72191), [3, 3, 3, 1])
    check_block(haar_links((3, 3, 3), 81929), [3, 3, 3])
    check_sharpness()
    check_free_time_kernel()
