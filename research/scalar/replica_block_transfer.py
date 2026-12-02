"""Deterministic checks of curvature transport, Maxwell smearing, and local heat bath bounds."""

from collections import Counter
from itertools import pairwise, product
from math import cos, exp, pi, sin, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


def multiply(p, q):
    return np.concatenate((
        [p[0] * q[0] - np.dot(p[1:], q[1:])],
        p[0] * q[1:] + q[0] * p[1:] + np.cross(p[1:], q[1:]),
    ))


def inverse(p):
    return p * np.array([1, -1, -1, -1])


def displace(point, direction, step, length):
    result = list(point)
    result[direction] = (result[direction] + step) % length
    return tuple(result)


def transported_probe(links, center):
    length = links.shape[0]
    result = np.zeros(4)
    for space, weight in (((1, -1, 0), 1.2), ((-1, 0, 1), -0.4)):
        for time in (-1, 0, 1):
            z = center
            path = np.array([1., 0, 0, 0])
            for direction, distance in enumerate((*space, time)):
                for _ in range(abs(distance)):
                    step = 1 if distance > 0 else -1
                    following = displace(z, direction, step, length)
                    edge = links[z + (direction,)] if step > 0 else inverse(links[following + (direction,)])
                    path = multiply(path, edge)
                    z = following
            a, b = displace(z, 0, 1, length), displace(z, 1, 1, length)
            plaquette = multiply(multiply(links[z + (0,)], links[a + (1,)]),
                                 inverse(multiply(links[z + (1,)], links[b + (0,)])))
            plaquette[0] = 0.
            result += weight * multiply(multiply(path, plaquette), inverse(path))
    return result


def check_curvature():
    length = 5
    rng = np.random.default_rng(170299)
    links = rng.normal(size=(length,) * 4 + (4, 4))
    links /= np.linalg.norm(links, axis=-1, keepdims=True)
    gauges = rng.normal(size=(length,) * 4 + (4,))
    gauges /= np.linalg.norm(gauges, axis=-1, keepdims=True)
    transformed, reflected = np.empty_like(links), np.empty_like(links)
    for x in product(range(length), repeat=4):
        mirror = (*x[:3], (-x[3]) % length)
        for mu in range(4):
            y = displace(x, mu, 1, length)
            transformed[x + (mu,)] = multiply(multiply(gauges[x], links[x + (mu,)]), inverse(gauges[y]))
            reflected[x + (mu,)] = (links[mirror + (mu,)] if mu < 3
                                     else inverse(links[displace(mirror, 3, -1, length) + (3,)]))
    center = (0, 0, 0, 0)
    result = transported_probe(links, center)
    expected = multiply(multiply(gauges[center], result), inverse(gauges[center]))
    error = max(np.max(np.abs(transported_probe(transformed, center) - expected)),
                np.max(np.abs(transported_probe(reflected, center) - result)))
    assert error < 2e-13
    print(f"noncommuting curvature, gauge and time reflection  max error {error:.3g}")


def axis_path(point, direction, target):
    result = [point]
    sign = 1 if target > point[direction] else -1
    for value in range(point[direction]+sign, target+sign, sign):
        point = (*point[:direction], value, *point[direction+1:])
        result.append(point)
    return result


def boundary_to_corner(point, side):
    keep = next(i for i, value in enumerate(point) if value in (0, side))
    outer = -1 if point[keep] == 0 else side + 1
    path = axis_path(point, keep, outer)
    for i in (*[j for j in range(4) if j != keep], keep):
        path.extend(axis_path(path[-1], i, -1)[1:])
    for a, b in pairwise(path):
        assert any(v < 0 or v > side for v in (*a, *b))
    return path


def signed_edges(path):
    result = Counter()
    for a, b in pairwise(path):
        if a != b:
            direction = next(i for i in range(4) if a[i] != b[i])
            sign = b[direction] - a[direction]
            assert abs(sign) == 1
            result[(min(a, b), direction)] += sign
    return result


def check_fillings():
    rng = np.random.default_rng(2381)
    count = 0
    for side in (3, 5, 8):
        for _ in range(100):
            direction = int(rng.integers(4))
            base = rng.integers(0, side + 1, size=4)
            base[direction] = rng.integers(side)
            x = tuple(base)
            y = (*x[:direction], x[direction]+1, *x[direction+1:])
            if rng.integers(2):
                x, y = y, x
            first, second = [axis_path(v, 3, side) if all(0 < z < side for z in v) else [v] for v in (x, y)]
            close_y = boundary_to_corner(second[-1], side)
            close_x = list(reversed(boundary_to_corner(first[-1], side)))
            loop = [*reversed(first), *second, *close_y[1:], *close_x[1:]]
            assert loop[0] == loop[-1]
            surface = Counter()
            projected = loop
            for mu in range(4):
                for a, b in pairwise(projected):
                    if a == b:
                        continue
                    nu = next(i for i in range(4) if a[i] != b[i])
                    if nu == mu:
                        continue
                    sign = (b[nu]-a[nu]) * (1 if mu < nu else -1)
                    for level in range(-1, a[mu]):
                        lower = list(min(a, b))
                        lower[mu] = level
                        surface[(tuple(lower), min(mu, nu), max(mu, nu))] += sign
                projected = [(*v[:mu], -1, *v[mu+1:]) for v in projected]
            recovered = Counter()
            for (z, mu, nu), value in surface.items():
                z_mu = axis_path(z, mu, z[mu] + 1)[-1]
                z_nu = axis_path(z, nu, z[nu] + 1)[-1]
                recovered[(z, mu)] += value
                recovered[(z_mu, nu)] += value
                recovered[(z_nu, mu)] -= value
                recovered[(z, nu)] -= value
            assert recovered == signed_edges(loop)
            assert sum(v*v for v in surface.values()) <= (44*side)**2
            count += 1
    print(f"relative-tree integer fillings  {count} exact boundary checks")


def check_maxwell():
    lower = 4 * sin(.5)**2 * (sin(.5) / .5)**24 * exp(-3 * sqrt(6)) / (2 * sqrt(6) * (2 * pi)**3)
    signal = 1.5 * lower**2 / 65**5
    assert lower > 1.77e-7 and signal > 4.07e-23
    print(f"analytic lower bounds  u {lower:.12g}  kappa {signal:.12g}")
    for nodes in (48, 80):
        # Positive octant with reflection in each frequency, truncated at 20.
        x, weight = leggauss(nodes)
        x, weight = 10 * (x + 1), 10 * weight
        a, b, c = np.meshgrid(x, x, x, indexing="ij", sparse=True)
        radius = np.sqrt(a*a + b*b + c*c)
        sinc = np.sinc(x / (4 * pi))**8
        one_dim = weight * sinc
        cube_weight = one_dim[:, None, None] * one_dim[None, :, None] * one_dim[None, None, :]
        time_factor = np.exp(-radius) * (-np.expm1(-radius / 2) / (radius / 2))**8
        value = np.sum(cube_weight * 4*np.sin(a/2)**2 * (a*a+b*b)/(2*radius) * time_factor) / pi**3
        assert value > lower
        print(f"positive Maxwell quadrature, {nodes} nodes per axis  u {value:.12g}")


def check_windows():
    for length in (16, 32, 48, 64, 96):
        w = np.sin(np.arange(1, length + 1) * pi / (length + 1))
        offset = (w[1:] @ w[:-1]) / (w @ w)
        explicit = sum(1 - offset**sum(z != 0 for z in vector)
                       for vector in product((-1, 0, 1), repeat=4))
        formula = 81 - (1 + 2*cos(pi/(length+1)))**4
        assert abs(explicit - formula) < 1e-13
        print(f"four-dimensional window  L {length:2d}  error threshold {formula:.9f}")


def check_heat_bath():
    size = 12
    indices = np.arange(1 << size)
    spins = 2 * ((indices[:, None] >> np.arange(size)) & 1) - 1
    p = np.exp(.61 * np.sum(spins * np.roll(spins, 1, axis=1), axis=1))
    p /= p.sum()

    def project(f, i):
        flip = indices ^ (1 << i)
        return (p * f + p[flip] * f[flip]) / (p + p[flip])

    f, g = spins[:, 0], spins[:, size // 2]
    updated = g
    for parity in (0, 1, 1, 0):
        for i in range(parity, size, 2):
            updated = project(updated, i)
    difference = abs(np.sum(p * f * (g - updated)))
    assert difference < 1e-14 and np.max(np.abs(g-updated)) > .1
    rng = np.random.default_rng(21465)
    for trial in range(5):
        trial_vector = rng.normal(size=len(p)) if trial else g
        h = np.array([trial_vector-project(trial_vector, i) for i in range(size)])
        h_total = h.sum(axis=0)
        for length in (2, 3, 4, 5):
            w = np.sin(np.arange(1, length+1) * pi/(length+1))
            windows = sum(w[j] * np.roll(h, -j, axis=0) for j in range(length))
            local_sq = np.sum(windows**2 * p)/(w@w)
            defect = 2*(1-cos(pi/(length+1))) * np.sum(p * trial_vector * h_total)
            assert np.sum(p * h_total**2) >= local_sq-defect-1e-11
    print(f"enumerated periodic heat bath, light-cone error {difference:.3g}; all signed window tests passed")


if __name__ == "__main__":
    check_curvature()
    check_fillings()
    check_maxwell()
    check_windows()
    check_heat_bath()
