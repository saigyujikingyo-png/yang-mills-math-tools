#!/usr/bin/env python3
"""Standalone targeted checks for ETD31B GA1. Stdout is one complete JSON."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
import math
from pathlib import Path
import random

import numpy as np


def partition_axis(N, r):
    n = N // 4
    assert 1 <= r <= n
    k, t = divmod(n, r)
    sizes = [r] * (k - 1) + [r + t]
    out, start = [], 0
    for j, size in enumerate(sizes):
        end = start + size
        lo, hi = 4 * start, 4 * end - 1
        if j == len(sizes) - 1:
            hi = N - 1
        out.append((lo, hi, tuple(4 * i for i in range(start, end))))
        start = end
    return out


def partition_checks():
    count = 0
    for N in range(4, 84):
        for r in range(1, N // 4 + 1):
            parts = partition_axis(N, r)
            assert [x for lo, hi, _ in parts for x in range(lo, hi + 1)] == list(range(N))
            assert len(parts) == (N // 4) // r
            for lo, hi, seeds in parts:
                assert r <= len(seeds) <= 2 * r - 1
                assert hi - lo + 1 <= 8 * r - 1
                assert all(lo <= x and x + 1 <= hi for x in seeds)
            count += 1
    rng = random.Random(20261208311)
    boxes = 0
    for _ in range(24):
        sides = [rng.randrange(4, 24) for _ in range(4)]
        rs = [rng.randrange(1, N // 4 + 1) for N in sides]
        axes = [partition_axis(N, r) for N, r in zip(sides, rs)]
        total = 0
        for box in product(*axes):
            lengths = [hi - lo + 1 for lo, hi, _ in box]
            total += math.prod(lengths)
            assert math.prod(len(x[2]) for x in box) >= math.prod(rs)
            assert math.prod(lengths) <= math.prod(8 * r - 1 for r in rs)
            assert sum(l - 1 for l in lengths) <= sum(8 * r - 2 for r in rs)
            # Every possible occupied anchor has room for both positive loops.
            for a in product(*(x[2] for x in box)):
                for direction in range(4):
                    assert a[direction] + 1 <= box[direction][1]
            boxes += 1
        assert total == math.prod(sides)
    return {"axis_partitions": count, "rectangular_tori": 24, "boxes": boxes}


def coverage_checks():
    rng = random.Random(20261208312)
    sizes = [36, 72, 108]
    bound = sum((F(35, 36) ** n for n in sizes), F(0))
    max_ratio = 0.0
    for _ in range(24):
        # Two exterior states: conditional independence, generally correlated
        # after mixing. The calculation deliberately does not factor the mixture.
        weights = [F(2, 5), F(3, 5)]
        actual_fail = F(0)
        for w in weights:
            covered = F(1)
            for n in sizes:
                probs = [F(rng.randrange(1, 4), 36) for _ in range(n)]
                empty = math.prod(1 - p for p in probs)
                assert empty <= F(35, 36) ** n
                covered *= 1 - empty
            actual_fail += w * (1 - covered)
        assert actual_fail <= bound
        max_ratio = max(max_ratio, float(actual_fail / bound))
    # Check the ceiling and actual block count in the balanced corollary.
    for N, delta in [(24, 0.2), (32, 0.1), (64, 0.01), (128, 1e-6)]:
        V = N ** 4
        r = math.ceil((36 * math.log(V / delta)) ** 0.25)
        assert N // 4 >= r
        B = ((N // 4) // r) ** 4
        assert B * math.exp(-(r ** 4) / 36) <= delta
    return {"exact_exterior_mixtures": 24, "balanced_probability_cases": 4,
            "max_failure_over_union_bound": max_ratio}


def rotation(q):
    q = np.asarray(q, dtype=float)
    q = q / np.linalg.norm(q)
    w, v = q[0], q[1:]
    x, y, z = v
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return (w * w - v @ v) * np.eye(3) + 2 * np.outer(v, v) + 2 * w * cross


def shift(x, j, step):
    y = list(x)
    y[j] += step
    return tuple(y)


def loop(a, i, j):
    return [a, shift(a, i, 1), shift(shift(a, i, 1), j, 1),
            shift(a, j, 1), a]


def edge_step(u, v, rotations):
    j = next(k for k in range(len(u)) if u[k] != v[k])
    if v[j] == u[j] + 1:
        return (u, j), rotations[u, j]
    assert v[j] == u[j] - 1
    return (v, j), rotations[v, j].T


def transport(path, rotations):
    R = np.eye(3)
    for u, v in zip(path, path[1:]):
        R = R @ edge_step(u, v, rotations)[1]
    return R


def canonical_path(v, a):
    path = [v]
    for j in range(len(v)):
        while path[-1][j] != a[j]:
            step = 1 if a[j] > path[-1][j] else -1
            path.append(shift(path[-1], j, step))
    return path


def energy_checks():
    rng = np.random.default_rng(20261208313)
    max_telescoping_error = 0.0
    max_certificate_ratio = 0.0
    max_gauge_energy_error = 0.0
    fields = 0
    cases = 0
    for shape in [(2, 2, 2, 2), (3, 2, 2, 2), (3, 3, 2, 2), (4, 3, 2, 2)]:
        vertices = list(product(*(range(n) for n in shape)))
        idx = {v: i for i, v in enumerate(vertices)}
        M, diameter = len(vertices), sum(n - 1 for n in shape)
        for _ in range(4):
            rotations = {(v, j): rotation(rng.normal(size=4))
                         for v in vertices for j in range(4) if v[j] + 1 < shape[j]}
            anchor = tuple(int(rng.integers(0, n - 1)) for n in shape)
            loops = [loop(anchor, 0, 1), loop(anchor, 2, 3)]
            H = sum(((np.eye(3) - transport(p, rotations)).T
                     @ (np.eye(3) - transport(p, rotations)) for p in loops), np.zeros((3, 3)))
            kappa = np.linalg.eigvalsh(H)[0]
            assert kappa > 0
            paths = {v: canonical_path(v, anchor) for v in vertices}
            uses = Counter()
            for p in paths.values():
                for u, v in zip(p, p[1:]):
                    uses[edge_step(u, v, rotations)[0]] += len(p) - 1
            congestion = max(uses.values())
            assert congestion <= M * diameter
            L = np.zeros((3 * M, 3 * M))
            for (u, j), R in rotations.items():
                v = shift(u, j, 1)
                iu, iv = slice(3 * idx[u], 3 * idx[u] + 3), slice(3 * idx[v], 3 * idx[v] + 3)
                L[iu, iu] += np.eye(3)
                L[iv, iv] += np.eye(3)
                L[iu, iv] -= R
                L[iv, iu] -= R.T
            vals, vecs = np.linalg.eigh(L)
            certificate = 1 / (2 * math.sqrt(M / kappa) + math.sqrt(congestion)) ** 2
            assert vals[0] >= certificate - 1e-11
            max_certificate_ratio = max(max_certificate_ratio, certificate / vals[0])
            for field in [vecs[:, 0].reshape(M, 3), rng.normal(size=(M, 3)),
                          rng.normal(size=(M, 3))]:
                f = {v: field[idx[v]] for v in vertices}
                residual = {(u, j): f[u] - R @ f[shift(u, j, 1)]
                            for (u, j), R in rotations.items()}
                E = sum(z @ z for z in residual.values())
                loop_E = 0.0
                for p in loops:
                    Rprefix, total = np.eye(3), np.zeros(3)
                    for u, v in zip(p, p[1:]):
                        key, R = edge_step(u, v, rotations)
                        total += Rprefix @ (f[u] - R @ f[v])
                        Rprefix = Rprefix @ R
                        loop_E += residual[key] @ residual[key]
                    err = np.linalg.norm(total - (f[anchor] - Rprefix @ f[anchor]))
                    max_telescoping_error = max(max_telescoping_error, err)
                    assert err < 1e-11
                assert kappa * (f[anchor] @ f[anchor]) <= 4 * loop_E + 1e-10
                path_mass = sum(np.linalg.norm(f[v] - transport(p, rotations) @ f[anchor]) ** 2
                                for v, p in paths.items())
                assert path_mass <= congestion * E + 1e-9
                assert np.sum(field ** 2) <= E / certificate + 1e-9
                fields += 1
            gauges = {v: rotation(rng.normal(size=4)) for v in vertices}
            transformed = {(u, j): gauges[u] @ R @ gauges[shift(u, j, 1)].T
                           for (u, j), R in rotations.items()}
            fnew = {v: gauges[v] @ f[v] for v in vertices}
            Enew = sum(np.linalg.norm(fnew[u] - R @ fnew[shift(u, j, 1)]) ** 2
                       for (u, j), R in transformed.items())
            max_gauge_energy_error = max(max_gauge_energy_error, abs(Enew - E))
            assert abs(Enew - E) < 1e-9
            cases += 1
    return {"connections": cases, "test_fields_including_minimizers": fields,
            "max_telescoping_error": max_telescoping_error,
            "max_gauge_energy_error": max_gauge_energy_error,
            "max_certificate_over_actual_smallest_eigenvalue": max_certificate_ratio}


def transverse_counterexample():
    shape = (4,) * 4
    vertices = list(product(*(range(n) for n in shape)))
    rotations = {}
    for x in vertices:
        rotations[x, 0] = rotations[x, 2] = np.eye(3)
        a, b = math.pi * x[0] / 2, math.pi * x[2] / 2
        rotations[x, 1] = rotation([math.cos(a), math.sin(a), 0, 0])
        rotations[x, 3] = rotation([math.cos(b), 0, math.sin(b), 0])
    f = np.array([1.0, 0, 0])
    per_direction = [sum(np.linalg.norm(f - rotations[x, j] @ f) ** 2 for x in vertices)
                     for j in range(4)]
    a = (0, 0, 0, 0)
    H = sum(((np.eye(3) - transport(p, rotations)).T
             @ (np.eye(3) - transport(p, rotations))
             for p in [loop(a, 0, 1), loop(a, 2, 3)]), np.zeros((3, 3)))
    kappa = np.linalg.eigvalsh(H)[0]
    assert abs(kappa - 4) < 1e-12
    assert per_direction[0] + per_direction[1] < 1e-25
    assert sum(per_direction) > 0
    return {"seed_anchor_strength": kappa, "seed_commutator_deficit": 2,
            "transverse_energy": per_direction[0] + per_direction[1],
            "full_energy": sum(per_direction),
            "meaning": "Actual original-link configuration; no claimed typical probability."}


if __name__ == "__main__":
    report = {"status": "PASS", "scope": "Targeted finite geometry and covariant-energy diagnostics; no interacting Wilson Gibbs sampling.",
              "partitions": partition_checks(), "conditional_coverage": coverage_checks(),
              "covariant_energy": energy_checks(), "transverse_scope_counterexample": transverse_counterexample()}
    output = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    Path(__file__).with_name("CHECKS.json").write_text(output)
    print(output, end="")
