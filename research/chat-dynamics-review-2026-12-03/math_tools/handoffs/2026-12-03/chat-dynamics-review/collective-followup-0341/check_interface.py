#!/usr/bin/env python3
"""Exact conditional-domain and endpoint-gauge-scan controls; not Wilson data."""
from fractions import Fraction as F
from itertools import product
import json


def main():
    states = list(product((-1, 1), repeat=2))
    def kernel(x, y):
        a, g = x
        b, h = y
        extra = F(1, 2) if a == b == 1 else F(1, 4) if a == b == -1 else F(0)
        return 1 + F(a * b, 4) + g * h * extra
    transition = [[kernel(x, y) / 4 for y in states] for x in states]
    assert min(map(min, transition)) == F(3, 16)
    assert all(sum(row) == 1 for row in transition)
    assert all(transition[i][j] == transition[j][i] for i in range(4) for j in range(4))
    eigenvectors = [[F(1) for _ in states], [F(a) for a, g in states],
                    [F(g if a == 1 else 0) for a, g in states],
                    [F(g if a == -1 else 0) for a, g in states]]
    eigenvalues = [F(1), F(1, 4), F(1, 4), F(1, 8)]
    for u, lam in zip(eigenvectors, eigenvalues):
        assert all(sum(transition[i][j] * u[j] for j in range(4)) == lam * u[i]
                   for i in range(4))
    paths = list(product(range(4), repeat=3))
    prob = [F(1, 4) * transition[i][j] * transition[j][k] for i, j, k in paths]
    assert sum(prob) == 1
    f = [F(states[j][0]) for i, j, k in paths]
    def dot(u, v):
        return sum(p * x * y for p, x, y in zip(prob, u, v))
    def projector(key):
        cells = {}
        for n, ijk in enumerate(paths):
            cells.setdefault(key(ijk), []).append(n)
        weights = {k: sum(prob[n] for n in ns) for k, ns in cells.items()}
        def apply(u):
            ans = [F(0)] * len(paths)
            for k, ns in cells.items():
                value = sum(prob[n] * u[n] for n in ns) / weights[k]
                for n in ns:
                    ans[n] = value
            return ans
        return apply
    raw = projector(lambda z: (z[0], z[2]))
    physical = projector(lambda z: (states[z[0]][0], states[z[2]][0]))
    left_gauge = projector(lambda z: (states[z[0]][0], z[1], z[2]))
    right_gauge = projector(lambda z: (z[0], z[1], states[z[2]][0]))
    qraw, qphys = raw(f), physical(f)
    norm = dot(f, f)
    vraw = norm - dot(qraw, qraw)
    vphys = norm - dot(qphys, qphys)
    delta = [x - y for x, y in zip(qraw, qphys)]
    defect = dot(delta, delta)
    assert vphys - vraw == defect > 0
    assert left_gauge(f) == f == right_gauge(f)
    checks = {}
    for left_g, right_g in product((-1, 1), repeat=2):
        ix = next(n for n, (i, j, k) in enumerate(paths)
                  if states[i] == (1, left_g) and states[k] == (1, right_g))
        assert qphys[ix] == F(8, 17)
        assert qraw[ix] == (F(10, 19) if left_g == right_g else F(2, 5))
        checks[str((left_g, right_g))] = str(qraw[ix])
    qsingle = projector(lambda z: z[2])(f)
    qsingle_phys = projector(lambda z: states[z[2]][0])(f)
    assert qsingle == qsingle_phys
    u = list(f)
    scan = {}
    previous = F(0)
    for step in range(1, 33):
        parts = [raw(u), left_gauge(u), right_gauge(u)]
        u = [sum(values) / 3 for values in zip(*parts)]
        loss = norm - dot(f, u)
        assert previous <= loss <= vphys
        assert loss <= step * vraw / 3
        previous = loss
        if step in (1, 2, 4, 8, 16, 32):
            scan[str(step)] = {"loss_exact": str(loss), "loss_display": float(loss)}
    assert F(scan["1"]["loss_exact"]) == vraw / 3
    assert previous > vraw
    assert norm - dot(qraw, raw(qraw)) == vraw
    result = {"scope": "Exact four-state positive reversible gauge-symmetric model; no Wilson sampling.",
              "states": 4, "three_slice_paths": len(paths),
              "transition_eigenvalues": [str(x) for x in eigenvalues],
              "physical_bridge_variance": str(vphys), "raw_bridge_variance": str(vraw),
              "orientation_prediction_gram": str(defect),
              "plus_plus_physical_prediction": "8/17", "raw_predictions": checks,
              "single_endpoint_predictions_identical": True, "scan": scan,
              "endpoint_refresh_leaves_central_source_pointwise": True,
              "failures": 0}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
