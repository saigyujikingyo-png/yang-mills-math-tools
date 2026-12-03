"""Replay the adjacent-layer projection bound on the frozen k2 holdout."""
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import numpy as np


DATA = (Path(__file__).resolve().parents[1] / "math_tools" / "handoffs" /
        "2026-12-03" / "k2-rectangle-mask")


def main():
    path = DATA / "keep.npz"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == "d54380957dc8e2a05f095ff92e9181054506f19d21d441bb49da785650133bd5"
    with np.load(path, allow_pickle=False) as z:
        data = z["frames"]
    assert data.shape == (80, 72, 22)
    rows = data.mean(axis=1)
    baseline = json.loads((DATA / "pair-results.json").read_text())["rows"]
    beta = Q(2299188, 10**6)
    r = 6 * beta
    c = 3 / ((4+r) * (3+2*r))
    factor = 2 * beta**2 * c / (3+2*r)
    assert factor > Q(19, 10000)
    result = {"keep_sha256": digest, "factor": str(factor), "factor_float": float(factor),
              "status": "retrospective cost proxies, no new response or confidence event"}

    def bilinear(start, x, y):
        a, b, d = rows[:, start:start+3].T
        return x[0]*y[0]*a + (x[0]*y[1]+x[1]*y[0])*b + x[1]*y[1]*d

    for name, vector in (("trained", [943, 81, 15, 2]), ("rectangle", [0, 1024, 0, 0])):
        w, b = np.array(vector, dtype=float).reshape(2, 2)/1024
        full = bilinear(4, w, w)
        diag = bilinear(19, w, w)
        penalty = bilinear(10, w, w)
        neighbour = 4*bilinear(7, w, b) + 2*bilinear(4, b, b)
        union = full + penalty - float(Q(91, 291))*(full-diag)
        old = union + neighbour
        assert abs(old.mean()-baseline[name]["cost_mean"]) < 1e-10
        projected = union - float(factor)*diag
        savings = old - projected
        result[name] = {"old_union": float(old.mean()), "diagonal": float(diag.mean()),
                        "old_neighbour_saving": float(-neighbour.mean()),
                        "new_upper_proxy": float(projected.mean()),
                        "additional_saving_proxy": float(savings.mean()),
                        "paired_chain_se_of_saving": float(savings.std(ddof=1)/np.sqrt(len(rows)))}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
