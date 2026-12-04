"""Replay the signed cube-word and mode rows from the two published Wilson cohorts."""
from pathlib import Path
from hashlib import sha256
from math import ceil, sqrt
import json

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
BETA = 2.299188
C = np.array([1 / 256, -11 / 64, 1.0])
CUBE = np.array([-2.0, 0, 1, 0])


def gram(entries, size):
    i, j = np.triu_indices(size)
    matrix = np.empty((*entries.shape[:-1], size, size))
    matrix[..., i, j] = matrix[..., j, i] = entries
    return matrix


def band(frames, tests, weight):
    means = frames.mean(axis=1)
    n = len(means)
    critical = ceil(1e9 * t.isf(.05 / (2 * tests), n - 1)) / 1e9
    mean = float(means.mean())
    se = float(means.std(ddof=1) / sqrt(n))
    radius = critical * se + weight * 1e-9
    return dict(mean=mean, se=se, lo=float(np.nextafter(mean - radius, -np.inf)),
                hi=float(np.nextafter(mean + radius, np.inf)))


def cube_rows():
    base = HERE.parent / "local42"
    with np.load(base / "frames.npz", allow_pickle=False) as z:
        raw = z["frames"]
    with np.load(base / "point.npz", allow_pickle=False) as z:
        point = z["frames"]
    assert raw.shape == (24, 16, 54) and point.shape == (24, 16, 42)
    assert sha256(raw.tobytes()).hexdigest() == "2bd8389a95634615010cb8b6d99af083a04974cb2825928d6746781accd60c26"
    assert sha256(point.tobytes()).hexdigest() == "9337046cf33cb604f2a2f210225ecd6d6830fc1d3dbf17726bb09b661fe9f87a"
    assert np.max(np.abs(point[..., 22:] - raw[..., 12:32])) < 1e-13
    response = raw[..., :12].reshape(24, 16, 4, 3)
    row = response[..., 2, :] - 2 * response[..., 0, :]
    np.testing.assert_allclose(CUBE @ response, row, rtol=0, atol=1e-15)
    denom = gram(raw[..., 32:38], 3)
    c1 = abs(C).sum()
    tests = 8
    rows = dict(R1=band(row[..., 0], tests, 3),
                Rstar=band(row @ C, tests, 3 * c1),
                D1=band(denom[..., 0, 0], tests, 1),
                Dstar=band(C @ denom @ C, tests, c1**2))
    for tag, src, offset in (("plane", raw, 12), ("point", point, 0)):
        for k, name in enumerate(("W", "H")):
            start = offset + 10 * k
            a = gram(src[..., start:start + 10], 4)
            val = a[..., 2, 2] - 4 * a[..., 0, 2] + 4 * a[..., 0, 0]
            np.testing.assert_allclose(val, CUBE @ a @ CUBE, atol=2e-15, rtol=0)
            rows[tag + name] = band(val, tests, 9)
    shares = {}
    for tag, factor in (("plane", 1), ("point", 6)):
        w = rows[tag + "W"]["hi"]
        h = min(w, rows[tag + "H"]["hi"])
        assert h >= 0
        for suffix in ("1", "star"):
            rr = rows["R" + suffix]
            amp = max(0, rr["lo"], -rr["hi"]) / factor
            d = rows["D" + suffix]["hi"]
            assert min(d, w) > 0
            shares[tag + suffix] = max(0., float(np.nextafter(max(0, amp / sqrt(d) - sqrt(h))**2 / w, 0)))
    return dict(rows=rows, spatial_share=shares, chains=24, frames=384)


def mode_rows():
    base = HERE.parent / "measure43"
    cfg = json.loads((base / "long-design.json").read_text())
    all_rows = {}
    fingerprints = set()
    with np.load(base / "long-frames.npz", allow_pickle=False) as z:
        for side, period in cfg["geometries"]:
            key = f"L{side}_N{period}"
            data = z[key]
            count = side // 2 + 1
            assert data.shape == (16, 128 if period == 4 else 32, 5 * count + 4)
            for a, b in data[..., -2:].reshape(-1, 2):
                fp = (int(a), int(b))
                assert fp not in fingerprints
                fingerprints.add(fp)
            w = BETA**2 * data[..., :count]
            weights = np.array([(-1)**j * (1 if j in (0, count-1) else 2) for j in range(count)])
            diameter = w @ weights
            if side == 4:
                np.testing.assert_allclose(diameter, w[..., 0] - 2*w[..., 1] + w[..., -1], rtol=0, atol=1e-15)
            primitive = dict(Q1=(w[..., 1], 1), Q0_minus_Q1=(w[..., 0]-w[..., 1], 2),
                             diameter=(diameter, side))
            all_rows[key] = {name: band(value, 18, cost * BETA**2) for name, (value, cost) in primitive.items()}
    assert len(fingerprints) == 4608 and len(all_rows) == 6
    return dict(rows=all_rows, chains=96, frames=len(fingerprints))


if __name__ == "__main__":
    print(json.dumps(dict(cube=cube_rows(), modes=mode_rows()), indent=2))
