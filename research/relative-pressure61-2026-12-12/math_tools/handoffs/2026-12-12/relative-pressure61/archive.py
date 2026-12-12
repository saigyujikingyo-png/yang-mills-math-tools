"""Check the untwisted SU(2) seam inputs from raw saved score arrays."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parents[3] / "frontier_2026"
PINS = {
    "midpoint-purity": "81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697",
    "purity-direct": "59d7f09d6af72bd7fea20fc1a47e1d82bbe34adaab39211eebfd5baa691ed716",
}


def read_scores(prefix, period):
    path = DATA / (prefix + "-ladders.zip")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PINS[prefix]
    rows = []
    with zipfile.ZipFile(path) as z:
        assert z.namelist() == [f"ladder-{i:02d}.txt.gz" for i in range(16)]
        for name in z.namelist():
            raw = gzip.decompress(z.read(name))
            parts = raw.splitlines()[0].split()[1:]
            meta = {key.decode(): value.decode() for key, value in zip(parts[::2], parts[1::2])}
            assert (int(meta["L"]), int(meta["T"]), meta["beta"]) == (4, period, "2.299188")
            assert int(meta["K"]) == 33 and meta["sewn"] == "1"
            a = np.loadtxt(io.BytesIO(raw), usecols=range(1, 34))
            assert a.shape == (1024, 33) and np.isfinite(a).all()
            rows.append(a / 32.0)
    return np.stack(rows)


def log_ratio(a):
    total = 0.0
    for j in range(32):
        pair = a[:, :, j:j+2].reshape(-1)
        def balance(d):
            return np.tanh((pair - d) * .5).mean()
        total += brentq(balance, pair.min() - 3, pair.max() + 3, xtol=1e-14)
    return total


def audit(prefix, period):
    a = read_scores(prefix, period)
    pooled = log_ratio(a)
    singles = np.array([log_ratio(x[None]) for x in a])
    minus = np.array([log_ratio(np.delete(a, k, axis=0)) for k in range(len(a))])
    se = np.sqrt(len(a) - 1) * minus.std(ddof=0)
    old = json.loads((DATA / (prefix + "-seam.json")).read_text())
    assert abs(pooled - old["log_estimate"]) < 1e-9
    assert max(abs(singles - old["per_ladder_logs"])) < 1e-9
    assert old["min_roundtrips_per_label"] == 0
    print("period", period, "rows", int(np.prod(a.shape[:2])), "log purity", pooled,
          "delete-one SE", se, "original SE", old["se_working"])
    return pooled, se


def main():
    small, es = audit("midpoint-purity", 8)
    long, el = audit("purity-direct", 24)
    c = -small + (23 / 24) * long
    print("fixed box C_24(8)", c, "separate delete-one errors in quadrature",
          np.hypot(es, 23 * el / 24))
    assert 0.3569 < c < 0.3571


if __name__ == "__main__":
    main()
