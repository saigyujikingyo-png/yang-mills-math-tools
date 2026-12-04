"""Evaluate the six frozen contrasts on each Wilson box using whole-chain errors."""
import argparse
from hashlib import sha256
from runpy import run_path
import json
from pathlib import Path
import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design.json").read_text())
PIN = "0cecdee6cfaca7a6164969b924beab3ff48414a763501365d3b3c1f26f7a4faf"


def coefficients():
    def diff(start, shift):
        c = np.zeros((5, 2))
        c[start:start+3, shift] = [1, -2, 1]
        return c
    a, b, c = (diff(j, 0) for j in range(3))
    q = 2 * (b - diff(1, 1))
    return {"A": a, "forward2": a - 2*(b + 1.5*q), "central2": a+c-2.5*b-3*q,
            "forward4": a-4*(b+q), "central4": a+c-4.25*b-4*q, "time4": a-4*b}


def report():
    archive = HERE / "frames.npz"
    digest = sha256(archive.read_bytes()).hexdigest()
    if digest != PIN:
        raise ValueError("Unexpected Wilson archive")
    q = float(t.isf(.05 / (2 * 24), 15))
    table = {}
    for side, period, width, beta in DESIGN["boxes"]:
        with np.load(archive, allow_pickle=False) as frames:
            values = frames[str(side)]
        assert values.shape == (16, 16, 2, 5, 2) and np.isfinite(values).all()
        chains = values.mean(axis=1)
        rows = {}
        for name, c in coefficients().items():
            readings = np.einsum("nsjk,jk->ns", chains, c)
            mean = readings[:, 0].mean()
            se, raw_se = readings.std(ddof=1, axis=0)/4
            allowance = 2e-9 * np.abs(c).sum()
            half = q*se+allowance
            rows[name] = dict(mean=mean,se=se,raw_se=raw_se,lo=mean-half,hi=mean+half,
                              raw_mean=readings[:,1].mean(),cold=readings[::2,0].mean(),
                              hot=readings[1::2,0].mean(),allowance=allowance)
        table[str(side)] = dict(period=period,width=width,beta=beta,rows=rows)
    return dict(archive_sha256=digest,critical=q,boxes=table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    prior = run_path(str(HERE.parent / "spatial-prediction" / "check.py"))
    print("Stage 265 combined upper divided by the per-chord allowance", prior["affinity_reference"]())
    data = report()
    dest = HERE / "report.json"
    if args.write:
        dest.write_text(json.dumps(data, indent=2)+"\n")
    else:
        saved = json.loads(dest.read_text())
        assert data["archive_sha256"] == saved["archive_sha256"]
        for side, box in data["boxes"].items():
            for name, row in box["rows"].items():
                for key, val in row.items():
                    np.testing.assert_allclose(val, saved["boxes"][side]["rows"][name][key], rtol=1e-11, atol=1e-15)
    for side, box in data["boxes"].items():
        print(side, "  ".join(f"{name} [{1e6*r['lo']:.3f},{1e6*r['hi']:.3f}]" for name,r in box["rows"].items()), "in 1e-6")

