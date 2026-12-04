"""Whole-chain intervals for the frozen site-centered Wilson shear experiment."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent


def analyze():
    spec = json.loads((HERE / "design.json").read_text())
    with np.load(HERE / "frames.npz", allow_pickle=False) as raw:
        data = raw["streams"]
        anchors = raw["anchors"][:, 15:]
    with np.load(HERE.parent / "prefix34-measure/frames.npz", allow_pickle=False) as old:
        np.testing.assert_allclose(anchors, old["fresh"][:, 0, 0, :3], rtol=0, atol=1e-13)
    assert data.shape == (2, 16, 16, 18)
    critical = student.isf(.05/36, spec["chains"]-1)
    result = {}
    for L, frames in zip(spec["sides"], data):
        w = frames.mean(1)[:, :15].reshape(-1, 5, 3)
        f = w[:, :-2] - 2*w[:, 1:-1] + w[:, 2:]
        rows = np.stack((f[:, :, 0],
                         .75*f[:, :, 0] - f[:, :, 1],
                         .75*f[:, :, 0] - f[:, :, 2]), axis=-1)
        center = rows.mean(0)
        se = rows.std(0, ddof=1)/np.sqrt(len(rows))
        low = center-critical*se-1e-9
        high = center+critical*se+1e-9
        result[str(L)] = {label:val.tolist() for label,val in
                          (("mean",center),("se",se),("low",low),("high",high),
                           ("cold",rows[::2].mean(0)),("hot",rows[1::2].mean(0)))}
        for i,t in enumerate(spec["times"]):
            print(L,t, "micro-units (low,high):", np.round(np.column_stack((low[i],high[i]))*1e6,3).tolist())
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    result = analyze()
    target = HERE / "report.json"
    if args.record:
        target.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    else:
        old = json.loads(target.read_text())
        for L,columns in result.items():
            for col, row in columns.items():
                np.testing.assert_allclose(row,old[L][col],atol=1e-13,rtol=1e-10)

