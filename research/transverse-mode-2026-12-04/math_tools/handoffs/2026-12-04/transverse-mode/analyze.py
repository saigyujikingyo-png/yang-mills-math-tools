"""Reconstruct the two preregistered mode experiments at whole-chain level."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent


def measure(paired):
    name = "paired" if paired else "frames"
    design = json.loads((HERE / ("paired-design.json" if paired else "design.json")).read_text())
    with np.load(HERE / (name + ".npz"), allow_pickle=False) as archive:
        fields, anchors = archive["streams"], archive["anchors"]
    n = design["chains"]
    order = 2 if paired else 1
    count = 3 * 2 * (order + 1)
    assert fields.shape == (2, n, design["frames"], count + 3)
    assert np.isfinite(fields).all()
    with np.load(HERE.parent/"prefix34-measure/frames.npz", allow_pickle=False) as old:
        anchor_error = np.max(np.abs(old["fresh"][:,0,0,:3] - anchors[:,count:]))
    assert anchor_error < 1e-13
    total = 24 if paired else 18
    critical = student.isf(.05 / (2 * total), n - 1)
    result = {"critical": float(critical), "anchor_error": float(anchor_error), "boxes": {}}
    for side, stream in zip(design["sides"], fields):
        data = stream.mean(axis=1)[:,:count].reshape(n, 3, order + 1, 2)
        kernel = [1, -2, 1] if paired else [1, -1]
        modes = np.einsum("ntjm,j->ntm", data, kernel)
        rows = [modes[:,:,0], modes[:,:,1], modes[:,:,1] - modes[:,:,0]/4]
        if paired:
            rows.append(modes[:,:,1] - modes[:,:,0]/2)
        observed = np.stack(rows, axis=-1)
        mean = observed.mean(axis=0)
        se = observed.std(axis=0, ddof=1)/np.sqrt(n)
        low, high = mean - critical*se - 1e-9, mean + critical*se + 1e-9
        result["boxes"][str(side)] = dict(times=[1,2,side*side//4], mean=mean.tolist(), se=se.tolist(),
            low=low.tolist(), high=high.tolist(), cold=observed[::2].mean(0).tolist(),
            hot=observed[1::2].mean(0).tolist())
        print(name, side, "quarter rows", list(zip(low[:,2],high[:,2])))
        if paired: print("half rows", list(zip(low[:,3],high[:,3])))
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    current = {name:measure(paired) for name,paired in (("first",False),("paired",True))}
    path = HERE/"report.json"
    if args.record:
        path.write_text(json.dumps(current,indent=2,allow_nan=False)+"\n")
    else:
        previous=json.loads(path.read_text())
        for k in current:
            for s,row in current[k]["boxes"].items():
                for col,values in row.items():
                    np.testing.assert_allclose(values,previous[k]["boxes"][s][col],rtol=1e-10,atol=1e-13)
            assert abs(current[k]["critical"]-previous[k]["critical"]) < 1e-10

