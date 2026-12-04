"""Read paired raw lags from the original point-shear archive; combine within chains."""
import argparse
import hashlib
import json
from math import ceil, hypot
from pathlib import Path

import numpy as np
from scipy.stats import t as student


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "oblique-shear/frames.npz"
ARCHIVE_SHA = "71aec6f53a5b80032244680a1c02ef2b876e4321da9e19b789386695e4fc9e95"


def double_difference(time, distance):
    weights = np.zeros((5, 3))
    weights[time - 2:time + 1, distance] = 1, -2, 1
    return weights.reshape(-1)


def raw_lag(time, distance):
    row = np.zeros((5, 3))
    row[time - 2, distance] = 1
    return row.reshape(-1)


def observables():
    weights = {}
    for time in (2, 3, 4):
        same = double_difference(time, 0)
        weights[f"D_{time}"] = same
        if time < 4:
            later = double_difference(time + 1, 0)
            weights[f"N_{time}"] = same - later
        for z in (1, 2):
            shift = double_difference(time, z)
            allowance = 1 - 4*z*z/(3*(time*time + z*z))
            weights[f"corrected_{time}_{z}"] = 0.75 * allowance * same - shift
            if time < 4:
                theta = hypot(time, z) - time
                weights[f"lower_{time}_{z}"] = shift - allowance * later
                weights[f"upper_{time}_{z}"] = (1-theta)*same + theta*later - shift
    assert len(weights) == 19
    return weights


def variance_observables():
    weights = {}
    for time in (2, 3, 4):
        same = double_difference(time, 0)
        near = raw_lag(time, 0)
        weights[f"D_{time}"] = same
        weights[f"residual_{time}"] = same/16 - raw_lag(time + 2, 0)
        for z in (1, 2):
            weights[f"one_shift_{time}_{z}"] = 0.75*near - raw_lag(time, z)
    assert len(weights) == 12
    return weights


def evaluate():
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() == ARCHIVE_SHA
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        fields = archive["streams"]
    assert fields.shape == (2, 16, 16, 18)
    return {"archive_sha256": ARCHIVE_SHA, "envelope": family(fields, observables()),
            "one_shift": family(fields, variance_observables())}


def family(fields, weights):
    critical = ceil(student.isf(.05/(4*len(weights)), 15) * 1e6) / 1e6
    result = {"critical": critical, "boxes": {}}
    for side, values in zip((4, 6), fields):
        raw = values[:, :, :15].mean(axis=1)
        rows = {}
        for name, row in weights.items():
            chains = raw @ row
            center = chains.mean()
            se = chains.std(ddof=1) / len(chains)**.5
            pad = abs(row).sum()*1e-9 + 1e-13
            half = critical*se + pad
            rows[name] = dict(mean=float(center), se=float(se), pad=float(pad),
                              lo=float(center-half), hi=float(center+half))
        result["boxes"][str(side)] = rows
    return result


def check_record(result):
    saved = json.loads((HERE / "measure.json").read_text())
    assert result["archive_sha256"] == saved["archive_sha256"]
    for group in ("envelope", "one_shift"):
        assert result[group]["critical"] == saved[group]["critical"]
        for side, rows in result[group]["boxes"].items():
            assert rows.keys() == saved[group]["boxes"][side].keys()
            for name, fields in rows.items():
                expected = saved[group]["boxes"][side][name]
                for field, value in fields.items():
                    np.testing.assert_allclose(value, expected[field], atol=2e-16, rtol=1e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = evaluate()
    if args.record:
        (HERE / "measure.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        check_record(result)
    for group in ("envelope", "one_shift"):
        for side, rows in result[group]["boxes"].items():
            print(group, side, "critical", result[group]["critical"], "micro-units")
            for name, row in rows.items():
                print(f"  {name:16} {row['lo']*1e6:12.4f} {row['hi']*1e6:12.4f}")
