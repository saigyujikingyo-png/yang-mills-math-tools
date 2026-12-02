"""Chain-level errors for the 12^3 x 6 Wilson experiment; no independent-site errors."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

FOLDER = Path(__file__).with_name("mixed_paired_cover_probe_data")
DEPTHS = [1, 2, 4, 8]
COLUMNS = ["m1", "m2", "local2", "localcross", "wall2", "wallcross"]


def load():
    data = np.empty((8, 64, 4, len(COLUMNS)))
    for chain in range(8):
        with (FOLDER/f"chain{chain}.csv").open() as f:
            records = list(csv.DictReader(f))
        assert len(records) == 256
        for i, row in enumerate(records):
            draw, col = divmod(i, 4)
            assert [int(row[x]) for x in ("chain", "hot", "draw", "offset", "k")] == [
                chain, chain%2, draw, (draw+chain)%3, DEPTHS[col]]
            data[chain, draw, col] = [float(row[x]) for x in COLUMNS]
        for draw in [16, 48]:
            snapshot = np.fromfile(FOLDER/f"chain{chain}_draw{draw}.f32", dtype="<f4")
            assert snapshot.size == 6*12**3*4*4
            assert np.max(abs(np.linalg.norm(snapshot.reshape(-1, 4),axis=1)-1)) < 2e-7
    return data


def statistics(data):
    by_chain = data.mean(axis=1)
    # Common U-statistic for the unknown mean, using depth eight for all columns.
    centers = by_chain[:, -1, :2].mean(axis=1)
    nc = len(centers)
    mu2 = (centers.sum()**2-centers@centers)/(nc*(nc-1))
    rows = by_chain.mean(axis=0)
    result = {"mean": .6+centers.mean()}
    for name, i in [("local", 2), ("wall", 4)]:
        covariance = rows[:, i+1]-mu2
        variance = rows[:, i]-mu2
        for j, k in enumerate(DEPTHS):
            result[f"{name}_var{k}"] = variance[j]
            result[f"{name}_cov{k}"] = covariance[j]
        result[f"{name}_loss8"] = 1-variance[-1]/variance[0]
        result[f"{name}_ideal_loss"] = 1-covariance[-1]/variance[0]
        result[f"{name}_cov8_minus1"] = covariance[-1]-covariance[0]
    return result


def jackknife(data, statistic=statistics):
    observed = statistic(data)
    n = len(data)
    loo = [statistic(np.delete(data,j,axis=0)) for j in range(n)]
    out = {}
    for key, point in observed.items():
        group = [rep[key] for rep in loo]
        se = np.std(group,ddof=0)*np.sqrt(n-1)
        width = t.ppf(.975,n-1)*se
        out[key] = dict(estimate=point,se=se,low=point-width,high=point+width)
    return out


def halves(data):
    first = statistics(data[:, :32])
    second = statistics(data[:, 32:])
    return {k: second[k]-first[k] for k in first}


def main():
    data = load()
    groups = {"all": data, "A": data[:4], "B": data[4:], "cold": data[::2],
              "hot": data[1::2], "first": data[:, :32], "last": data[:, 32:]}
    results = {label: jackknife(part) for label, part in groups.items()}
    results["last_minus_first"] = jackknife(data,halves)
    (FOLDER/"results.json").write_text(json.dumps(results,indent=2)+"\n")
    for key, entries in results.items():
        print(key)
        fields = entries.keys() if key == "all" else (
            "mean","local_cov8","wall_cov8","local_loss8","wall_loss8")
        for name in fields:
            d = entries[name]
            print(f"  {name:18s} {d['estimate']:13.7g} +/- {d['se']:.5g}"
                  f"  [{d['low']:.6g}, {d['high']:.6g}]")


if __name__ == "__main__":
    main()
