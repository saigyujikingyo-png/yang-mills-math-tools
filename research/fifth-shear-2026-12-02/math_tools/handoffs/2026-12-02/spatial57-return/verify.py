"""Recompute the frozen numerical tables and exact Wilson/return controls."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT))
from scalar.shear_displaced_cert import exact_checks
from scalar.shear_displaced_loop_row import compile_row, termwise_bounds
from scalar.shear_displaced_scores import analyze
from scalar.shear_cross_fifth import analyze_cross, linear_row
from scalar.shear_odd_sheet_ceiling import ceiling


def compare(actual, expected):
    if isinstance(expected, float):
        assert math.isclose(actual, expected, rel_tol=2e-10, abs_tol=1e-120), (actual, expected)
    elif isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            compare(actual[key], expected[key])
    elif isinstance(expected, list):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            compare(a, b)
    else:
        assert actual == expected, (actual, expected)


def check_csv(calculated):
    def rows(path):
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream))
    new, archived = rows(calculated), rows(HERE / "pairs57.csv")
    assert len(new) == len(archived) == 57
    for x, y in zip(new, archived):
        assert x.keys() == y.keys()
        for column in x:
            if "_chain_se" in column or column.startswith(("linear","quadratic","score","C0_","C3_")):
                compare(float(x[column]),float(y[column]))
            else:
                assert x[column] == y[column]


def from_module(name):
    stream = subprocess.check_output([sys.executable,"-B","-m",f"scalar.{name}"],cwd=ROOT)
    return json.loads(stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-results",action="store_true",help="establish a new summary after verifying the source artifacts")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        table = Path(temp)/"pairs.csv"
        scores = analyze(HERE,table)
        check_csv(table)
    row = compile_row(HERE)
    archive = gzip.decompress((HERE/"even-odd-loops.json.gz").read_bytes())
    assert archive == json.dumps(row,sort_keys=True,separators=(",",":")).encode()
    fifth_row=linear_row()
    assert len(fifth_row["loop_terms"])==166
    fifth_archive=gzip.decompress((HERE/"cross5-linear-loops.json.gz").read_bytes())
    assert fifth_archive==json.dumps(fifth_row,sort_keys=True,separators=(",",":")).encode()
    ensembles = {}
    for name in ("midpoint","confirmation","target"):
        raw = json.loads((HERE/f"displaced-{name}.json").read_text())
        ensembles[name] = {"chains":len(raw["records"]),"frames":raw["frames"],
                           "maximum_archived_error":max(r["max_archived_error"] for r in raw["records"])}
    joint = ceiling(ROOT/"scalar/shear_cancel_odd_midpoint.json",.025)
    joint["held_ruler_lower"]=scores["full_odd_and_even"]["one_sided_working_lower"]
    joint["total_working_failure"]=.05
    assert joint["held_ruler_lower"]>9.4832e-8 and joint["combined_upper"]<3.4167e-7
    assert joint["fraction_upper"]<.01059
    for name in ("cross5-train","cross5-test"):
        raw=json.loads((HERE/f"{name}.json").read_text())
        ensembles[name]={"chains":len(raw["records"]),"frames":raw["frames"],
                         "maximum_archived_error":max(r["max_archived_error"] for r in raw["records"])}
    result = {"geometry":exact_checks(),"scores":scores,"replays":ensembles,"joint_working":joint,
              "crossed_fifth_score":analyze_cross(HERE),"crossed_fifth_linear_bounds":termwise_bounds(fifth_row),
              "loops":{"n_displaced_coefficients":len(row["pair_coefficients"]),
                       "n_loop_terms":len(row["loop_terms"]),"termwise":termwise_bounds(row)},
              "return_screen":from_module("shear_edge_moment_screen"),
              "return_precision":from_module("shear_edge_precision")}
    result = json.loads(json.dumps(result))
    path = HERE/"results.json"
    if args.write_results:
        path.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    else:
        compare(result,json.loads(path.read_text()))
    print("Verified 57 CSV rows, 5 archive prefixes, 2 exact Wilson rows and both return controls.")


if __name__ == "__main__":
    main()
