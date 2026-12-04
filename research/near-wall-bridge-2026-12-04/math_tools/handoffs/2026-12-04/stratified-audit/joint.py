"""Intersect the signed response bands from two cohorts at each fixed Wilson volume."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


HERE = Path(__file__).resolve().parent
FILES = (HERE.parent / "stratified-measure/report.json", HERE.parent / "old-plane-strata/report.json")
NAMES = ("B", "M", "even", "two_low_B", "two_low_M", "near_low_B", "near_low_M", "near")


def constraints(side, two_wall, near_wall, wave=None):
    c = [F(x, 4096) for x in two_wall["c_numerators"]]
    assert c == ([F(13,4096), F(-842,4096), F(1)] if side == 4 else
                 [F(17,4096), F(-659,4096), F(1)])
    wave = c if wave is None else wave
    assert wave[2] == 1
    cols = ([F(1), F(0)], [F(0), F(1)], [-wave[0], -wave[1]],
            [c[0]-wave[0], c[1]-wave[1]])
    bands = []

    def add(form, col, target):
        row = [form.get(name, F(0))*x for name in NAMES for x in col]
        bands.append((row, F.from_float(target["lo"]), F.from_float(target["hi"])))

    measured = two_wall["statistics"]
    old = near_wall["rows"]
    even_odd = near_wall["two"]["rows"]
    primary = {"B": {"B": 1}, "M": {"M": 1}, "T": {"even": 1},
               "SM": {"even": 1, "M": F(3,5)}, "low_B": {"two_low_B": 1},
               "low_M": {"two_low_M": 1}, "high_B": {"B": 1,"two_low_B": -1},
               "high_M": {"M": 1,"two_low_M": -1}}
    for word, form in primary.items():
        for label, col in zip(("1", "2", "3", "p"), cols):
            add(form, col, measured[f"C_{word}_{label}"])

    for word in ("M", "B"):
        low = "near_low_" + word
        for flag, form in (("low", {low: 1}), ("high", {word: 1, low: -1})):
            for label, col in zip(("1", "2", "3", "c"), cols):
                add(form, col, old[f"{flag}_C{word}{label}"])
    sign = {"M": 1, "near_low_M": -2}
    for label, col in zip(("1", "2", "3", "c"), cols):
        add({"near": 1}, col, old["Cg"+label])
    add(sign, cols[-1], old["Csc"])
    for label, form in (("g", {"near": 1}), ("s", sign)):
        for i in (0, 1):
            delta = [y-x/20 for x,y in zip(cols[i], cols[i+1])]
            add(form, delta, old[f"C{label}{i+2}minus{i+1}"])
    for label, form in (("e", {"even": 1}), ("o", {"near": 1, "even": -1})):
        for time, col in zip(("1", "2", "3", "c"), cols):
            add(form, col, even_odd[f"C{label}{time}"])
    assert len(bands) == 65
    return c, bands


def solve(bands):
    matrix, rhs = [], []
    for row, lo, hi in bands:
        span = hi - lo
        a = [float(x/span) for x in row]
        matrix.extend((a+[1], [-x for x in a]+[1]))
        rhs.extend((float(hi/span), float(-lo/span)))
    n = 2*len(NAMES)
    solution = linprog([0]*n+[-1], A_ub=matrix, b_ub=rhs,
                       bounds=[(None, None)]*n + [(None,0.5)], method="highs")
    if not solution.success:
        raise ValueError(solution.message)
    return [F(round(x*10**15), 10**15) for x in solution.x[:n]]


def verify(c, bands, point):
    slack = []
    for row, lo, hi in bands:
        value = sum(a*b for a,b in zip(row,point))
        assert lo < value < hi
        slack.append(min(value-lo, hi-value)/(hi-lo))
    a,b,m,n = point[:4]
    assert a*n-b*m != 0
    for i in range(0,len(point),2):
        pair = point[i:i+2]
        third = -c[0]*pair[0]-c[1]*pair[1]
        assert sum(x*y for x,y in zip(c,pair+[third])) == 0
    return min(slack)


def run(write=False):
    reports = [json.loads(p.read_bytes())["boxes"] for p in FILES]
    digests = {f.parent.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in FILES}
    target = HERE / "joint.json"
    record = {"inputs_sha256": digests, "basis": NAMES, "volumes": {}} if write else json.loads(target.read_bytes())
    assert record["inputs_sha256"] == digests and list(record["basis"]) == list(NAMES)
    for side in (4, 6):
        c, bands = constraints(side, *(r[str(side)] for r in reports))
        box = {} if write else record["volumes"][str(side)]
        point = solve(bands) if write else list(map(F, box["first_two_columns"]))
        margin = verify(c,bands,point)
        if write:
            box.update(first_two_columns=list(map(str,point)), inner_fraction=str(margin))
            record["volumes"][str(side)] = box
        else:
            assert str(margin) == box["inner_fraction"]
        print(side, len(bands), "shared signed bands; exact rank 2; minimum fractional slack", float(margin))
    if write:
        target.write_text(json.dumps(record,indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    run(parser.parse_args().record)
