"""Compile the upper envelope for the measured first compact-window row into SU(2) loops."""

import argparse
import gzip
import json
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

from windows import DEFAULT_A, DEFAULT_C, F, parameters, raw_row

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from scalar.energy_range_wilson_loops import connector, loop_products, parse_reader
from scalar.ward_overlap_attack.indirect import glue, reader, reduced


def compile_envelope(period):
    spec = reader("shear")
    spec["periods"] = [4, 4, 4, period]
    _, periods, left, right = parse_reader(spec)
    _, _, quadratic, linear = parameters(DEFAULT_A, DEFAULT_C)
    times = raw_row({0: linear*DEFAULT_A, 1: -linear, 2: quadratic}, 1, 1, 0, 1)
    combined = defaultdict(F)
    for displacement in product(range(4), repeat=3):
        translated = [(tuple(x+y for x,y in zip(base, (*displacement, 0))), path, weight)
                      for base, path, weight in right]
        for time, coefficient in times.items():
            layer = defaultdict(F)
            for ob, a, wa in left:
                for pb, b, wb in translated:
                    route = connector(ob, pb, time, periods)
                    for word in glue(a, b, route):
                        layer[word] += wa*wb/2
            if displacement in ((0,0,0), (3,1,2)):
                independent = defaultdict(F)
                for word, weight in loop_products(left, translated, time, periods).items():
                    independent[reduced(word)] += weight
                assert {w:v for w,v in layer.items() if v} == {w:v for w,v in independent.items() if v}
            for word, weight in layer.items():
                combined[word] += coefficient*weight
    terms = [[list(w), str(v)] for w,v in sorted(combined.items()) if v]
    assert sum(F(v) for _,v in terms) == 0  # both shear factors vanish on the identity field
    return {"periods": periods, "observable": "sum over spatial displacement, normalized half-traces",
            "raw_W_coefficients": {str(k): str(v) for k,v in sorted(times.items())}, "terms": terms}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--period", type=int, choices=(12,24,48), default=12)
    parser.add_argument("--write", type=Path, help="write the full deterministic compressed JSON row")
    parser.add_argument("--compare", type=Path, help="compare to a previously archived row")
    args = parser.parse_args()
    result = compile_envelope(args.period)
    encoded = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    if args.compare and gzip.decompress(args.compare.read_bytes()) != encoded:
        parser.exit(1, "original loop row mismatch\n")
    if args.write:
        args.write.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"periods":result["periods"], "raw_W_coefficients":result["raw_W_coefficients"],
                      "nonzero_loops":len(result["terms"])}))
