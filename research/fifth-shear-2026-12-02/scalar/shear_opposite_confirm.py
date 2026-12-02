"""Two frozen net-gain rows on new independent seeds in the same finite Wilson box."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .shear_opposite_slab import SOURCE, check_geometry


DESIGN = Path(__file__).with_name("shear_opposite_confirm_design.json")
RESULT = Path(__file__).with_name("shear_opposite_confirm_results.json")


def verify_loops():
    from .shear_crossed_midpoint import row
    from .shear_displaced_loop_row import compile_terms, termwise_bounds
    params = json.loads(DESIGN.read_text())
    expected = []
    for rulers in params["rulers_lambda_mu"]:
        entry = compile_terms(row(*(Fraction(k) for k in rulers)))
        entry.update(rulers=rulers, bounds=termwise_bounds(entry))
        expected.append(entry)
    encoded = json.dumps(expected,sort_keys=True,separators=(",",":")).encode()
    path = DESIGN.with_name("shear_opposite_confirm_loops.json.gz")
    assert gzip.decompress(path.read_bytes()) == encoded
    return [len(v["loop_terms"]) for v in expected]


def replay(workers):
    params = json.loads(DESIGN.read_text())
    with TemporaryDirectory() as temp:
        exe = Path(temp)/"spatial_temporal"
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", SOURCE, "-o", exe],check=True)
        def run(chain):
            args = [chain, *(params[k] for k in
                            ("frames","warmup","outer_stride","seed","inner_spatial","inner_temporal"))]
            result = subprocess.run([exe,*map(str,args)],stdout=subprocess.PIPE,check=True)
            data = np.frombuffer(result.stdout,dtype=np.float64).reshape(params["frames"],21)
            if not np.isfinite(data).all():
                raise ArithmeticError(f"chain {chain}: nonfinite observable")
            return {"chain":chain, "frame_sha256":sha256(result.stdout).hexdigest(),
                    "columns":data.mean(axis=0).tolist()}
        with ThreadPoolExecutor(workers) as pool:
            rows = list(pool.map(run,range(params["chains"])))
    return {"design_sha256":sha256(DESIGN.read_bytes()).hexdigest(),"records":rows}


def report(saved):
    params = json.loads(DESIGN.read_text())
    assert sha256(DESIGN.read_bytes()).hexdigest() == saved["design_sha256"]
    assert [row["chain"] for row in saved["records"]] == list(range(params["chains"]))
    v = np.array([row["columns"] for row in saved["records"]])
    # Six calibration W's; five raw z lags; the same five spatial z lags; five onsite lags.
    z0,z1,z4,z5,z6 = v[:,11:16].T
    same0,same1,same2,same5,same6 = v[:,16:21].T
    g = np.column_stack((2*(same5-z1),2*(same6-z0)))
    gram = np.array([[same0+same2-z4-z6,2*(same1-z5)],
                     [2*(same1-z5),2*(same0-z6)]]).transpose(2,0,1)
    critical = student.ppf(1-.05/2,len(v)-1)
    values = []
    for rulers in params["rulers_lambda_mu"]:
        theta = np.array([float(Fraction(k)) for k in rulers])
        scores = g@theta-.5*np.einsum("i,cij,j->c",theta,gram,theta)
        se = scores.std(ddof=1)/np.sqrt(len(v))
        values.append({"rulers":rulers, "mean":scores.mean(), "chain_se":se,
                       "simultaneous_lower":scores.mean()-critical*se,
                       "cold_mean":scores[::2].mean(),"hot_mean":scores[1::2].mean()})
    return {"chains":len(v),"frames":params["frames"],"degrees_of_freedom":len(v)-1,
            "t_critical":critical,"linear_means":g.mean(axis=0).tolist(),
            "gram_mean":gram.mean(axis=0).tolist(),"primary":values,
            "raw_minus_spatial_z_means":(v[:,6:11]-v[:,11:16]).mean(axis=0).tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--verify-loops", action="store_true")
    args = parser.parse_args()
    if args.run:
        check_geometry()
        saved = replay(args.workers)
        RESULT.write_text(json.dumps(saved,indent=2)+"\n")
    if args.verify_loops:
        print("verified signed Wilson rows",verify_loops())
    print(json.dumps(report(json.loads(RESULT.read_text())),indent=2))
