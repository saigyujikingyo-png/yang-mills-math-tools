#!/usr/bin/env python3
"""Replay independent finite controls and compare their recorded JSON outputs."""
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.metadata
import json
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REPO = HERE.parents[2]
EXPECTED_BASELINE = "b6d33daa2c06226b2fc0adddb1343af4bbd93a17"
INTEGRATION_BASELINE = "a90178f4f0c8e61969ac3c2705c93301f82f6607"
CASES = [
    ("cb01_checks.py", "CB01-CHECKS.json"),
    ("cb2_surgery_checks.py", "CB2-SURGERY-CHECKS.json"),
    ("mixed_center_peierls_checks.py", "MIXED-CENTER-PEIERLS-CHECKS.json"),
    ("rg_interface_checks.py", "RG-INTERFACE-CHECKS.json"),
]


def run_case(pair):
    script, expected = pair
    started = time.monotonic()
    result = subprocess.run([sys.executable, "-I", "-B", str(HERE/script)],
                            cwd=HERE, capture_output=True, text=True,
                            timeout=300, check=True)
    actual = json.loads(result.stdout)
    recorded = json.loads((HERE/expected).read_text())
    if actual != recorded:
        raise RuntimeError(f"Recorded output mismatch for {script}")
    return {"script": script, "recorded_output": expected,
            "exit_code": result.returncode, "semantic_match": True,
            "script_sha256": hashlib.sha256((HERE/script).read_bytes()).hexdigest(),
            "elapsed_seconds": round(time.monotonic()-started, 6),
            "stderr": result.stderr}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run_case, CASES))
    old_script = REPO/"scalar/paired_seam_check.py"
    old = subprocess.run([sys.executable, "-I", "-B", str(old_script)],
                         cwd=BASE, capture_output=True, text=True,
                         timeout=180, check=True)
    log_path = HERE/"PAIRED-SEAM-REPLAY.txt"
    log_path.write_text(old.stdout)
    concurrent_script = REPO/"scalar/cb3a_checks.py"
    concurrent = subprocess.run([sys.executable, "-I", "-B", str(concurrent_script)],
                                cwd=REPO, capture_output=True, text=True,
                                timeout=180, check=True)
    concurrent_log = HERE/"CONCURRENT-CB3A-REPLAY.txt"
    concurrent_log.write_text(concurrent.stdout)
    zstar, vstar = F(18**18, 19**19), F(19, 18**2)
    cases = []
    for beta in (F(1,1000), F(1,500), F(1,400), F(3,1000), F(49,10000), F(1,200)):
        bound = 32*vstar*(2*beta/zstar)**16
        with localcontext() as context:
            context.prec = 28
            context.rounding = ROUND_CEILING
            upper = str(Decimal(bound.numerator)/Decimal(bound.denominator))
        cases.append({"beta": str(beta), "activity_upper": str(2*beta),
                      "bias_upper_exact": str(bound), "bias_upper_decimal": upper,
                      "passes_stricter_target_1_over_40000": bound <= F(1,40000)})
    (HERE/"CONCURRENT-PLAQUETTE-GATES.json").write_text(json.dumps({
        "source": "../CB3A-WEIGHTED-TOPOLOGY.md, CB3A.4",
        "geometry": [8,4,4,4], "zstar": str(zstar), "vstar": str(vstar),
        "arithmetic": "exact Fraction; decimal displays rounded upward",
        "cases": cases}, indent=2)+"\n")
    report = {"date": "2026-12-06", "baseline_reviewed": EXPECTED_BASELINE,
              "final_integration_baseline": INTEGRATION_BASELINE,
              "purpose": "root replay of submitted exact finite controls",
              "python": sys.version.split()[0],
              "packages": {name: importlib.metadata.version(name)
                           for name in ("numpy", "sympy")},
              "new_checks": results,
              "upstream_paired_seam": {
                  "path": "../../../scalar/paired_seam_check.py",
                  "exit_code": old.returncode,
                  "script_sha256": hashlib.sha256(old_script.read_bytes()).hexdigest(),
                  "log": log_path.name, "stderr": old.stderr},
              "upstream_cb3a": {
                  "path": "../../../scalar/cb3a_checks.py",
                  "exit_code": concurrent.returncode,
                  "script_sha256": hashlib.sha256(concurrent_script.read_bytes()).hexdigest(),
                  "log": concurrent_log.name, "stderr": concurrent.stderr,
                  "exact_gates": "CONCURRENT-PLAQUETTE-GATES.json"},
              "scope": "No Wilson production Monte Carlo, no RG trajectory, no spatial ascent proof"}
    (HERE/"ROOT-REPLAY.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
