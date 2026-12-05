#!/usr/bin/env python3
"""Replay four frozen finite controls; this does not certify the analytic proof."""

from pathlib import Path
import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
KINDS = {
    "root": "exact rational scalar controls",
    "signed": "exact rational finite-label, quaternion and signed response controls",
    "blocks": "exact raw geometry, invariant blocks and finite exact controls",
    "orbit": "deterministic floating-point Ward, divergence and finite matrices",
}


def compare(a, b, *, approximate, path="root"):
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), path
        for k in a:
            compare(a[k], b[k], approximate=approximate, path=path + "." + k)
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, approximate=approximate, path=f"{path}[{i}]")
    elif isinstance(a, float) and approximate:
        assert isinstance(b, (int, float)) and math.isfinite(a) and math.isfinite(b), path
        assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-8), (path, a, b)
    else:
        assert type(a) is type(b) and a == b, (path, a, b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true",
                        help="record aggregate only after all frozen child comparisons pass")
    args = parser.parse_args()
    assert sys.flags.optimize == 0, "Assertions must remain enabled."
    suites = {}
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="wilson_labels_") as td:
        for name, kind in KINDS.items():
            work = Path(td) / name
            work.mkdir()
            shutil.copy2(ROOT / name / "check.py", work / "check.py")
            run = subprocess.run([sys.executable, "-I", "-B", str(work / "check.py")],
                                 cwd=work, env=env, capture_output=True, text=True,
                                 check=True, timeout=240)
            generated = work / "CHECKS.json"
            value = json.loads(generated.read_text() if generated.exists() else run.stdout)
            expected_bytes = (ROOT / name / "CHECKS.json").read_bytes()
            expected = json.loads(expected_bytes)
            compare(expected, value, approximate=name == "orbit", path=name)
            suites[name] = {
                "status": "pass",
                "kind": kind,
                "comparison": "float tolerances 1e-10 relative / 1e-8 absolute"
                              if name == "orbit" else "exact parsed frozen report",
                "frozen_report_sha256": hashlib.sha256(expected_bytes).hexdigest(),
                "script_sha256": hashlib.sha256((ROOT / name / "check.py").read_bytes()).hexdigest(),
            }
            if "passed" in value:
                suites[name]["finite_check_count"] = value["passed"]
    output = {
        "suites": suites,
        "root_plus_signed_exact_rational_checks": 9123,
        "new_wilson_production_chains": 0,
        "lean_executed": False,
        "analytic_theorems_formalized_by_this_runner": False,
        "weak_coupling_or_continuum_mass_gap_certified": False,
    }
    encoded = json.dumps(output, indent=2) + "\n"
    destination = ROOT / "CHECKS.json"
    if args.record:
        destination.write_text(encoded)
    else:
        compare(json.loads(destination.read_text()), output, approximate=False)
    print(encoded, end="")


if __name__ == "__main__":
    main()
