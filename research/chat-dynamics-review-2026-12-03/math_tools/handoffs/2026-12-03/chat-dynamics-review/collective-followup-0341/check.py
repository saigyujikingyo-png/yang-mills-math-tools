#!/usr/bin/env python3
"""Run scoped finite checks in temporary directories and compare frozen JSON."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CASES = [
    ("one_arm", "sol_one_arm/check.py", "sol_one_arm/results.json", "python", "stdout"),
    ("fisher", "sol_fisher/check.py", "sol_fisher/results.json", "python", "results.json"),
    ("uv_buffer", "sol_uv_buffer/check.py", "sol_uv_buffer/results.json", "python", "stdout"),
    ("endpoint_alignment", "check_interface.py", "interface_results.json", "python", "stdout"),
    ("upstream_collective", "upstream_checks/collective-dynamics-0315/check.mjs",
     "upstream_checks/collective-dynamics-0315/CHECKS.json", "node", "stdout"),
    ("upstream_perimeter", "upstream_checks/dynamics-perimeter-bernstein-1204/check.mjs",
     "upstream_checks/dynamics-perimeter-bernstein-1204/CHECKS.json", "node", "stdout"),
    ("upstream_trunk", "upstream_checks/dynamics-perimeter-bernstein-1204/trunk-check.mjs",
     "upstream_checks/dynamics-perimeter-bernstein-1204/TRUNK-CHECKS.json", "node", "stdout"),
    ("upstream_column", "upstream_checks/column-dynamics-1204/check.mjs",
     "upstream_checks/column-dynamics-1204/CHECKS.json", "node", "stdout"),
]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    if sys.flags.optimize:
        raise RuntimeError("Python optimization must be disabled to preserve assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true",
                        help="Explicitly record the root interface and aggregate baselines.")
    args = parser.parse_args()
    node = shutil.which("node")
    if not node:
        raise RuntimeError("Node >=18 is required for the copied upstream checks.")
    records = []
    for name, script, baseline, language, destination in CASES:
        source = ROOT / script
        with tempfile.TemporaryDirectory(prefix="ym-collective-check-") as temporary:
            copied = Path(temporary) / source.name
            shutil.copyfile(source, copied)
            command = [sys.executable, "-I", "-B", str(copied)] if language == "python" else [node, str(copied)]
            run = subprocess.run(command, cwd=temporary, text=True, capture_output=True, timeout=60)
            if run.returncode:
                raise RuntimeError(name + " failed:\n" + run.stdout + "\n" + run.stderr)
            raw = run.stdout if destination == "stdout" else (Path(temporary) / destination).read_text()
            result = json.loads(raw)
        frozen = ROOT / baseline
        if args.record and name == "endpoint_alignment":
            frozen.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
        expected = json.loads(frozen.read_text())
        if result != expected:
            raise AssertionError(name + " differs from its frozen JSON baseline")
        if result.get("failures", 0) != 0:
            raise AssertionError(name + " reported failures")
        record = {"name": name, "script": script, "baseline": baseline,
                  "script_sha256": digest(source), "baseline_sha256": digest(frozen),
                  "baseline_match": True, "exit_code": 0}
        if "total" in result:
            record["finite_checks_reported"] = result["total"]
        records.append(record)
        print(name + ": matched", flush=True)
    report = {"scope": "Scoped finite algebra/model checks; no Wilson production, no Lean, no continuum proof.",
              "suites": len(records), "upstream_reported_checks": 29709,
              "new_one_arm_reported_checks": 2404, "records": records}
    receipt = ROOT / "root_replay.json"
    if args.record:
        receipt.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    elif report != json.loads(receipt.read_text()):
        raise AssertionError("Aggregate receipt differs; inspect changed inputs before recording.")
    print(json.dumps({"suites": len(records), "all_frozen_outputs_match": True,
                      "upstream_reported_checks": 29709, "new_wilson_sampling": False}))

if __name__ == "__main__":
    main()
