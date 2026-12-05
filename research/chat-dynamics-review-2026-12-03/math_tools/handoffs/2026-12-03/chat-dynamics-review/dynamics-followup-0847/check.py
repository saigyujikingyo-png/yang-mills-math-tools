#!/usr/bin/env python3
"""Run six isolated finite suites and compare their committed JSON results."""
import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def execute(args, cwd):
    completed = subprocess.run(args, cwd=cwd, text=True, capture_output=True, timeout=60)
    if completed.returncode:
        raise RuntimeError(f"{args[0]} {args[-1]} failed\n{completed.stdout}\n{completed.stderr}")
    return completed.stdout


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true", help="Write only the combined result baseline")
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled; -I -B is recommended")
    summaries = {}
    with tempfile.TemporaryDirectory(prefix="ym-dynamics-0847-") as temporary:
        temp = Path(temporary)
        for name in ("sol_lowband", "sol_bad_variance", "sol_latest"):
            destination = temp / name
            shutil.copytree(ROOT / name, destination)
            expected = json.loads((ROOT / name / "results.json").read_text())
            stdout = execute([sys.executable, "-I", "-B", str(destination / "check.py")], destination)
            if name == "sol_bad_variance":
                actual = json.loads((destination / "results.json").read_text())
            else:
                actual = json.loads(stdout)
            if actual != expected:
                raise AssertionError(f"{name}: committed result mismatch")
            if name == "sol_lowband":
                summaries[name] = {"matched": True, "exact_checks": actual["total_checks"]}
            elif name == "sol_bad_variance":
                summaries[name] = {"matched": True, "exact_checks": actual["checks"]}
            else:
                summaries[name] = {"matched": True, "bridge": actual["bridge_and_energy"],
                                   "scope": actual["scope"]}
        for folder in ("strong-field-collective-0423", "chord-signed-0849"):
            cap = ROOT / "upstream/capability" / folder
            actual = json.loads(execute(["node", str(cap / "check.mjs")], temp))
            expected = json.loads((cap / "CHECKS.json").read_text())
            if actual != expected:
                raise AssertionError(f"{folder} finite controls mismatch")
            summaries[folder] = {"matched": True, "exact_checks": actual["total"]}
        summaries["root_source_readback"] = json.loads(execute(
            [sys.executable, "-I", "-B", str(ROOT / "root_controls.py")], temp))
    result = {"status": "passed", "suites": summaries,
              "scope": "Finite exact controls and published numerical inputs; no new Wilson chains, no Lean, no full analysis formalization"}
    baseline = ROOT / "results.json"
    if args.record:
        baseline.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    elif json.loads(baseline.read_text()) != result:
        raise AssertionError("Combined committed result mismatch")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
