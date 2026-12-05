#!/usr/bin/env python3
"""Replay the two new finite-control suites without modifying their baselines."""
import json
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    expected = {
        "conditional_response": ("checks_passed", 509, 9),
        "ward_geometry": ("explicit_checks", 116, 3),
    }
    total = 0
    groups = 0
    for name, (count_key, count, group_count) in expected.items():
        script = root / name / "check.py"
        run = subprocess.run(
            [sys.executable, "-I", "-B", str(script)],
            cwd=script.parent,
            capture_output=True,
            text=True,
            timeout=60,
        )
        if run.stdout:
            print(run.stdout.strip())
        if run.returncode:
            if run.stderr:
                print(run.stderr, file=sys.stderr)
            raise SystemExit(f"{name}: replay failed with code {run.returncode}")
        data = json.loads(script.with_name("results.json").read_text())
        if data[count_key] != count or len(data["groups"]) != group_count:
            raise SystemExit(f"{name}: unexpected frozen scope")
        total += count
        groups += group_count
    print(f"PASS: {total} exact finite checks in {groups} groups; frozen outputs unchanged.")
    print("Scope: finite controls only; no Wilson sampling, Lean, or continuum certification.")


if __name__ == "__main__":
    main()
