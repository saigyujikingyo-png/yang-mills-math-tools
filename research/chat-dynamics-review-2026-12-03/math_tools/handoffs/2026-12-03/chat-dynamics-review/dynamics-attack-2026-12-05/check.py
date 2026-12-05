#!/usr/bin/env python3
"""Replay four frozen finite controls, never a Wilson production chain."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SUITES = (
    ("gauge_drift", "gauge_drift/check.py", "gauge_drift/CHECKS.json", "file"),
    ("innovation", "innovation/check.py", "innovation/CHECKS.json", "file"),
    ("signed_operator", "signed_operator/check.py", "signed_operator/CHECKS.json", "stdout"),
    ("root", "root_check.py", "ROOT-CHECKS.json", "stdout"),
)


def differences(actual, expected, path="root"):
    if type(actual) is not type(expected):
        return [f"{path}: types {type(actual).__name__} != {type(expected).__name__}"]
    if isinstance(actual, dict):
        result = []
        if actual.keys() != expected.keys():
            result.append(f"{path}: keys differ")
        for key in actual.keys() & expected.keys():
            result.extend(differences(actual[key], expected[key], f"{path}.{key}"))
        return result
    if isinstance(actual, list):
        if len(actual) != len(expected):
            return [f"{path}: list lengths differ"]
        result = []
        for i, (a, e) in enumerate(zip(actual, expected)):
            result.extend(differences(a, e, f"{path}[{i}]"))
        return result
    return [] if actual == expected else [f"{path}: {actual!r} != {expected!r}"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true",
                        help="Write aggregate only, after each child matches its frozen baseline.")
    args = parser.parse_args()
    reports = {}
    with tempfile.TemporaryDirectory(prefix="ym-dynamics-attack-") as tmp:
        for name, script, baseline, mode in SUITES:
            target = Path(tmp) / name / Path(script).name
            target.parent.mkdir(parents=True)
            shutil.copyfile(ROOT / script, target)
            proc = subprocess.run(
                [sys.executable, "-I", "-B", str(target)],
                cwd=target.parent, text=True, capture_output=True, timeout=180,
            )
            if proc.returncode:
                raise RuntimeError(f"{name} failed ({proc.returncode})\n"
                                   f"{proc.stdout}\n{proc.stderr}")
            raw = (target.parent / "CHECKS.json").read_text() if mode == "file" else proc.stdout
            actual = json.loads(raw)
            expected = json.loads((ROOT / baseline).read_text())
            errors = differences(actual, expected)
            if errors:
                raise RuntimeError(f"{name} frozen-result mismatch:\n" + "\n".join(errors[:30]))
            reports[name] = {
                "status": "matches_frozen_result",
                "script": script,
                "baseline": baseline,
            }
    aggregate = {
        "suite_count": len(SUITES),
        "suites": reports,
        "scope": "Finite exact controls plus separately labelled illustrative deterministic quadrature. "
                 "No Wilson production, Lean execution, continuum certificate or mass-gap proof.",
    }
    output = ROOT / "CHECKS.json"
    if args.record:
        output.write_text(json.dumps(aggregate, indent=2) + "\n")
    else:
        expected = json.loads(output.read_text())
        errors = differences(aggregate, expected)
        if errors:
            raise RuntimeError("Aggregate frozen-result mismatch:\n" + "\n".join(errors))
    print(json.dumps(aggregate, indent=2))


if __name__ == "__main__":
    main()
