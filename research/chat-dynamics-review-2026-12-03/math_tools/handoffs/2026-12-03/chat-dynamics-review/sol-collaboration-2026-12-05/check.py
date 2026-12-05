#!/usr/bin/env python3
"""Cold-replay frozen controls without mutating committed expected outputs."""
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SUITES = [
    ("upstream_full", "upstream/full-gauge-cycles-1204/check.mjs", "upstream/full-gauge-cycles-1204/CHECKS.json", "stdout"),
    ("upstream_hardy", "upstream/full-gauge-cycles-1204/hardy-check.mjs", "upstream/full-gauge-cycles-1204/HARDY-CHECKS.json", "stdout"),
    ("gauge_hardy", "gauge_hardy/check_exact.py", "gauge_hardy/CHECKS.json", "file"),
    ("cycle_localization", "cycle_localization/check.py", "cycle_localization/CHECKS.json", "file"),
    ("swap_response", "swap_response/check.py", "swap_response/CHECKS.json", "stdout"),
    ("gaussian_pair", "root_controls.py", "ROOT-CHECKS.json", "stdout"),
    ("integration", "integration/check.py", "integration/CHECKS.json", "auto"),
]

def blob_sha(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()

def replay():
    sources = json.loads((ROOT / "SOURCES.json").read_text())
    checked_sources = []
    for item in sources["sources"]:
        local = ROOT / "upstream" / item["path"]
        if blob_sha(local.read_bytes()) != item["sha"]:
            raise AssertionError("upstream blob mismatch: " + item["path"])
        checked_sources.append(item["path"])
    rows = []
    with tempfile.TemporaryDirectory(prefix="ym-sol-1205-") as temporary:
        work = Path(temporary)
        for name, script, expected, mode in SUITES:
            folder = work / name
            folder.mkdir()
            src = ROOT / script
            dst = folder / script
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            command = ["node", str(dst)] if src.suffix == ".mjs" else [sys.executable, "-I", "-B", str(dst)]
            completed = subprocess.run(command, cwd=dst.parent, text=True, capture_output=True, timeout=60, check=True)
            if mode == "stdout":
                actual = json.loads(completed.stdout)
            elif mode == "file":
                actual = json.loads((dst.parent / "CHECKS.json").read_text())
            else:
                try:
                    actual = json.loads(completed.stdout)
                except json.JSONDecodeError:
                    actual = json.loads((dst.parent / "CHECKS.json").read_text())
            wanted = json.loads((ROOT / expected).read_text())
            if actual != wanted:
                raise AssertionError("frozen JSON mismatch: " + name)
            rows.append({"suite": name, "script": script, "expected": expected, "matched": True,
                         "expected_sha256": hashlib.sha256((ROOT / expected).read_bytes()).hexdigest()})
    return {"suites": rows, "suite_count": len(rows), "upstream_git_blobs_checked": len(checked_sources),
            "upstream_paths": checked_sources,
            "scope": "Finite exact controls and frozen upstream identity checks only. No Wilson sampling, complete Lean proof, or uniform physical mass certification."}

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true", help="Record aggregate metadata after frozen child comparisons pass.")
    args = parser.parse_args()
    result = replay()
    target = ROOT / "CHECKS.json"
    if args.record:
        target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    elif result != json.loads(target.read_text()):
        raise AssertionError("aggregate metadata mismatch")
    print(json.dumps(result, ensure_ascii=False, indent=2))
