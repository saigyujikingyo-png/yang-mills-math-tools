#!/usr/bin/env python3
"""Replay four frozen ETD40 authors' scripts without changing their bytes.

This is same-team reproducibility, not an independent mathematical certificate.
Only elapsed seconds are excluded from JSON comparison. Floating comparisons
are recorded at abs=1e-11, rel=1e-9, not upgraded to interval enclosures.
"""
import concurrent.futures
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
SPECS = [
    ("root_phase", "check_phase_obstruction.py", "phase-check-results.json"),
    ("boundary", "boundary_audit/checks.py", "boundary_audit/checks.json"),
    ("dressed", "dressed_vacuum/checks.py", "dressed_vacuum/CHECKS.json"),
    ("gaussian", "infrared_gaussian/checks.py", "infrared_gaussian/results.json"),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(a, b, path="root", ignored=None, differences=None):
    ignored = [] if ignored is None else ignored
    differences = [] if differences is None else differences
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            differences.append({"path": path, "reason": "keys differ"})
        for key in sorted(set(a) & set(b)):
            if key == "seconds":
                ignored.append(path + "." + key)
            else:
                compare(a[key], b[key], path + "." + key, ignored, differences)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            differences.append({"path": path, "reason": "length differs"})
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}[{i}]", ignored, differences)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-11):
            differences.append({"path": path, "author": a, "replay": b})
    elif a != b:
        differences.append({"path": path, "author": a, "replay": b})
    return ignored, differences


def run(spec):
    label, script_rel, result_rel = spec
    script = ROOT / script_rel
    expected = ROOT / result_rel
    target = ROOT / "frozen-replay" / label
    target.mkdir(parents=True, exist_ok=True)
    copied = target / script.name
    original_hash = sha(script)
    shutil.copyfile(script, copied)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", PYTHONHASHSEED="0")
    start = time.monotonic()
    with (target / "stdout.log").open("w") as out, (target / "stderr.log").open("w") as err:
        completed = subprocess.run([sys.executable, "-u", str(copied)],
                                   cwd=target, env=env, stdout=out, stderr=err,
                                   timeout=1200)
    result = target / expected.name
    ignored, differences = compare(json.loads(expected.read_text()),
                                   json.loads(result.read_text())) if result.exists() else ([], [{"reason": "missing result"}])
    unchanged = original_hash == sha(script) == sha(copied)
    item = {
        "label": label, "script": script_rel, "script_sha256": original_hash,
        "frozen_bytes_unchanged": unchanged,
        "command": [sys.executable, "-u", str(copied.relative_to(ROOT))],
        "environment_overrides": {k: env[k] for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "PYTHONHASHSEED")},
        "exit_code": completed.returncode, "elapsed_seconds": time.monotonic() - start,
        "author_result": result_rel,
        "author_result_sha256": sha(expected),
        "replay_result": str(result.relative_to(ROOT)),
        "replay_result_sha256": sha(result) if result.exists() else None,
        "stderr_bytes": (target / "stderr.log").stat().st_size,
        "result_bytes_identical": result.exists() and expected.read_bytes() == result.read_bytes(),
        "ignored_nondeterministic_json_paths": ignored,
        "comparison_differences": differences,
    }
    item["status"] = "PASS" if completed.returncode == 0 and unchanged and not differences else "FAIL"
    print(json.dumps({"label": label, "status": item["status"],
                      "exit_code": completed.returncode,
                      "seconds": round(item["elapsed_seconds"], 3)}, ensure_ascii=False), flush=True)
    return item


def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(run, SPECS))
    report = {
        "round": "ETD40-COHERENT-BOUNDARY-DRESSED-VACUUM",
        "python": platform.python_version(),
        "scope": "Same-team frozen fresh-directory replay; not an outside model, Lean, interval spectrum or four-dimensional Wilson Gibbs run.",
        "float_comparison": {"absolute_tolerance": 1e-11, "relative_tolerance": 1e-9},
        "records": records,
        "status": "PASS" if all(r["status"] == "PASS" for r in records) else "FAIL",
    }
    (ROOT / "REPLAY.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print("FOUR FROZEN REPLAYS: " + report["status"], flush=True)
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
