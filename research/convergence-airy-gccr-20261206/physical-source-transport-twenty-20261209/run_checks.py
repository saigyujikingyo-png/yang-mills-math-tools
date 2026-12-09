#!/usr/bin/env python3
"""Replay the four unchanged mathematical checkers in fresh directories.

This is evidence/provenance infrastructure, not another research event.
No imported package or program is downloaded by this runner.
"""
from __future__ import annotations

import concurrent.futures
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "replay"
PROGRAMS = (
    ("source_occupation", "checks.py", "checks.json"),
    ("signed_transport", "check_signed_transport.py", "CHECKS.json"),
    ("interface_compression", "checks.py", "CHECKS.json"),
    ("physical_time", "checks.py", "checks.json"),
)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def replay(item):
    name, filename, report_name = item
    original = ROOT / name / filename
    before = digest(original)
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="pst20-" + name + "-") as temp:
        tempdir = Path(temp)
        copied = tempdir / filename
        shutil.copyfile(original, copied)
        env = os.environ.copy()
        env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", PYTHONHASHSEED="0")
        command = [sys.executable, "-I", "-B", filename]
        proc = subprocess.run(command, cwd=tempdir, env=env,
                              capture_output=True, check=False)
        (OUT / (name + ".stdout")).write_bytes(proc.stdout)
        (OUT / (name + ".stderr")).write_bytes(proc.stderr)
        after = digest(original)
        copied_after = digest(copied)
        report_file = tempdir / report_name
        report = json.loads(report_file.read_text()) if report_file.exists() else {}
        if report_file.exists():
            shutil.copyfile(report_file, OUT / (name + ".report.json"))
        passed = (proc.returncode == 0 and report.get("status") == "PASS"
                  and before == after == copied_after)
        row = {
            "stream": name,
            "status": "PASS" if passed else "FAIL",
            "script": name + "/" + filename,
            "command": ["python", "-I", "-B", filename],
            "exit_code": proc.returncode,
            "script_sha256_before": before,
            "script_sha256_after": after,
            "fresh_copy_sha256_after": copied_after,
            "elapsed_seconds": round(time.monotonic() - started, 6),
            "stdout": "replay/" + name + ".stdout",
            "stdout_sha256": digest(OUT / (name + ".stdout")),
            "stderr": "replay/" + name + ".stderr",
            "stderr_sha256": digest(OUT / (name + ".stderr")),
            "stderr_bytes": len(proc.stderr),
            "report": "replay/" + name + ".report.json",
            "scope": "Exact finite checks and numerical diagnostics retain the authored scopes.",
        }
        if report_file.exists():
            row["report_sha256"] = digest(OUT / (name + ".report.json"))
        print(json.dumps({k: row[k] for k in
                          ("stream", "status", "exit_code", "elapsed_seconds",
                           "stderr_bytes")}), flush=True)
        return row


def main():
    OUT.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(replay, PROGRAMS))
    result = {
        "round": "PST20",
        "date": "2026-12-09",
        "status": "PASS" if all(r["status"] == "PASS" for r in rows) else "FAIL",
        "python": platform.python_version(),
        "packages": {p: importlib.metadata.version(p)
                     for p in ("numpy", "scipy", "sympy", "mpmath")},
        "environment": {
            "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1", "PYTHONHASHSEED": "0",
            "isolated_python": True, "assertions_disabled": False,
        },
        "programs": rows,
        "not_performed": [
            "Independent outside-model or human review",
            "Lean kernel verification",
            "Interval-certified target-lattice physical spectrum",
            "Interacting four-dimensional Wilson Gibbs sampling",
            "Replay of concurrent ETD36-LER or ETD37 programs",
        ],
        "event_credit": 0,
    }
    (ROOT / "REPLAY.json").write_text(json.dumps(result, indent=2) + "\n")
    if result["status"] != "PASS":
        raise SystemExit(1)
    print("PST20 fresh four-program replay PASS", flush=True)


if __name__ == "__main__":
    main()
