#!/usr/bin/env python3
"""Replay the four ETD29 checkers and retain their exact output bytes.

Uses only local scripts. This is not a Wilson sampler or formal proof checker.
Run from any directory with a Python environment containing NumPy and SciPy.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys
import time

import numpy
import scipy

if not __debug__:
    raise RuntimeError("Run without -O: assertions are essential to the checkers")

BASE = Path(__file__).resolve().parent
SCRIPTS = ("algebra_checks.py", "geometry_checks.py", "replica_checks.py", "operator_checks.py")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run_one(name):
    source_before = (BASE / name).read_bytes()
    started = time.monotonic()
    proc = subprocess.run([sys.executable, str(BASE / name)], cwd=BASE,
                          capture_output=True, check=False)
    duration = time.monotonic() - started
    stem = name.removesuffix(".py")
    (BASE / (stem + ".stdout.log")).write_bytes(proc.stdout)
    (BASE / (stem + ".stderr.log")).write_bytes(proc.stderr)
    entry = dict(script=name, script_sha256=digest(source_before),
                 source_unchanged=source_before == (BASE / name).read_bytes(),
                 exit_code=proc.returncode, duration_seconds=round(duration, 6),
                 stdout_sha256=digest(proc.stdout), stderr_sha256=digest(proc.stderr),
                 command=[sys.executable, name])
    try:
        data, end = json.JSONDecoder().raw_decode(proc.stdout.decode().lstrip())
        entry["diagnostic_summary"] = data
        entry["trailing_stdout"] = proc.stdout.decode().lstrip()[end:].strip()
        (BASE / (stem + ".results.json")).write_text(
            json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
        entry["json_output_parsed"] = True
    except (ValueError, UnicodeError) as exc:
        entry["json_output_parsed"] = False
        entry["parse_error"] = str(exc)
    entry["status"] = ("PASS" if proc.returncode == 0 and entry["source_unchanged"]
                       and entry["json_output_parsed"] else "FAIL")
    return entry


def main():
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run_one, SCRIPTS))
    record = dict(round="ETD29", context_date="2026-12-08", runner="root integrated replay",
                  environment=dict(python=sys.version, executable=sys.executable,
                                   numpy=numpy.__version__, scipy=scipy.__version__,
                                   platform=platform.platform()),
                  scope="Exact finite F2/Fraction checks and floating diagnostics; no production Wilson Gibbs, interval proof, Lean, or external-model review.",
                  checks=results,
                  status="PASS" if all(x["status"] == "PASS" for x in results) else "FAIL")
    (BASE / "REPLAY.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"status": record["status"],
                      "checks": [{k: x[k] for k in ("script", "status", "exit_code", "duration_seconds")}
                                 for x in results]}, indent=2))
    return 0 if record["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
