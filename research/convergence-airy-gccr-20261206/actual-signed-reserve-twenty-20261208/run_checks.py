#!/usr/bin/env python3
"""Replay the five authored diagnostics; this is not a proof verifier."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
SCRIPTS = (
    "row_occupation/checks.py",
    "coarea_tail/checks.py",
    "commutator_realization/checks.py",
    "relative_transport/checks.py",
    "relative_transport/gluing_checks.py",
)


def run(relative):
    script = ROOT / relative
    start = time.monotonic()
    proc = subprocess.run([sys.executable, str(script)], cwd=script.parent,
                          capture_output=True, text=True, timeout=300)
    target = ROOT / "replay" / (relative.replace("/", "__") + ".log")
    target.write_text(proc.stdout + ("\nSTDERR\n" + proc.stderr if proc.stderr else ""))
    return {"script": relative, "sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
            "exit_code": proc.returncode, "seconds": round(time.monotonic()-start, 3),
            "log": target.relative_to(ROOT).as_posix()}


if __name__ == "__main__":
    (ROOT / "replay").mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows = list(pool.map(run, SCRIPTS))
    passed = all(row["exit_code"] == 0 for row in rows)
    data = {"status": "PASS" if passed else "FAIL", "python": platform.python_version(),
            "runs": rows, "additional_etd_cycles": 0,
            "scope": "Exact finite algebra/incidence plus floating continuous diagnostics; not Lean, interval proof, reflection-positivity audit, or interacting Wilson sampling."}
    (ROOT / "REPLAY.json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data, indent=2), flush=True)
    sys.exit(0 if passed else 1)
