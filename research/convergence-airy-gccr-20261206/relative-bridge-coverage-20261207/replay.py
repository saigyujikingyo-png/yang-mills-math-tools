"""Replay the seven main finite checkers; print a record without changing originals.

Run: OPENBLAS_NUM_THREADS=1 python replay.py > REPLAY.json
Dependencies: Python 3, sympy, mpmath. No Monte Carlo or Lean invocation.
"""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import json
import os
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CASES = [
    ("collision/checks.py", "collision/CHECKS.json"),
    ("handles/check_noncentral.py", "handles/CHECKS.json"),
    ("transverse/checks.py", "transverse/CHECKS.json"),
    ("transverse/geometry_checks.py", "transverse/GEOMETRY-CHECKS.json"),
    ("memory/check_mm1.py", "memory/MM1-CHECKS.json"),
    ("memory/check_mm2.py", "memory/MM2-CHECKS.json"),
    ("memory/check_mm3.py", "memory/MM3-CHECKS.json"),
]


def replay(case):
    script, expected = case
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    process = subprocess.run(
        [sys.executable, str(ROOT / script)],
        cwd=ROOT,
        env=env,
        capture_output=True,
        check=True,
    )
    original = (ROOT / expected).read_bytes()
    actual_json, expected_json = json.loads(process.stdout), json.loads(original)
    if actual_json != expected_json:
        raise AssertionError(f"Replay mismatch: {script}")
    return {
        "script": script,
        "script_sha256": sha256((ROOT / script).read_bytes()).hexdigest(),
        "expected": expected,
        "expected_sha256": sha256(original).hexdigest(),
        "stdout_sha256": sha256(process.stdout).hexdigest(),
        "json_equal": True,
        "byte_equal": process.stdout == original,
        "stderr": process.stderr.decode(),
        "exit_code": process.returncode,
    }


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        records = list(pool.map(replay, CASES))
    import mpmath
    import sympy
    print(json.dumps({
        "base_commit": "46e71df7fa4911b84a6ff346eccd738662285e98",
        "date": "2026-12-07",
        "python": platform.python_version(),
        "sympy": sympy.__version__,
        "mpmath": mpmath.__version__,
        "checkers": records,
        "all_passed": True,
        "new_etd_count": 0,
        "scope": (
            "Exact rational and symbolic finite controls, analytic-tail arithmetic; "
            "numerical diagnostics remain separately labeled in author outputs. "
            "No physical Wilson occupation estimate, MC, Lean or external review."
        ),
    }, indent=2) + "\n", end="")
