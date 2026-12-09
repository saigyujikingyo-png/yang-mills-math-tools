#!/usr/bin/env python3
"""Replay frozen packet scripts in isolated temporary directories.

This verifies executable provenance, not the mathematical proofs. Each original
script keeps its exact/diagnostic scope. No incoming packet's checker is run.
"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
JOBS = {
    "root": ("root/check_root.py", "CHECK-RESULTS.json"),
    "source_dynamics": ("source_dynamics/checks.py", "checks.json"),
    "signed_neutral": ("signed_neutral/check.py", "CHECK-RESULT.json"),
    "spatial_compression": ("spatial_compression/checks.py", "CHECKS.json"),
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run_one(track):
    source, output_name = JOBS[track]
    original = ROOT / source
    before = digest(original)
    started = datetime.now(timezone.utc).isoformat()
    outdir = ROOT / "replay" / track
    outdir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="etd38-replay-") as temp:
        copied = Path(temp) / original.name
        shutil.copy2(original, copied)
        assert digest(copied) == before
        tick = time.monotonic()
        result = subprocess.run(
            [sys.executable, str(copied)], cwd=temp, env=env,
            text=True, capture_output=True, timeout=600,
        )
        elapsed = time.monotonic() - tick
        (outdir / "stdout.log").write_text(result.stdout)
        (outdir / "stderr.log").write_text(result.stderr)
        output = Path(temp) / output_name
        parsed = json.loads(output.read_text()) if output.exists() else None
        outputs = {}
        for artifact in sorted(Path(temp).iterdir()):
            if artifact.is_file() and artifact != copied:
                shutil.copy2(artifact, outdir / artifact.name)
                outputs[artifact.name] = digest(artifact)
        after = digest(original)
        copied_after = digest(copied)
    passed = (
        result.returncode == 0 and parsed is not None
        and (str(parsed.get("status", "")).upper().startswith("PASS")
             or parsed.get("all_checks_passed") is True)
        and before == after == copied_after and not result.stderr
    )
    record = {
        "track": track,
        "script": source,
        "started_utc": started,
        "elapsed_seconds": round(elapsed, 6),
        "command": ["python", "<isolated-temporary-directory>/" + original.name],
        "environment_overrides": {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        "exit_code": result.returncode,
        "stdout": f"replay/{track}/stdout.log",
        "stderr": f"replay/{track}/stderr.log",
        "stderr_empty": not result.stderr,
        "result": f"replay/{track}/{output_name}",
        "reported_status": parsed.get("status") if parsed else None,
        "reported_all_checks_passed": parsed.get("all_checks_passed") if parsed else None,
        "script_sha256_before": before,
        "script_sha256_after": after,
        "temporary_script_sha256_after": copied_after,
        "outputs_sha256": outputs,
        "passed": passed,
    }
    return record


def main():
    selected = sys.argv[1:] or list(JOBS)
    if any(name not in JOBS for name in selected):
        raise SystemExit("Unknown track")
    existing_path = ROOT / "REPLAY.json"
    existing = json.loads(existing_path.read_text()) if existing_path.exists() else {}
    records = {row["track"]: row for row in existing.get("runs", [])}
    with ThreadPoolExecutor(max_workers=len(selected)) as pool:
        for record in pool.map(run_one, selected):
            records[record["track"]] = record
            print(json.dumps({key: record[key] for key in
                              ["track", "passed", "exit_code", "elapsed_seconds", "stderr_empty"]}),
                  flush=True)
    report = {
        "round": "ETD38-PHYSICAL-COMPRESSION",
        "status": "PASS" if len(records) == len(JOBS) and all(r["passed"] for r in records.values()) else "PARTIAL",
        "updated_utc": datetime.now(timezone.utc).isoformat(),
        "runtime": {"python": sys.version, **{name: version(name) for name in
                    ["numpy", "scipy", "sympy", "mpmath"]}},
        "scope": "Frozen program provenance; exact algebra and integer geometry remain distinct from floating continuous diagnostics.",
        "outside_model_review": False,
        "lean": False,
        "interval_spectrum": False,
        "full_4d_wilson_gibbs": False,
        "runs": [records[name] for name in JOBS if name in records],
    }
    existing_path.write_text(json.dumps(report, indent=2) + "\n")
    if not all(records[name]["passed"] for name in selected):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
