"""Replay frozen checkers from fresh directories without rewriting baselines.

The four result files must be byte-identical to their stored baselines.
No tolerance silently substitutes for that assertion. Logs and replay outputs
are retained separately. This verifies reproducibility, not analytic theorems.
"""
from __future__ import annotations

import concurrent.futures
import hashlib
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
CASES = [
    ("time_block", "check_time_block.py", "checks/time_block_checks.json",
     ["--output", "out"], "out/time_block_checks.json"),
    ("joint_cold", "joint_cold/checks.py", "joint_cold/checks.json",
     ["--output", "result.json"], "result.json"),
    ("nonabelian_ir", "nonabelian_ir/checks.py", "nonabelian_ir/checks.json",
     [], "checks.json"),
    ("temporal_trial", "temporal_trial/checks.py", "temporal_trial/results.json",
     [], "results.json"),
]


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def run_case(case: tuple) -> dict:
    name, source, baseline, arguments, result_name = case
    source_path = ROOT / source
    baseline_path = ROOT / baseline
    source_bytes = source_path.read_bytes()
    expected = baseline_path.read_bytes()
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="etd43_tcjs_" + name + "_") as tmp:
        copied = Path(tmp) / source_path.name
        copied.write_bytes(source_bytes)
        command = [sys.executable, "-B", copied.name, *arguments]
        result = subprocess.run(command, cwd=tmp, env=os.environ.copy(),
                                capture_output=True, check=False, timeout=1800)
        produced_path = Path(tmp) / result_name
        produced = produced_path.read_bytes() if produced_path.exists() else b""
    (ROOT / "replay_logs" / (name + ".stdout.log")).write_bytes(result.stdout)
    (ROOT / "replay_logs" / (name + ".stderr.log")).write_bytes(result.stderr)
    (ROOT / "replay_outputs" / (name + ".json")).write_bytes(produced)
    unchanged = (source_path.read_bytes() == source_bytes
                 and baseline_path.read_bytes() == expected)
    row = {
        "name": name,
        "source": source,
        "source_sha256": sha(source_bytes),
        "baseline": baseline,
        "baseline_sha256": sha(expected),
        "output_sha256": sha(produced),
        "command_in_fresh_directory": command,
        "exit_code": result.returncode,
        "stderr_bytes": len(result.stderr),
        "result_byte_identical": produced == expected,
        "source_and_baseline_unchanged": unchanged,
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }
    row["status"] = "PASS" if (
        result.returncode == 0 and result.stderr == b""
        and produced == expected and unchanged) else "FAIL"
    print(json.dumps({"case": name, "status": row["status"],
                      "exit": result.returncode,
                      "byte_identical": produced == expected}), flush=True)
    return row


def main() -> None:
    for directory in ("replay_logs", "replay_outputs"):
        (ROOT / directory).mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(run_case, CASES))
    record = {
        "date": "2026-12-09",
        "scope": "Four frozen original checker files executed in fresh temporary directories; "
                 "stored input/output files not rewritten. This is same-environment replay, "
                 "not independent theorem validation or interval certification.",
        "python": platform.python_version(),
        "numerical_thread_environment": {
            key: os.environ.get(key) for key in
            ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
        "cases": rows,
        "status": "PASS" if all(row["status"] == "PASS" for row in rows) else "FAIL",
        "external_model_runs": 0,
        "Lean_runs": 0,
        "target_4d_Gibbs_samples": 0,
        "target_4d_spectrum_certificates": 0,
        "new_ETD_events_from_replay": 0,
    }
    (ROOT / "REPLAY.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"status": record["status"], "programs": len(rows)}), flush=True)
    if record["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
