#!/usr/bin/env python3
"""Fresh four-stream replay; preserve author outputs and timing snapshots."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
LOG = ROOT / "replay_logs"
LOG.mkdir(exist_ok=True)
STREAMS = ("source_moments", "phase_message", "band_source", "joint_block")

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def replay(name):
    script = ROOT / name / "checks.py"
    before = digest(script)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="sma20_" + name + "_") as folder:
        work = Path(folder)
        copied = work / "checks.py"
        shutil.copyfile(script, copied)
        env = dict(os.environ)
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["OMP_NUM_THREADS"] = "1"
        cp = subprocess.run([sys.executable, str(copied)], cwd=work,
                            env=env, text=True, capture_output=True, timeout=300)
        stdout = LOG / (name + ".stdout")
        stderr = LOG / (name + ".stderr")
        stdout.write_text(cp.stdout)
        stderr.write_text(cp.stderr)
        candidates = [work / "checks.json", work / "CHECKS.json"]
        result_file = next((p for p in candidates if p.exists()), None)
        data = json.loads(result_file.read_text()) if result_file else {}
        saved = LOG / (name + ".checks.json")
        if result_file:
            shutil.copyfile(result_file, saved)
        after = digest(script)
        passed = cp.returncode == 0 and data.get("status") == "PASS" and before == after
        return {
            "stream": name, "status": "PASS" if passed else "FAIL",
            "command": [sys.executable, "checks.py"],
            "working_copy": "byte-identical script in an isolated temporary directory",
            "exit_code": cp.returncode,
            "elapsed_seconds": round(time.monotonic() - start, 3),
            "script_sha256_before": before, "script_sha256_after": after,
            "stdout": str(stdout.relative_to(ROOT)),
            "stderr": str(stderr.relative_to(ROOT)),
            "stderr_bytes": stderr.stat().st_size,
            "result": str(saved.relative_to(ROOT)) if result_file else None,
            "result_sha256": digest(saved) if result_file else None,
            "author_outputs_preserved": True,
        }

results = []
with ThreadPoolExecutor(max_workers=4) as pool:
    for future in as_completed([pool.submit(replay, name) for name in STREAMS]):
        result = future.result()
        results.append(result)
        print(result["stream"], result["status"], "exit",
              result["exit_code"], "stderr_bytes", result["stderr_bytes"], flush=True)
results.sort(key=lambda r: r["stream"])
out = {
    "packet": "SMA20-SIGNED-MESSAGE-ADMISSION",
    "task_date": "2026-12-08",
    "python": sys.version, "platform": platform.platform(),
    "runs": results,
    "overall": "PASS" if all(r["status"] == "PASS" for r in results) else "FAIL",
    "scope": "Four fresh executions of frozen scripts. Exact finite arithmetic, original incidence and continuous numerical diagnostics are distinguished in the stream reports. No interval certification, Lean, external independent-model review or interacting Wilson Gibbs sampling.",
    "etd_count": 0,
}
(ROOT / "REPLAY.json").write_text(json.dumps(out, indent=2) + "\n")
print("OVERALL", out["overall"], flush=True)
sys.exit(0 if out["overall"] == "PASS" else 1)
