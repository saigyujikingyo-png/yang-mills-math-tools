"""Replay scoped exact controls in a temporary directory; no field sampling."""

from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile


def main():
    packet = Path(__file__).resolve().parent
    scripts = [
        "band/exact_checks.py",
        "geometry/filter_budget_check.py",
        "literature/replica_fourth_moment_check.py",
        "buffered_face/exact_checks.py",
        "buffer_residual/review_checks.py",
    ]
    results = []
    with tempfile.TemporaryDirectory(prefix="ym-chat-review-") as directory:
        staged = Path(directory) / "packet"
        shutil.copytree(packet, staged, ignore=shutil.ignore_patterns("__pycache__"))
        for relative in scripts:
            completed = subprocess.run(
                [sys.executable, "-B", str(staged / relative)],
                cwd=staged,
                text=True,
                capture_output=True,
                check=True,
            )
            results.append({
                "script": relative,
                "status": "passed",
                "result": json.loads(completed.stdout),
            })
    print(json.dumps({
        "status": "passed",
        "scope": "Finite algebra/model and published endpoint checks only; no Wilson production replay or continuum certification.",
        "checks": results,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
