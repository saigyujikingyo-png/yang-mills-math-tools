"""Replay scoped exact controls in a temporary directory; no field sampling."""

from pathlib import Path
import argparse
import json
import shutil
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Explicitly replace the committed results after reviewing an intentional check change.")
    args = parser.parse_args()
    packet = Path(__file__).resolve().parent
    scripts = [
        "band/exact_checks.py",
        "geometry/filter_budget_check.py",
        "literature/replica_fourth_moment_check.py",
        "buffered_face/exact_checks.py",
        "buffer_residual/review_checks.py",
        "mirror_width/frame_bridge_check.py",
        "literature_fullspace/gram_angle_check.py",
        "dyadic_bridge/check.py",
    ]
    results = []
    with tempfile.TemporaryDirectory(prefix="ym-chat-review-") as directory:
        staged = Path(directory) / "packet"
        shutil.copytree(packet, staged, ignore=shutil.ignore_patterns("__pycache__"))
        for relative in scripts:
            completed = subprocess.run(
                # Fixed local script list, argument vector, no shell. -E prevents
                # inherited PYTHONOPTIMIZE from silently stripping assertions.
                [sys.executable, "-E", "-B", str(staged / relative)],
                cwd=staged,
                text=True,
                capture_output=True,
                check=False,
            )
            if completed.returncode:
                raise RuntimeError(f"{relative} failed ({completed.returncode})\n{completed.stdout}\n{completed.stderr}")
            results.append({
                "script": relative,
                "status": "passed",
                "result": json.loads(completed.stdout),
            })
    payload = {
        "status": "passed",
        "scope": "Finite algebra/model and published endpoint checks only; no Wilson production replay or continuum certification.",
        "checks": results,
    }
    baseline_path = packet / "check-results.json"
    if args.record:
        baseline_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    else:
        baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
        if payload != baseline:
            raise RuntimeError("Results differ from check-results.json. Review the change before explicitly recording a new baseline.")
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
