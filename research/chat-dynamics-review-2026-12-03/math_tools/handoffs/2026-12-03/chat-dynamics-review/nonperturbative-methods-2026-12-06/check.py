"""Replay this handoff from its directory; Python + scipy and Node are required.

The saved outputs distinguish exact finite controls from numerical quadrature.
Nothing in this runner starts Wilson sampling or formalizes the analysis.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    ("root/check.py", "python"),
    ("root/check_geometry.py", "python"),
    ("audit/check_second_reading.py", "python"),
    ("source_review/check.py", "python"),
    ("source_review/check-f381-sweep-leakage.py", "python"),
    ("inputs/latest/check.mjs", "node"),
    ("inputs/clock/check.mjs", "node"),
    ("inputs/clock/check-soft.mjs", "node"),
]


def main():
    manifest = json.loads((ROOT / "input_meta.json").read_text())
    for item in manifest:
        data = (ROOT / item["local"]).read_bytes()
        blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        assert blob == item["sha"], item["local"]
    records = json.loads((ROOT / "CHECK-RUNS.json").read_text())
    saved = {entry["script"]: entry for entry in records["runs"]}
    for script, runtime in SCRIPTS:
        path = ROOT / script
        command = [sys.executable, "-I", "-B", path.name] if runtime == "python" else ["node", path.name]
        process = subprocess.run(command, cwd=path.parent, capture_output=True, text=True, check=True)
        digest = hashlib.sha256(process.stdout.encode()).hexdigest()
        assert digest == saved[script]["stdout_sha256"], (script, "output differs")
        print("PASS", script)
    # Upstream scripts must preserve their archived expected records too.
    for item in manifest:
        data = (ROOT / item["local"]).read_bytes()
        blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        assert blob == item["sha"], item["local"]
    print(f"PASS {len(SCRIPTS)} suites and {len(manifest)} frozen Git blobs")


if __name__ == "__main__":
    main()
