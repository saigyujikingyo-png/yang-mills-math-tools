#!/usr/bin/env python3
"""Reproduce the published reports without writing to the input directory."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

RUNS = ["decode","geometry","short","calibrate","sphere","rotate","weight","prefix","floor","ward","gauge","winding","trace64","motion64","day64","fields","shadow"]
ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group()
    sources.add_argument("--fields", type=Path, help="local folder holding the 16 public fields")
    sources.add_argument("--published", action="store_true", help="read 16 checked upstream inputs in memory")
    args = parser.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    count = 0
    for name in RUNS:
        extra = []
        if name in {"fields", "shadow"}:
            if args.fields:
                extra = ["--fields", str(args.fields.resolve())]
            elif args.published:
                extra = ["--published"]
            else:
                continue
        cmd = [sys.executable, "-I", "-B", str(ROOT / (name+".py")), *extra]
        output = subprocess.check_output(cmd, env=env)
        report = (ROOT / (name.upper()+".txt")).read_bytes()
        if report != output:
            for i, (line1, line2) in enumerate(zip(report.splitlines(), output.splitlines()), start=1):
                if line1 != line2:
                    raise SystemExit(f"{name} line {i} differs. Recorded {line1!r}, obtained {line2!r}")
            raise SystemExit(f"{name} differs in length or line endings.")
        print(name, "matched")
        count += 1
    print(count, "reports matched exactly")


if __name__ == "__main__":
    main()
