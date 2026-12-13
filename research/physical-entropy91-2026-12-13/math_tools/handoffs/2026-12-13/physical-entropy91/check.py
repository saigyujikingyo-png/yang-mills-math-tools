"""Deterministic finite checks for physical-entropy91. No LP solver is required."""
from pathlib import Path
from subprocess import run
import sys


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    d = Path(__file__).resolve().parent
    names = ("encode", "pack", "array91", "contact", "traffic", "verify_shapes",
             "scalar_relax", "ratio", "aliases", "tiles", "polar", "jump", "exact_entropy", "dense")
    for name in names:
        print("physical-entropy91", name, flush=True)
        run([sys.executable, "-B", name + ".py"], cwd=d, check=True)
    print(len(names), "finite checks passed")


if __name__ == "__main__":
    main()
