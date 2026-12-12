"""Replay the finite checks. No network or files created. Needs NumPy."""
import os
from pathlib import Path
import subprocess
import sys


def main():
    here = Path(__file__).resolve().parent
    if not __debug__:
        raise RuntimeError("assertions required")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    for stem in ("wickcheck", "bulkcheck"):
        subprocess.run([sys.executable, "-B", str(here / (stem+".py"))],
                       env=env, check=True)
    print("pressure68 finite checks passed")


if __name__ == "__main__":
    main()
