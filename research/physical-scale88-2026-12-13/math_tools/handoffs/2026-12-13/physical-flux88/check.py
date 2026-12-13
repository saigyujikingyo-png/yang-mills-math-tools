"""Run this directory's finite checks. These do not prove the Wilson heat input."""
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError("These checks require Python assertions.")
    root = Path(__file__).resolve().parent
    for module in ["constants","orbit","cooling","endpoint","tension"]:
        subprocess.run([sys.executable, "-B", str(root / (module + ".py"))], cwd=root, check=True)
    print(root.name, "finite checks passed")


if __name__ == "__main__":
    main()
