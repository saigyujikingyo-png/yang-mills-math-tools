"""Cold checks for the finite computations. No assumption of a gap is tested here."""
from pathlib import Path
from subprocess import run
import sys
import json


def main():
    if not __debug__:
        raise RuntimeError("assertions are required")
    root = Path(__file__).resolve().parent
    assert json.loads((root/"readings.json").read_text(encoding="utf-8"))
    for name in ("support","rank","coefficients","detector","gap","angle","volume","radial"):
        run([sys.executable,"-B",str(root/(name+".py"))],cwd=root,check=True)
    print("physical-elimination89 cold checks passed")


if __name__ == "__main__":
    main()
