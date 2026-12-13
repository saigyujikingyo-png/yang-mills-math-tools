"""Finite cross-checks for the 17/16 criterion, reports and centre sectors."""
import sys
from pathlib import Path
from subprocess import run


def main():
    if not __debug__:
        raise RuntimeError("assertions are required")
    root = Path(__file__).resolve().parent
    for name in ("arithmetic.py","restart.py","beta_map.py","band.py","centre.py","seven.py","dispersion.py",
                 "../physical-soft90/replay.py", "../physical-uniform90/curve.py",
                 "../physical-uniform90/sqrt_filter.py"):
        script = (root/name).resolve()
        print("physical-superlinear90",script.parent.name,script.name,flush=True)
        run([sys.executable,"-B",script.name],check=True,cwd=script.parent)
    print("finite checks passed")


if __name__ == "__main__":
    main()
