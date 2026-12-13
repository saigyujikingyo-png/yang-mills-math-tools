"""Replay both independent finite audits."""
from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    for name in ("verify.py", "sech.py"):
        subprocess.run([sys.executable,"-B",str(Path(__file__).with_name(name))],check=True)
