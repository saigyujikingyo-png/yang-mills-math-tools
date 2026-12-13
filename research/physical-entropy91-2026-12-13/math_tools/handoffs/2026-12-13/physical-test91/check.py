"""Combined arithmetic checks for the independent slit audit."""
from pathlib import Path
from subprocess import run
from hashlib import sha256
import sys

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    d=Path(__file__).resolve().parent
    for line in (d/"SELF.sha256").read_text().splitlines():
        digest,name=line.split(None,1)
        assert sha256((d/name).read_bytes()).hexdigest()==digest
    for code in ("verify.py","edge.py"):
        run([sys.executable,"-B",code],cwd=d,check=True)
