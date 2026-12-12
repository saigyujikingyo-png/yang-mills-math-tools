#!/usr/bin/env python3
"""Rebuild all reference outputs without modifying any files."""
from pathlib import Path
import subprocess
import sys

here=Path(__file__).resolve().parent
for name in ("verify","tubes","opt","tree"):
    report=subprocess.check_output([sys.executable,"-I","-B",str(here/(name+".py"))])
    if report!=(here/(name.upper()+".txt")).read_bytes():
        raise SystemExit(name+" differs")
    print(name,"matched")
print("4 reports matched exactly")
