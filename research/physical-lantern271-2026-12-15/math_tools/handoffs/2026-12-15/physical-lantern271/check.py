"""Offline checks of the LNR finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Lantern271\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Lantern271\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 41
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def run():
    count = 0
    for d in range(1,7):
        for i,j in product(range(d+1),repeat=2):
            a,b = F(i,d),F(j,d)
            assert abs(a-b)<=a+b-2*a*b
            for k in range(1,8):
                assert 1-a**k<=k*(1-a)
                assert 1-a*b**k <= 1-a+k*(1-b)
                count += 1
    print("LPT11,18",count)
    for script in ["slant_check.py","slope_check.py"]:
        subprocess.run([sys.executable,"-IB",str(Path(__file__).with_name(script))],check=True)


if __name__=="__main__":
    assert sys.argv[1:] in ([],["--lean"])
    run()
    if "--lean" in sys.argv:
        lean()
    print("LNR LPT LNC finite checks OK")
