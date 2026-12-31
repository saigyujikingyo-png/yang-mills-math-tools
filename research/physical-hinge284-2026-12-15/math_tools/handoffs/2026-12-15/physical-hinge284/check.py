"""Finite Wilson four-direction and control checks, no production runs."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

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
    results = re.findall(r"'Hinge284\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Hinge284\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 51
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


if __name__ == "__main__":
    import runpy
    assert sys.flags.optimize == 0
    for stem in ('spoke', 'cut', 'fixed', 'batch', 'tilt'):
        print(stem, flush=True)
        runpy.run_path(str(Path(__file__).with_name('check_' + stem + '.py')), run_name='__main__')
    if '--lean' in sys.argv:
        lean()
