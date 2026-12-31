"""Local and finite checks of peak comparisons, no sampling claims."""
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
    results = re.findall(r"'Regulator291\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Regulator291\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 52
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("assertions are required")
    if set(sys.argv[1:]) - {'--lean'}:
        raise SystemExit("usage: check.py [--lean]")
    for script in ('first','coulomb_check','projection_check','recompute','angles','exterior','tariff','interactive','bridges'):
        print("testing", script, flush=True)
        subprocess.run([sys.executable, '-IB', str(Path(__file__).with_name(script + '.py'))],
                       check=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
    if '--lean' in sys.argv:
        lean()
