"""Recompute the wall and timing claims without fitting or updating any Wilson chain."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys

here = Path(__file__).resolve().parent
root = here.parents[3]
src = here.parent / 'tilted-spectrum'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not __debug__:
        raise ValueError('Keep assertions enabled')
    ap = argparse.ArgumentParser()
    for k in ('lean', 'upstream', 'sample'):
        ap.add_argument('--' + k, action='store_true')
    ap.add_argument('--jobs', type=int, default=3)
    a = ap.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')

    def run(*args, cwd=here):
        return sp.check_output([sys.executable, '-B', *args], env=env, cwd=cwd)

    inputs = json.loads((here / 'inputs.json').read_text())
    assert len(inputs) == 70
    for f, h in inputs.items():
        assert digest(root / f) == h, f
    total = 0
    for d, stem, size in ((src, 'locked', 4), (src, 'gain-lock', 7),
                          (here.parent / 'casimir-plane', 'frozen', 6)):
        rows = (d / (stem + '.sha256')).read_text().splitlines()
        assert len(rows) == size
        for line in rows:
            h, name = line.split(maxsplit=1)
            assert digest(d / name) == h, name
        total += len(rows)
    checked = []
    for n in ('endpoints', 'gain_audit', 'wall', 'mirror', 'independent', 'time_filter', 'physical'):
        assert run(n + '.py') == (here / (n + '.json')).read_bytes(), n
        checked.append(n)
    lean = 0
    if a.lean:
        source = (here / 'WallIncrement.lean').read_text()
        names = re.findall(r'^theorem (\w+)', source, re.M)
        assert len(names) == len(set(names)) == 32
        source += '\n' + ''.join('#print axioms WallIncrement.' + n + '\n' for n in names)
        out = sp.run(['lean', '-DwarningAsError=true', '--stdin'], input=source, text=True,
                     capture_output=True, cwd=here, env=env)
        if out.returncode:
            raise ValueError(out.stdout + out.stderr)
        assert 'sorryAx' not in out.stdout and all('WallIncrement.' + n in out.stdout for n in names)
        lean = len(names)
    if a.upstream:
        run('check.py', '--full', *(['--lean'] if a.lean else []), cwd=src)
    if a.sample:
        assert a.jobs > 0
        run('readout.py', '--sample', str(a.jobs), cwd=src)
        run('gain.py', '--replay', str(a.jobs), cwd=src)
    print(json.dumps(dict(inputs=len(inputs), locked_rows=total, checked=checked, lean=lean,
                          upstream=a.upstream, seeded_replay=8 if a.sample else 0,
                          original_frames=7168, new_chains=0, physical_wilson=False)))


if __name__ == '__main__':
    main()
