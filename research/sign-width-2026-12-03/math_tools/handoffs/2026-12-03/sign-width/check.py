"""Offline audit of the original inputs, width budgets and signed free-field example."""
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
src = here.parent / 'spectral-cut'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not __debug__:
        raise ValueError('Keep assertions enabled')
    ap = argparse.ArgumentParser()
    ap.add_argument('--lean', action='store_true')
    ap.add_argument('--full', action='store_true')
    ap.add_argument('--upstream', action='store_true')
    args = ap.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')

    def run(*params, cwd=here):
        return sp.check_output([sys.executable, '-B', *params], env=env, cwd=cwd)

    inputs = json.loads((here / 'inputs.json').read_text())
    assert len(inputs) == 74
    for f, h in inputs.items():
        assert digest(root / f) == h, f
    checked = []
    assert digest(here / 'heat.json') == '98b0977a34854bdfd55934b17c0aae0e73595ace6c77568cceec5295dab6ae9b'
    if args.full:
        assert run('heat.py') == (here / 'heat.json').read_bytes()
    for name in ('cut', 'jump', 'angular', 'scale', 'late', 'free'):
        assert run(name + '.py') == (here / (name + '.json')).read_bytes(), name
        checked.append(name)
    lean = 0
    if args.lean:
        source = (here / 'SignWidth.lean').read_text()
        names = re.findall(r'^theorem (\w+)', source, re.M)
        assert len(names) == len(set(names)) == 36
        source += '\n' + ''.join('#print axioms SignWidth.' + n + '\n' for n in names)
        out = sp.run(['lean', '-DwarningAsError=true', '--stdin'], input=source, text=True,
                     capture_output=True, cwd=here, env=env)
        if out.returncode:
            raise ValueError(out.stdout + out.stderr)
        assert 'sorryAx' not in out.stdout and all('SignWidth.' + n in out.stdout for n in names)
        lean = len(names)
    if args.upstream:
        logs = run('check.py', '--full', *(['--lean'] if args.lean else []), cwd=src)
        if args.lean:
            assert b'20 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(inputs), checked=checked, lean=lean, upstream=args.upstream,
                          full=args.full, log2_W=20000001, D1_bits=[1701,1658],
                          free_radii=[5,8,11,14], new_chains=0,
                          physical_wilson=False)))


if __name__ == '__main__':
    main()
