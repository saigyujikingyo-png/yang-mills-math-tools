"""Reproduce the fixed numerical and exact checks. No network or file output."""
import os
from pathlib import Path
import subprocess
import sys


def replay():
    if not __debug__:
        raise RuntimeError('checks require Python assertions')
    here = Path(__file__).resolve().parent
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    for script in ('constant', 'treecheck', 'fan', 'tracecheck', 'gaussian'):
        print('running', script, flush=True)
        subprocess.run([sys.executable, '-B', str(here / (script + '.py'))],
                       env=env, check=True)
    print('spatial-maxwell66 passed')


if __name__ == '__main__':
    replay()
