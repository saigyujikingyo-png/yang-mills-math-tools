"""Stage 65 primary replay. No server, editor session or network is needed."""
import os
from pathlib import Path
import subprocess
import sys


def replay():
    if not __debug__:
        raise RuntimeError("run the tests without -O")
    here=Path(__file__).resolve().parent
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for module in ('budget','faces','optimized','bridge'):
        print('running',module,flush=True)
        subprocess.run([sys.executable,'-B',str(here/(module+'.py'))],env=env,check=True)
    print("spatial-ward65 passed")


if __name__=='__main__':
    replay()
