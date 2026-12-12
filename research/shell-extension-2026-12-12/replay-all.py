"""Run the archived scientific checks from this extracted release."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

STAGES=('shell-extension', 'curvature54', 'curvature-extra55', 'shell-audit55')
BASE=Path('math_tools/handoffs/2026-12-12')
def replay():
    root=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as temp:
        td=Path(temp);(td/'sitecustomize.py').write_text("import sys\ndef _offline(event,args):\n    if event in ('socket.connect','socket.getaddrinfo','socket.gethostbyname','socket.sendto'):\n        raise RuntimeError('network access during offline scientific replay: '+event)\nsys.addaudithook(_offline)\n")
        env=dict(os.environ, PYTHONPATH=temp,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',
                 OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',MPLCONFIGDIR=str(td/'mpl'),XDG_CACHE_HOME=str(td/'cache'))
        for folder in STAGES:
            check=root/BASE/folder/'check.py'
            if not check.is_file():raise FileNotFoundError(check)
            print('offline check',folder,flush=True)
            subprocess.run([sys.executable,'-B',str(check)],cwd=root,env=env,check=True)
            if folder=='curvature-extra55':
                subprocess.run([sys.executable,'-B',str(check.with_name('pair_check.py'))],cwd=root,env=env,check=True)
            if folder=='curvature54':
                subprocess.run([sys.executable,'-B',str(check.with_name('force_check.py'))],cwd=root,env=env,check=True)
if __name__=='__main__':replay()
