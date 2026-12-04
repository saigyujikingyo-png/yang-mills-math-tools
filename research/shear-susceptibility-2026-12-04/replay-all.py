"""Run the four archived scientific checks from this extracted release."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

STAGES=('shear-susceptibility', 'pressure43', 'momenta43', 'measure43')
BASE=Path('math_tools/handoffs/2026-12-04')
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
        subprocess.run([sys.executable,'-B',str(root/BASE/'momenta43'/'sharp.py')],cwd=root,env=env,check=True)
        subprocess.run([sys.executable,'-B',str(root/BASE/'momenta43'/'check.py'),'--frames',str(root/BASE/'measure43'/'frames.npz')],cwd=root,env=env,check=True)
if __name__=='__main__':replay()
