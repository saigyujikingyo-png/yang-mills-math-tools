"""Run the four archived scientific checks from this extracted release."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

STAGES=('cone-shear', 'local42', 'time42', 'physical42')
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
        for folder, script, flags in (('time42','check.py',['--raw']),('local42','witness.py',[]),('local42','geometry.py',[]),('local42','point_check.py',[])):
            subprocess.run([sys.executable,'-B',str(root/BASE/folder/script),*flags],cwd=root,env=env,check=True)
if __name__=='__main__':replay()
