"""Run the archived scientific checks from this extracted release."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

STAGES=('physical-rigid103', 'physical-affinex103', 'physical-armseam103', 'physical-bridgelean103', 'physical-chowla103', 'physical-cosineaudit103', 'physical-cutaudit103', 'physical-diaaudit103', 'physical-extremal103', 'physical-flataudit103', 'physical-forceaudit103', 'physical-ghost103', 'physical-horizon103', 'physical-idemaudit103', 'physical-lifeaudit103', 'physical-lifeend103', 'physical-maxwell103', 'physical-mean103', 'physical-puritycoef103', 'physical-tensor103', 'physical-turnaudit103', 'physical-wavelet103')
BASE=Path('math_tools/handoffs/2026-12-14')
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
            if folder=='physical-chowla103':
                subprocess.run([sys.executable,'-B',str(check.with_name('check_transfer.py'))],cwd=root,env=env,check=True)
if __name__=='__main__':replay()
