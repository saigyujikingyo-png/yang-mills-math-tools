"""Run the archived scientific checks from this extracted release."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

STAGES=('physical-segments105', 'physical-gapaudit105', 'physical-irfork105', 'physical-masslower105', 'physical-matrixaudit105', 'physical-matrixwell105', 'physical-momaudit105', 'physical-segaudit105', 'physical-sharpreview105', 'physical-shell105', 'physical-shellcheck105', 'physical-slopeaudit105')
OPTIONAL=()
BASE=Path('math_tools/handoffs/2026-12-14')
def replay():
    root=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as temp:
        td=Path(temp);(td/'sitecustomize.py').write_text("import sys\ndef _offline(event,args):\n    if event in ('socket.connect','socket.getaddrinfo','socket.gethostbyname','socket.sendto'):\n        raise RuntimeError('network access during offline scientific replay: '+event)\nsys.addaudithook(_offline)\n")
        env=dict(os.environ, PYTHONPATH=temp,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',
                 OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',MPLCONFIGDIR=str(td/'mpl'),XDG_CACHE_HOME=str(td/'cache'))
        for folder in STAGES:
            check=root/BASE/folder/'check.py'
            if folder in OPTIONAL:continue
            if not check.is_file():raise FileNotFoundError(check)
            print('offline check',folder,flush=True)
            subprocess.run([sys.executable,'-B',str(check)],cwd=check.parent,env=env,check=True)
if __name__=='__main__':replay()
