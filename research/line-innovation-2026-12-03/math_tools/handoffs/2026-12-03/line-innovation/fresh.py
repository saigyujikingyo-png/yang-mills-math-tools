"""New outer starts with the unmodified March-of-slices implementation from line-transfer."""
from pathlib import Path
import sys,hashlib,tempfile,io
from concurrent.futures import ThreadPoolExecutor
import numpy as np
here=Path(__file__).resolve().parent
src=here.parent/'line-transfer'
sys.path.insert(0,str(src))
from generate import build,run
def replay(jobs):
    for line in (here/'frozen.sha256').read_text().splitlines():
        d,f=line.split()
        assert hashlib.sha256((here/f).read_bytes()).hexdigest()==d
    with tempfile.TemporaryDirectory() as tmp,ThreadPoolExecutor(jobs) as pool:
        exe=Path(tmp)/'run'
        build(exe,6)
        vals=[]
        for i,raw in enumerate(pool.map(lambda j:run(exe,j,1),range(16000,16032))):
            a=np.frombuffer(raw,dtype='=f8').reshape(56,2,5,4)
            assert np.all(np.isfinite(a)) and np.array_equal(a[:,0,0],a[:,1,0])
            vals.append(a)
            print('completed',i+1,file=sys.stderr,flush=True)
    return np.stack(vals)
if __name__=='__main__':
    a=replay(int(sys.argv[1]) if len(sys.argv)>1 else 3)
    data=io.BytesIO()
    np.savez_compressed(data,x=a)
    sys.stdout.buffer.write(data.getvalue())
