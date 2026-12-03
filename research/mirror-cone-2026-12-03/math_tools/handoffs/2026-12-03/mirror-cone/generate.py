"""Change the readout and seed range of the archived isotropic Wilson sampler."""
from pathlib import Path
import subprocess as sp,tempfile,io,argparse,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
p=Path(__file__).resolve().parent
prior=p.parent/'mirror-prefix'
def build(exe):
    s=(prior/'circle.cpp').read_text()
    s=s[:s.index('using Row=')]+(p/'read.inc').read_text()+'\n'+s[s.index('void run('):]
    assert s.count('9038117660017ULL')==s.count('(i%2?768:512)')==1
    s=s.replace('9038117660017ULL','71493263319871ULL').replace('(i%2?768:512)','2048')
    sp.run(['g++','-std=c++17','-ffp-contract=off','-O3','-I',prior,'-x','c++','-','-o',exe],
           input=s.encode(),check=True)
def one(exe,i,test=False):
    return np.frombuffer(sp.check_output(['nice','-n','16',exe,str(i),'2' if test else '1']),dtype='<f8')
def make(jobs):
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'chains'
        build(exe)
        rows=[]
        with ThreadPoolExecutor(max_workers=max(1,min(8,jobs))) as pool:
            for i,data in enumerate(pool.map(lambda i:one(exe,i),range(64))):
                rows.append(data.reshape(64,2,17))
                if i%8==7:print('streams',i+1,file=sys.stderr,flush=True)
    a=np.asarray(rows)
    assert np.isfinite(a).all()
    assert np.array_equal(a[:,:,0,[12,15,16]],a[:,:,1,[12,15,16]])
    stream=io.BytesIO();np.savez_compressed(stream,rows=a)
    return stream.getvalue()
if __name__=='__main__':
    p0=argparse.ArgumentParser()
    p0.add_argument('--jobs',type=int,default=4)
    sys.stdout.buffer.write(make(p0.parse_args().jobs))
