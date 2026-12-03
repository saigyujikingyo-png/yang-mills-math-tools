"""Generate per-time measurements only in the user-specified fresh scratch directory."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import argparse,subprocess,time
import numpy as np
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'z2-color-paths'
CUT=HERE.parent/'cut-balance'
def build(tmp,source='arms.cpp'):
    src=(OLD/'observe.cpp').read_bytes()
    assert sha256(src).hexdigest()=='330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d'
    header=src.split(b'int main(int argc,char** argv)')[0]
    (tmp/'z2-frozen-engine.hpp').write_bytes(header)
    exe=tmp/Path(source).stem
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
        '-I',str(tmp),'-I',str(OLD),'-I',str(CUT),'-I',str(HERE),str(HERE/source),'-o',str(exe)],check=True)
    return exe
def name(tmp,L,i):return tmp/f'arm-{L}-{i}.bin'
def read(tmp,L,i):
    a=np.fromfile(name(tmp,L,i),dtype='<f8').reshape(96,288*25)
    assert np.isfinite(a).all()
    w,x=a[:,:288*7].reshape(96,288,7),a[:,288*7:].reshape(96,288,3,6)
    assert np.max(abs(x.sum(axis=2)))<1e-12 and w.min()>0 and w.max()<1+1e-12
    return w,x
def run(tmp,mode,jobs):
    exe=build(tmp)
    tic=time.time()
    def one(key):
        L,i=key
        p=name(tmp,L,i)
        with p.open('xb') as f:
            subprocess.run([str(exe),str(L),str(i),'96'],stdout=f,check=True)
        read(tmp,L,i)
        print(L,i,round(time.time()-tic,1),sha256(p.read_bytes()).hexdigest(),flush=True)
    targets=[(L,i) for i in ([0] if mode=='sample' else range(32)) for L in (6,4)]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(one,targets))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('scratch',type=Path)
    p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--mode',choices=['sample','full'],default='full')
    a=p.parse_args()
    assert a.jobs>0
    a.scratch.mkdir(exist_ok=False)
    run(a.scratch,a.mode,a.jobs)
