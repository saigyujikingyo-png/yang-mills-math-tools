"""Replay the exact 8e742267 confirmation streams without changing the RNG."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import argparse,subprocess,tempfile,time
import numpy as np
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'z2-color-paths'
def run(mode,jobs):
    src=(OLD/'confirm.cpp').read_text()
    head=(OLD/'observe.cpp').read_text().split('int main(int argc,char** argv)')[0]
    for old,new in [('int main(','#include "star.hpp"\nint main('),
        ('Arr<6> sc{},ep{};','StarLag star(g,f); Arr<6> sc{},ep{};'),
        ('Three s{},ls{},rs{};', 'star.read(layer,t); Three s{},ls{},rs{};'),
        ('emit(ep);','emit(ep); star.show();')]:
        assert src.count(old)==1
        src=src.replace(old,new)
    cuts=HERE.parent/'innovation-strata/cuts.npz'
    assert sha256(cuts.read_bytes()).hexdigest()=='b0e21ceb267c0240ca14fd83142c2000ab0629775cb2828d5662b09a5a4736b8'
    original=np.load(cuts,allow_pickle=False)['frames']
    check=mode!='save'
    if check: prior=np.load(HERE/'star.npz',allow_pickle=False)['frames']
    arr=np.empty((2,32,96,7,16))
    target=[(L,i) for i in (range(32) if mode!='sample' else [0]) for L in (6,4)]
    tic=time.time()
    with tempfile.TemporaryDirectory() as folder:
        tmp=Path(folder)
        (tmp/'z2-frozen-engine.hpp').write_text(head)
        (tmp/'main.cpp').write_text(src)
        exe=tmp/'star'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize','-I',str(OLD),'-I',str(HERE),str(tmp/'main.cpp'),'-o',str(exe)],check=True)
        def worker(key):
            L,i=key;k=L//2-2
            a=np.loadtxt(BytesIO(subprocess.check_output([str(exe),str(L),str(i)])),delimiter=',')
            assert a.shape==(96,175) and np.isfinite(a).all()
            assert np.all(a[:,0]==i) and np.array_equal(a[:,1],np.arange(96))
            x=a[:,63:].copy().reshape(96,7,16)
            delta=np.max(abs(x[:,6,1:11]-original[k,i][:,[4,19]].reshape(96,10)))
            assert delta<3e-14,(key,delta)
            if check:assert np.array_equal(x.view('u8'),prior[k,i].view('u8'))
            arr[k,i]=x
            print('verified',L,i,round(time.time()-tic,1),delta,flush=True)
            return delta
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            errors=list(pool.map(worker,target))
    if not check:np.savez_compressed(HERE/'star.npz',frames=arr)
    print(len(target),'streams, max error',max(errors))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['save','sample','full'])
    p.add_argument('--jobs',type=int,default=6)
    a=p.parse_args()
    run(a.mode,a.jobs)
