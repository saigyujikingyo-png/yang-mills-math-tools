"""Append 170 new summaries without changing any random draw. Inputs are pinned."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import argparse,subprocess,tempfile,json,time
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
OLD=HERE.parent/'z2-color-paths'
DATA=HERE/'frames.npz'
MORE=HERE/'cuts.npz'
def digest(p):return sha256(p.read_bytes()).hexdigest()
def patch(code,old,new):
    assert code.count(old)==1,old
    return code.replace(old,new)
def build(tmp):
    head,sep,_=(OLD/'observe.cpp').read_text().partition('int main(int argc,char** argv)')
    assert sep
    head=patch(head,'double el=0;', 'double el=0, strata_norm=0;')
    head=patch(head,'auto force=[&](const Q& h)', '''if(k==0) for(int r=0;r<4;r++){
                    double z=grad[r]-p*u[r];o.strata_norm+=z*z;
                }
                auto force=[&](const Q& h)''')
    (tmp/'z2-frozen-engine.hpp').write_text(head)
    src=(OLD/'confirm.cpp').read_text()
    for old,new in [('int main(','#include "strata.hpp"\n#include "even.hpp"\nint main('),
        ('Arr<6> sc{},ep{};','Strata strata; EvenCuts even(g,f); Arr<6> sc{},ep{};'),
        ('Three s{},ls{},rs{};', 'strata.read(g,layer,t); even.read(layer,t); Three s{},ls{},rs{};'),
        ('emit(ep);','emit(ep); strata.show(); even.show();')]:
        src=patch(src,old,new)
    exe=tmp/'observer'
    (tmp/'observer.cpp').write_text(src)
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
        '-I',str(tmp),'-I',str(OLD),'-I',str(HERE),str(tmp/'observer.cpp'),'-o',str(exe)],check=True)
    return exe
def run(mode,jobs):
    assert digest(OLD/'confirm.npz')=='8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476'
    assert digest(OLD/'observe.cpp')=='330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d'
    assert digest(OLD/'confirm.cpp')=='1f32abbaca3daa2727603c4e5c5257bbdc7ba7c7e6eb11fe69ef26c67ecf84b3'
    ci=np.load(OLD/'confirm.npz',allow_pickle=False)['frames']
    w=np.load(HERE.parent/'prefix-force/extra.npz',allow_pickle=False)['frames'][...,42:59:4]
    assert ci.shape==(2,32,96,61) and w.shape==(2,32,96,5)
    targets=[(l,i) for i in (range(32) if mode!='sample' else [0]) for l in [6,4]]
    tic=time.time()
    with tempfile.TemporaryDirectory() as td:
        exe=build(Path(td))
        def worker(key):
            l,i=key; side=l//2-2
            a=np.loadtxt(BytesIO(subprocess.check_output([str(exe),str(l),str(i)])),delimiter=',')
            assert a.shape==(96,233) and np.isfinite(a).all()
            assert np.all(a[:,0]==i) and np.array_equal(a[:,1],np.arange(96))
            assert np.array_equal(a[:,2:63].copy().view('u8'),ci[side,i].view('u8')),key
            m=a[:,63:133].copy().reshape(96,2,35)
            assert np.max(abs(m[:,:,30:].sum(1)-w[side,i]))<5e-14
            print('reproduced',l,i,round(time.time()-tic,2),flush=True)
            return m,a[:,133:].copy().reshape(96,20,5)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            data=list(pool.map(worker,targets))
    if mode=='save':
        arr=np.empty((2,32,96,2,35))
        ext=np.empty((2,32,96,20,5))
        for (s,i),(m,b) in zip(targets,data):arr[s//2-2,i]=m;ext[s//2-2,i]=b
        if DATA.exists():assert np.array_equal(arr.view('u8'),np.load(DATA,allow_pickle=False)['frames'].view('u8'))
        else:
            with DATA.open('xb') as f:np.savez_compressed(f,frames=arr)
        with MORE.open('xb') as f:np.savez_compressed(f,frames=ext)
    ref=np.load(DATA,allow_pickle=False)['frames']
    ref2=np.load(MORE,allow_pickle=False)['frames']
    for (s,i),(m,b) in zip(targets,data):
        assert np.array_equal(m.view('u8'),ref[s//2-2,i].view('u8'))
        assert np.array_equal(b.view('u8'),ref2[s//2-2,i].view('u8'))
    return dict(verified=len(data),rows=len(data)*96,old_cells=len(data)*96*61,new_cells=len(data)*96*170,cut_sha=digest(MORE),
                sha256=digest(DATA))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['sample','full','save'])
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    print(json.dumps(run(a.mode,a.jobs)))
