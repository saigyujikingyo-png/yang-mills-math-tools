"""Rebuild deterministic extra columns on the 8e742267 confirmation trajectories."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np

HERE=Path(__file__).resolve().parent
IN=HERE.parent/'z2-color-paths'
ROOT=HERE.parents[3]
FILE=HERE/'extra.npz'
def digest(p):return sha256(p.read_bytes()).hexdigest()
def inputs():
    old=[(IN/'observe.cpp','330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d'),
         (IN/'confirm.cpp','1f32abbaca3daa2727603c4e5c5257bbdc7ba7c7e6eb11fe69ef26c67ecf84b3'),
         (IN/'confirm.npz','8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476'),
         (ROOT/'scalar/mixed_paired_free_arc_boundary.cpp','b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78'),
         (ROOT/'slabs/heatbath.cpp','15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6')]
    for path,h in old:assert digest(path)==h,path
    return {str(p.relative_to(ROOT)):digest(p) for p in [*(p for p,h in old),HERE/'extra.hpp',HERE/'replay.py']}
def build(tmp,fixture=False):
    head,sep,tail=(IN/'observe.cpp').read_text().partition('int main(int argc,char** argv)')
    assert sep and tail
    (tmp/'z2-frozen-engine.hpp').write_text(head)
    if fixture:
        s=(HERE/'fixture.cpp').read_text()
    else:
        s=(IN/'confirm.cpp').read_text()
        for a,b in [('int main(', '#include "extra.hpp"\nint main('),
                    ('Arr<6> sc{},ep{};', 'Extra extra(nt); Arr<6> sc{},ep{};'),
                    ('Three s{},ls{},rs{};', 'extra.read(g,box,rotated,layer,t,left,right); Three s{},ls{},rs{};'),
                    ('emit(ep);','emit(ep); extra.show();')]:
            assert s.count(a)==1
            s=s.replace(a,b)
    src=tmp/'observer.cpp'
    src.write_text(s)
    exe=tmp/'observer'
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
        '-I',str(tmp),'-I',str(IN),'-I',str(HERE),str(src),'-o',str(exe)],check=True)
    return exe
def run(mode,jobs):
    info=inputs()
    ci=np.load(IN/'confirm.npz',allow_pickle=False)['frames']
    targets=[(s,i) for i in (range(32) if mode!='sample' else [0]) for s in [6,4]]
    with tempfile.TemporaryDirectory() as tmp:
        exe=build(Path(tmp))
        def worker(args):
            s,i=args
            m=np.loadtxt(BytesIO(subprocess.check_output([str(exe),str(s),str(i)])),delimiter=',')
            assert m.shape==(96,153) and np.isfinite(m).all()
            assert np.all(m[:,0]==i) and np.array_equal(m[:,1],np.arange(96))
            assert np.array_equal(m[:,2:63].copy().view('u8'),ci[s//2-2,i].view('u8')),(s,i)
            return m[:,63:].copy()
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            obs=np.stack(list(pool.map(worker,targets)))
    if mode=='save':
        assert len(targets)==64
        x=np.zeros((2,32,96,90))
        for (s,i),a in zip(targets,obs):x[s//2-2,i]=a
        with FILE.open('xb') as f:np.savez_compressed(f,frames=x,inputs=json.dumps(info,sort_keys=True))
    v=read()
    for (s,i),a in zip(targets,obs):assert np.array_equal(a.view('u8'),v[s//2-2,i].view('u8'))
    return dict(chains=len(obs),old=len(obs)*96*61,extra=obs.size,sha256=digest(FILE))
def read():
    with np.load(FILE,allow_pickle=False) as archive:
        assert json.loads(archive['inputs'].item())==inputs()
        a=archive['frames']
    assert a.shape==(2,32,96,90)
    assert np.array_equal(a[...,42:47],a[...,[88,89,84,85,77]])
    return a
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('mode',choices=['save','sample','full'])
    cli.add_argument('--jobs',type=int,default=4)
    a=cli.parse_args()
    print(json.dumps(run(a.mode,a.jobs)))
