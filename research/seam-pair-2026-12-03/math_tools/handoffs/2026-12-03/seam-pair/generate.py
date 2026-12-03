"""Reuse the original field evolution and change only the seeds and the readout."""
from pathlib import Path
import argparse,sys,subprocess as sp
import numpy as np
p=Path(__file__).resolve().parent
ep=p.parent/'event-area'
sys.path.insert(0,str(ep))
import importlib.util
def load_old(name):
    spec=importlib.util.spec_from_file_location('prior_'+name,ep/(name+'.py'))
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def build(exe):
    src=(ep/'event.cpp').read_text()
    assert src.count('7301327431193ULL')==1
    src=src[:src.index('Row read(')]+(p/'pair.inc').read_text()+'\n'+src[src.index('void generate('):]
    src=src.replace('7301327431193ULL','59462081714263ULL')
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',ep,'-x','c++','-','-o',exe],
           input=src.encode(),check=True)
def make(jobs):
    mod=load_old('generate')
    mod.build=build
    # In the original generator the affine identity covers three columns.
    # The present readout has four, shifted one place to the left.
    import io,tempfile
    from concurrent.futures import ThreadPoolExecutor
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'paired'
        build(exe)
        with ThreadPoolExecutor(max_workers=max(1,min(jobs,8))) as pool:
            rows=[np.frombuffer(d,dtype='<f8').reshape(64,2,2,12)
                  for d in pool.map(lambda i:mod.get(exe,i),range(32))]
    a=np.array(rows)
    assert np.isfinite(a).all() and np.max(abs(a[...,3:7]-a[...,7:11]))<1e-13
    s=io.BytesIO()
    np.savez_compressed(s,rows=a)
    return s.getvalue()
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    sys.stdout.buffer.write(make(ap.parse_args().jobs))
