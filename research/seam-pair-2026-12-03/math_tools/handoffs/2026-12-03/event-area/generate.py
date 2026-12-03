"""Compile in a fresh temporary directory. Write an archive on stdout."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import argparse,tempfile,subprocess as sp,sys,io
p=Path(__file__).resolve().parent
def build(exe):
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',p/'event.cpp','-o',exe],check=True)
def get(exe,i,fixture=False):
    return sp.check_output(['nice','-n','16',exe,str(i),str(int(fixture))])
def make(jobs):
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'run'
        build(exe)
        rows=[]
        with ThreadPoolExecutor(max_workers=max(1,min(8,jobs))) as pool:
            for i,data in enumerate(pool.map(lambda i:get(exe,i),range(32))):
                rows.append(np.frombuffer(data,dtype='<f8').reshape(64,2,2,12))
                print(i,file=sys.stderr,flush=True)
    a=np.array(rows)
    assert np.isfinite(a).all()
    assert np.max(abs(a[...,4:7]-a[...,7:10]))<1e-13
    stream=io.BytesIO()
    np.savez_compressed(stream,rows=a)
    return stream.getvalue()
if __name__=='__main__':
    opts=argparse.ArgumentParser()
    opts.add_argument('--jobs',type=int,default=2)
    sys.stdout.buffer.write(make(opts.parse_args().jobs))
