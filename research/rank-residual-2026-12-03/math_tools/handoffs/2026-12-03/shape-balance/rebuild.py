"""Remeasure the two unequal arcs in the six-layer ordinary circle, preserving every draw."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse, sys, tempfile, subprocess as sp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'thermal-blocks'))
from replay import up,cols,source,replace,D

def build():
    src=source()
    for name in ('value','raw'):
        src=replace(src,name+'[(t+n/2)%n]',name+'[(t+2)%n]')
    return src

def replay(jobs):
    old=(up/'frames.csv').read_bytes().splitlines()
    assert len(old)==80*96
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)
        f=path/'probe.cpp'
        f.write_text(build())
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',path/'run'],check=True)
        def run(i):
            a=sp.run(['nice','-n','13',path/'run','6',str(i)],capture_output=True,check=True)
            j=96*(32+i)
            assert a.stdout.splitlines()==old[j:j+96],i
            w=a.stderr.splitlines()
            assert len(w)==96+2*len(cols)
            assert all(abs(float(w[k])-1)<1e-10 for k in (96,96+len(cols)))
            return b','.join([b'6',str(i).encode(),*w[96:],*w[:96]])+b'\n'
        with ThreadPoolExecutor(max_workers=max(1,min(4,jobs))) as pool:
            return b''.join(pool.map(run,range(16)))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    sys.stdout.buffer.write(replay(ap.parse_args().jobs))
