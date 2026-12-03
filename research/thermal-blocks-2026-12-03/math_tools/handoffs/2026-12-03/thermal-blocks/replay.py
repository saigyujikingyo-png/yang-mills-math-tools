"""Rebuild three even circles and the two opposite winding lines. Only temporary builds."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess as sp, sys, tempfile, argparse

here=Path(__file__).resolve().parent
up=here.parent/'circle-pins'
D=12
cols=[(i,j) for i in range(D+1) for j in range(i,D+1,2)]

def replace(s,k,v):
    assert s.count(k)==1,k
    return s.replace(k,v)
def source():
    h=(here.parents[3]/'slabs/heatbath.cpp').read_text()
    h=replace(h,'    std::vector<Q> snapshot() const {',
              '    Q pin_vector(int i) const {return staple(i);}\n    std::vector<Q> snapshot() const {')
    s=replace((up/'probe.cpp').read_text(),'#include "../../../../slabs/heatbath.cpp"',h)
    s=replace(s,'int main(int argc,char** argv){\n    if(argc!=3)return 2;',
              (here/'pins.cpp').read_text()+'\nint main(int argc,char** argv){\n    if(argc!=3)return 2;')
    return replace(s,'circle::record(lat,n);\n    }\n    return 0;',
                   'circle::record(lat,n);dual::tab.add(lat,n);\n    }\n    dual::tab.write();return 0;')

def replay(jobs):
    original=(up/'frames.csv').read_bytes().splitlines()
    assert len(original)==80*96
    with tempfile.TemporaryDirectory() as t:
        q=Path(t)
        (q/'probe.cpp').write_text(source())
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',q/'probe.cpp','-o',q/'run'],check=True)
        def run(i):
            n,c=4+2*(i//16),i%16
            a=sp.run(['nice','-n','13',q/'run',str(n),str(c)],check=True,capture_output=True)
            j=96*((n-4)*16+c)
            assert a.stdout.splitlines()==original[j:j+96],(n,c)
            lines=a.stderr.splitlines()
            assert len(lines)==96+2*len(cols)
            v=lines[96:]
            for k in (0,len(cols)):assert abs(float(v[k])-1)<1e-10
            return b','.join([str(n).encode(),str(c).encode(),*v,*lines[:96]])+b'\n'
        with ThreadPoolExecutor(max_workers=max(1,min(4,jobs))) as pool:
            return b''.join(pool.map(run,range(48)))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    sys.stdout.buffer.write(replay(ap.parse_args().jobs))
