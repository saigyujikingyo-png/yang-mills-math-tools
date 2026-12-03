"""Retain the original reads, add t=0 unaveraged pp diagnostics and displacements along the in-face difference."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib, io, subprocess as sp, sys, tempfile
import numpy as np
p=Path(__file__).resolve().parent
src=p.parent/'casimir-plane'
def build(tmp):
    for line in (p/'frozen.sha256').read_text().splitlines():
        h,f=line.split()
        assert hashlib.sha256((p/f).read_bytes()).hexdigest()==h,f
    s=(src/'circle.cpp').read_text()
    s=s.replace('int offset,int h,int k){','int offset,int h,int k,bool along=false){')
    s=s.replace('step(x,i/2,','step(x,along?(i/2+1+(i%2))%3:i/2,')
    assert s.count('along?')==6
    s=s.replace('read(avg,off,1,0)})','read(avg,off,1,0),read(raw,off,1,1),read(avg,off,1,1,true)})')
    assert s.count('read(')==8
    exe=Path(tmp)/'run'
    sp.run(['g++','-DSIDE=6','-ffp-contract=off','-O3','-std=c++17','-I',str(src),'-x','c++','-','-o',str(exe)],input=s.encode(),check=True)
    return exe
def run(exe,j,mode=1):return sp.check_output(['nice','-n','16',exe,str(j),str(mode)])
def replay(jobs,ids=range(27000,27032)):
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(jobs) as pool:
        exe=build(d)
        data=[]
        for j,b in zip(ids,pool.map(lambda j:run(exe,j),ids)):
            a=np.frombuffer(b,dtype='=f8').reshape(56,7,5,4)
            assert np.all(np.isfinite(a)) and np.array_equal(a[:,2,0],a[:,5,0])
            assert np.array_equal(a[:,2,:,0],a[:,6,:,0])
            assert np.max(np.abs(a[:,6,:,0]+2*a[:,6,:,2]))<1e-13
            assert np.max(np.abs(a[:,6,:,3]+2*a[:,6,:,1]))<1e-13
            data.append(a)
            print(j,file=sys.stderr,flush=True)
        return np.stack(data)
if __name__=='__main__':
    data=replay(int(sys.argv[1]) if len(sys.argv)>1 else 3)
    v=io.BytesIO()
    np.savez_compressed(v,x=data)
    sys.stdout.buffer.write(v.getvalue())
