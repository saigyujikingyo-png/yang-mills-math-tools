from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess as sp, tempfile,sys,hashlib
import numpy as np
here=Path(__file__).resolve().parent
def build(exe,side):
    for line in (here/'frozen.sha256').read_text().splitlines():
        h,k=line.split()
        assert hashlib.sha256((here/k).read_bytes()).hexdigest()==h
    sp.run(['g++','-DSIDE='+str(side),'-ffp-contract=off','-O3','-std=c++17',here/'circle.cpp','-o',exe],check=True)
def run(exe,i,mode):
    return sp.check_output(['nice','-n','16',exe,str(i),str(mode)])
def rows(exe,mode,jobs):
    n,t=((8,32),(48,48))[mode]
    out=[]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for i,row in enumerate(pool.map(lambda j: run(exe,j,mode),range(n))):
            out.append(np.frombuffer(row,dtype='=f8').reshape(t,2,5,3))
            if i%8==7:print('mode',mode,'streams',i+1,flush=True)
    a=np.stack(out)
    assert np.all(np.isfinite(a)) and np.array_equal(a[:,:,0,0],a[:,:,1,0])
    return a
def runall(dest,jobs):
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'mirror'
        for side in [4,6,8,12]:
            build(exe,side)
            print("begin",side,flush=True)
            mode=1
            f=dest/('box%d.npz'%side)
            a=rows(exe,mode,jobs)
            if f.exists():assert np.array_equal(a,np.load(f)['x'])
            else:np.savez_compressed(f,x=a)
if __name__=='__main__':runall(here,int(sys.argv[1]) if len(sys.argv)>1 else 6)
