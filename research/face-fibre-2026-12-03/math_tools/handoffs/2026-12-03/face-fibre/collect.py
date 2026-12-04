"""Read the ordinary Wilson archives. A new invocation only reproduces existing seeds."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,tempfile
import numpy as np
here=Path(__file__).resolve().parent
prior=here.parent/'net-time'
original=here.parent/'casimir-plane'
pools={'select':(38000,24,'tilted-spectrum/circle4.npz','circle.npz'),
       'hold':(42000,40,'tilted-spectrum/hold4.npz','hold.npz'),
       'box':(0,64,'casimir-plane/box4.npz','box.npz')}
def build(stage):
    text='#include <complex>\n'+(original/'circle.cpp').read_text()
    for before,after in [('void run(int i,int mode){','#include "net.hpp"\n#include "measure.hpp"\nvoid run(int i,int mode){'),
          ('auto storage=', 'dual_measure::Cuts cuts(net::centers);dual_measure::Result data{};\n        dual_measure::start(cuts,data,f,off);\n        auto storage='),
          ('            dump();','            dump();\n            dual_measure::update(cuts,w,off,1./inner);'),
          ('        for(auto& dat:','        dual_measure::finish(cuts,data);\n        std::cout.write((const char*)data.data(),sizeof(data));\n        for(auto& dat:')]:
        assert text.count(before)==1
        text=text.replace(before,after)
    (stage/'measure.cpp').write_text(text)
    exe=stage/'measure'
    subprocess.run(['g++','-O3','-DSIDE=4','-ffp-contract=off','-std=c++17','-iquote',prior,
                    '-iquote',here,'-iquote',original,stage/'measure.cpp','-o',exe],check=True)
    return exe
def matrices(x):
    a=np.zeros((*x.shape[:-1],6,8,8))
    i,j=np.tril_indices(8)
    a[...,i,j]=x[...,:216].reshape(*x.shape[:-1],6,36)
    a[...,j,i]=a[...,i,j]
    return a
def target(x):
    g=matrices(x)
    return np.einsum('...gij,g->...ij',g[...,[0,6,7],:][...,[0,6,7]],np.array([1,4,2,4,4,1])/8)
def collect(exe,name,n,jobs):
    first,count,archive,ref=pools[name]
    assert 1<=n<=count
    old=np.load(here.parent/archive,allow_pickle=False)['x']
    prev=np.load(prior/ref,allow_pickle=False)['x']
    def get(i):
        out=subprocess.check_output(['nice','-n','12',exe,str(first+i),'1'])
        x=np.frombuffer(out,dtype='=f8').reshape(56,332)
        assert x[:,232:].tobytes()==old[i].tobytes()
        want=prev[i,:,:9].reshape(-1,3,3)
        err=np.max(abs(target(x[:,:232])-(want+want.transpose(0,2,1))/2))
        assert err<2e-12,(name,i,err)
        assert np.isfinite(x).all() and not np.any(x[:,228:232])
        return x[:,:228]
    with ThreadPoolExecutor(jobs) as group:
        rows=[]
        for i,row in enumerate(group.map(get,range(n))):
            rows.append(row)
            if i%8==7:print(name,i+1,flush=True)
    return np.stack(rows)
if __name__=='__main__':
    name=sys.argv[1];dest=Path(sys.argv[2])
    with tempfile.TemporaryDirectory() as s:
        data=collect(build(Path(s)),name,int(sys.argv[3]),int(sys.argv[4]))
        if dest.exists():
            assert data.tobytes()==np.load(dest,allow_pickle=False)['x'].tobytes()
        else:
            np.savez_compressed(dest,x=data)
