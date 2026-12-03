"""Frozen pool remeasurement. The two old arrays certify the complete path stream."""
import numpy as np
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json, sys, tempfile
import subprocess as sp
here=Path(__file__).resolve().parent
ref=here.parent/'casimir-plane'
pool=here.parent/'tilted-spectrum'


def build(stage):
    exe=stage/'net'
    code=(ref/'circle.cpp').read_text()
    for a,b in [('void run(int i,int mode){','#include "net.hpp"\nvoid run(int i,int mode){'),
                ('auto storage=','auto table=net::init(f,off);\n        auto storage='),
                ('            dump();','            dump();\n            net::update(w,off,table,1./inner);'),
                ('        for(auto& dat:', '        auto data=net::aggregate(table);\n        std::cout.write((const char*)data.data(),sizeof(data));\n        for(auto& dat:')]:
        assert code.count(a)==1,a
        code=code.replace(a,b)
    (stage/'replay.cpp').write_text(code)
    sp.run(['g++','-DSIDE=4','-ffp-contract=off','-O3','-std=c++17','-iquote',ref,
            '-iquote',here,stage/'replay.cpp','-o',exe],check=True)
    return exe


def collect(exe,first,n,jobs,reference):
    refc=np.load(pool/reference,allow_pickle=False)['x']
    def get(i):
        out=sp.check_output(['nice','-n','15',exe,str(first+i),'1'])
        x=np.frombuffer(out,dtype='=f8').reshape(56,154+100)
        assert x[:,154:].tobytes()==refc[i].tobytes(),i
        assert np.isfinite(x).all()
        return x[:,:154]
    with ThreadPoolExecutor(jobs) as group:
        rows=[]
        for i,x in enumerate(group.map(get,range(n))):
            rows.append(x)
            if i%4==3:print('replayed',i+1,flush=True)
    return np.stack(rows)


def main():
    dest=Path(sys.argv[1]);jobs=int(sys.argv[2]); n=int(sys.argv[3]);start=int(sys.argv[4])
    assert start in [38000,42000] and 1<=n<=(24 if start==38000 else 40)
    with tempfile.TemporaryDirectory() as d:
        exe=build(Path(d))
        a=collect(exe,start,n,jobs,'circle4.npz' if start==38000 else 'hold4.npz')
        if dest.exists():
            assert np.array_equal(np.load(dest,allow_pickle=False)['x'],a)
        else:
            np.savez_compressed(dest,x=a)
        print(a.shape,flush=True)


if __name__=='__main__':main()
