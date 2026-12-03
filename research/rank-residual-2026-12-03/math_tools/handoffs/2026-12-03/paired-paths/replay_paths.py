"""Rebuild the first registered pair of each of 16 archived streams. Temporary builds only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,sys,subprocess as sp,tempfile,os
import numpy as np
here=Path(__file__).resolve().parent
base=here.parent/'shape-balance'
sys.path.insert(0,str(base))
from transport import gauge,inv,rotated,up,replace
root=here.parents[3]

def run(jobs,depth,chains,variants):
    assert chains<=16
    old=(up/'frames.csv').read_bytes().splitlines()
    legacy=np.loadtxt(base/'transport.csv',delimiter=',')
    raw=(root/'slabs/heatbath.cpp').read_text()
    probe=replace((up/'probe.cpp').read_text(),'#include "../../../../slabs/heatbath.cpp"',raw)
    probe=replace(probe,'        circle::record(lat,n);',
                  '        circle::record(lat,n);\n        auto u=lat.snapshot();std::cerr.write(reinterpret_cast<const char*>(u.data()),u.size()*sizeof(Q));break;')
    engine=replace(raw,'class Slab {','class Slab {\npublic:')
    engine='#define main inherited_slab_main\n'+engine+'\n#undef main\n'+(here/'paths.cpp').read_text()
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)
        for name,src in [('seed',probe),('path',engine)]:
            f=q/(name+'.cpp')
            f.write_text(src)
            sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/name],check=True)
        def start(n,i):
            a=sp.run(['nice','-n','12',q/'seed',str(n),str(i)],capture_output=True,check=True)
            assert [old[96*((n-4)*16+i)]]==a.stdout.splitlines()
            return np.frombuffer(a.stderr,dtype='=f8').reshape(n,216,4,4)
        def one(i):
            s=start(4,i);l=start(8,i)
            x=s[[0,2],:,1:,:];y=l[[0,4],:,1:,:]
            g=gauge(x,y)
            chunks=[s,rotated(y,g),l,rotated(x,inv(g))]
            buf=b''.join(np.ascontiguousarray(x,dtype='=f8').tobytes() for x in chunks)
            ref=legacy[8*i,7]
            out=[]
            for variant in range(variants):
                p=sp.run(['nice','-n','12',q/'path',str(i),str(depth),str(variant)],input=buf,capture_output=True)
                if p.returncode:raise RuntimeError((i,variant,p.stderr[:400]))
                rows=np.fromstring(p.stdout.replace(b'\n',b',').decode().strip(','),sep=',').reshape(-1,6)
                assert abs(rows[0,3]+ref)<1.e-6,(i,ref,rows[0])
                assert np.isfinite(rows).all()
                out.append(rows)
            return np.vstack(out)
        with ThreadPoolExecutor(max_workers=max(1,min(jobs,4))) as pool:
            return np.vstack(list(pool.map(one,range(chains))))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--depth',type=int,default=1024)
    ap.add_argument('--chains',type=int,default=16)
    ap.add_argument('--variants',type=int,default=3)
    a=ap.parse_args()
    np.savetxt(sys.stdout,run(a.jobs,a.depth,a.chains,a.variants),fmt='%.12g',delimiter=',')
