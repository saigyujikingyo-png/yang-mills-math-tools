"""Single-circle rank residual sample. Repeat the two frozen branches only from the same start."""
import argparse,sys,tempfile,subprocess as sp
from pathlib import Path
import numpy as np
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
base=here.parent/'paired-paths'
sys.path.insert(0,str(base))
from middle import build
from replay_paths import replace,inv,rotated,root,gauge
from transport import step,mul,cross,ids
def compile_sources():
    probe,_=build()
    raw=(root/'slabs/heatbath.cpp').read_text()
    raw=replace(raw,'class Slab {','class Slab {\npublic:')
    helpers=(base/'paths.cpp').read_text().split('struct Arm{')[0]+'\n}\n'
    return probe,'#define main inherited_slab_main\n'+raw+'\n#undef main\n'+helpers+(here/'cut.cpp').read_text()

def labels(a):
    out=np.zeros(len(a),int)
    for d in range(3):
        x=ids.copy()
        prod=np.zeros((len(a),216,4))
        prod[...,0]=1.
        for _ in range(6):
            prod=mul(prod,a[:,x,d+1,:]);x=step[x,d]
        avg=prod[...,0].mean(1)
        assert np.min(abs(avg))>1e-13
        out+=(avg<0).astype(int)*(1<<d)
    return out
def translate(a,mask):
    b=a.copy()
    for d in range(3):
        if mask&(1<<d):b[:,step[:,d]<ids,d+1,:]*=-1.
    return b
def run(jobs,depth,count):
    old=np.loadtxt(base/'middle.csv',delimiter=',')
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)
        for name,src in zip(('seed','path'),compile_sources()):
            f=q/(name+'.cpp');f.write_text(src)
            sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/name],check=True)
        def start(i):
            p=sp.run(['nice','-n','14',q/'seed','6',str(i)],capture_output=True,check=True)
            raw=np.fromstring(p.stdout,sep=',')
            assert np.array_equal(np.array([float('%.12g'%u) for u in raw]),old[i%32,9+i//32*9:18+i//32*9])
            return np.frombuffer(p.stderr,dtype='=f8').reshape(6,216,4,4)
        def one(i):
            a=start(i);b=start(i+32)
            ma,mb=labels(a),labels(b)
            mode=(i%8)^((i//8)&1)
            flip=ma[0]^mb[0]^mode
            b=translate(b,flip);assert np.array_equal(labels(b),mb^flip)
            x=a[0,:,1:,:];y=b[0,:,1:,:]
            g=gauge(x,y)
            assert np.max(abs(gauge(y,x)-inv(g)))<1e-10
            y1,x1=rotated(y,g),rotated(x,inv(g))
            stream=b''.join(np.ascontiguousarray(z,dtype='=f8').tobytes() for z in (a,y1,b,x1))
            raw=sp.check_output(['nice','-n','14',q/'path',str(i),str(depth)],input=stream)
            row=np.fromstring(raw,sep=',')
            assert len(row)==16 and np.isfinite(row).all()
            exact=[]
            for t in (0.,.25,.5,.75,1.):
                for frame,v,z in ((a,x,y1),(b,y,x1)):
                    exact.append(cross(frame[None,None,-1,:,1:,:],((1-t)*v+t*z)[None,None],frame[None,None,-1,:,0,:])[0,0,1])
            assert np.max(abs(exact-row[:10]))<2e-8
            return np.r_[i,mode,flip,ma,mb,row]
        with ThreadPoolExecutor(max_workers=max(1,min(jobs,4))) as pool:
            for row in pool.map(one,range(count)):
                np.savetxt(sys.stdout,row[None],delimiter=',',fmt='%.12g')
                sys.stdout.flush()
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--quick',action='store_true')
    opt=ap.parse_args();run(opt.jobs,4 if opt.quick else 2048,2 if opt.quick else 32)
