"""Measure both prefix costs on the same frame and reuse the published spectral rows."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import argparse, json, subprocess, sys, tempfile
import numpy as np
HERE=Path(__file__).resolve().parent
JOINT=HERE.parent/'joint-rectangle'
sys.path.insert(0,str(JOINT))
from replay import ORIGINAL, PIN

def labels():return [('train',4,32,96),('train',6,32,96),('hold',4,72,64),('small',4,8,12),('small',6,8,12)]
def data(batch,side):
    if batch=='train':
        b=next(x for x in json.loads((JOINT/'chains.json').read_text())['runs'] if x['side']==side)
        return np.array([c['matrix']['six17'] for c in b['rows']]),np.array([c['matrix']['raw'] for c in b['rows']])
    if batch=='hold':
        b=json.loads((JOINT/'hold224.json').read_text());return tuple(np.array([c['matrix'][k] for c in b['rows']]) for k in ('six17','raw'))
    r=0 if side==4 else 1
    six=json.loads((JOINT/'pilot33.json').read_text())['batches'][r]
    raw=np.load(HERE.parent/'lag33-measure/pilot.npz',allow_pickle=False)['frames'][r,:,:,0].mean(1)
    return np.array([c['six17'] for c in six]),raw

def check_geometry(L):
    def tr(x,i):
        a=list(x);a[i]=(a[i]+1)%L;return tuple(a)
    def face(x,i,j):return {(x,i),(x,j),(tr(x,i),j),(tr(x,j),i)}
    def boundary(x,axis):return face(x,axis,2)^face(tr(x,2),axis,2)
    fst=boundary((0,0,0),0);snd=boundary((L//2,L//2,0),1)
    assert len(fst|snd)==12
    for x in np.ndindex((L,)*3):
        for i,j in ((0,1),(0,2),(1,2)):
            p=face(x,i,j);assert not (p&fst and p&snd)
    assert all(x[2]<=2 for x,i in fst|snd)

def build(jobs):
    for L in (4,6):check_geometry(L)
    with tempfile.TemporaryDirectory() as td:
        t=Path(td);code=(ORIGINAL/'observe.cpp').read_bytes();assert sha256(code).hexdigest()==PIN
        (t/'z2-frozen-engine.hpp').write_bytes(code.split(b'int main(int argc,char** argv)')[0])
        exe=t/'prefix'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize','-I',td,'-I',str(ORIGINAL),str(HERE/'cost.cpp'),'-o',str(exe)],check=True)
        def one(key):
            b,s,n,i=key
            raw=subprocess.check_output([str(exe),b,str(s),str(i)])
            a=np.frombuffer(raw,dtype='<f8').reshape(n,10)
            return dict(chain=i,sha256=sha256(raw).hexdigest(),frame_mean=a.mean(0).tolist())
        out=[]
        with ThreadPoolExecutor(jobs) as pool:
            for b,s,count,n in labels():
                entries=list(pool.map(one,[(b,s,n,i) for i in range(count)]))
                out.append(dict(batch=b,side=s,rows=entries))
        return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--jobs',type=int,default=4)
    opts=p.parse_args();print(json.dumps(build(opts.jobs),separators=(',',':'),allow_nan=False))
