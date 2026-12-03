"""Compose legal 0,4,8-stage cuts with the four-link integral."""
import argparse,subprocess,time
from engine import Path,build,read,sha256,ThreadPoolExecutor,HERE,np
from linear import json
def path(tmp,L,i):return tmp/f'strides-{L}-{i}.bin'
def generate(tmp,mode,jobs):
    exe=build(tmp,'strides.cpp')
    start=time.time()
    def worker(z):
        L,i=z;p=path(tmp,L,i)
        with p.open('xb') as f:subprocess.run([str(exe),str(L),str(i),'96'],stdout=f,check=True)
        assert p.stat().st_size==96*2*288*3*2*8
        print(L,i,round(time.time()-start,2),flush=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(worker,[(L,i) for i in ([0] if mode=='sample' else range(32)) for L in (6,4)]))
def compose(w,x,extra):
    # F in the forward orientation. Reflection at the first boundary gives -F(-j-2).
    def F(z):
        E=z[...,0];M=z[...,1]
        return E-np.roll(E,-1,1)+.5*(M-np.roll(M,-2,1))
    a=F(x[..., [2,5]])
    b=F(extra[:,0]);c=F(extra[:,1])
    Y=np.empty((96,2,7,3,4));N=[]
    for k,H in enumerate(([a,(a+b)*.5,(a+b+c)/3],[a,b,c])):
        N.append(np.stack([np.mean(z*z,axis=(1,2)) for z in H],axis=1))
        L=[-np.roll(z,3+4*d,1) for d,z in enumerate(H)]
        for il,lag in enumerate((0,1,4)):
            R=[np.roll(z,-lag-2-4*d,1) for d,z in enumerate(H)]
            q=.5*(w+np.roll(w,-lag,1))
            X=L[1]-L[0];Z=R[1]-R[0]
            G=np.stack([L[0]*R[0],L[2]*R[2],X*R[2]+L[2]*Z,X*Z],axis=-1)
            Y[:,k,:,il,:]=np.einsum('ntw,ntj->nwj',q,G.mean(2))/288
    return Y,np.stack(N,axis=1)
def reduce(raw,tmp,mode):
    src=HERE/'strides.npz'
    if mode!='save':
        prev=np.load(src,allow_pickle=False)
        dig=json.loads((HERE/'stride-hashes.json').read_text())
    else:dig={}
    fixed=np.load(HERE/'data.npz',allow_pickle=False)['rows']
    data=[];norm=[]
    for s,L in enumerate((4,6)):
        yi=[];ni=[]
        for i in ([0] if mode=='sample' else range(32)):
            p=path(tmp,L,i)
            z=sha256(p.read_bytes()).hexdigest()
            if mode!='save':assert z==dig[p.name]
            else:dig[p.name]=z
            h=np.fromfile(p,dtype='<f8').reshape(96,2,288,3,2)
            assert np.isfinite(h).all() and np.max(abs(h.sum(3)))<1e-12
            w,x=read(raw,L,i)
            a,b=compose(w,x,h)
            assert np.max(abs(a[:,0,:,:,0]-fixed[s,i,:,2,:,:,0]))<1e-13
            if mode!='save':
                assert np.array_equal(a,prev['rows'][s,i]) and np.array_equal(b,prev['norms'][s,i])
            yi.append(a);ni.append(b)
        data.append(yi);norm.append(ni)
    if mode=='save':
        with src.open('xb') as f:np.savez_compressed(f,rows=data,norms=norm)
        (HERE/'stride-hashes.json').write_text(json.dumps(dig,indent=2,sort_keys=True)+'\n')
    print('Conditioned at 4 and 8 moves',mode,len(yi)*2,sha256(src.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('target',type=Path)
    p.add_argument('--mode',choices=['generate','save','full','sample'],default='generate')
    p.add_argument('--raw',type=Path)
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    if a.mode=='generate':
        a.target.mkdir(exist_ok=False)
        generate(a.target,'full',a.jobs)
    else:reduce(a.raw,a.target,a.mode)
