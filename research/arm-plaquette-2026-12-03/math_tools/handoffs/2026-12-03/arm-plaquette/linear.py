"""Fit only the left/right arm norm on the first twelve chains per box. No cut labels enter the fit."""
from pathlib import Path
import argparse,json
import numpy as np
from engine import HERE,CUT,name,read,sha256

J=(1,5,9)
length=15
def cov(x):
    a=x.reshape(-1,6)
    return np.array([a.T@np.roll(x,-j,axis=1).reshape(-1,6)/len(a) for j in range(length+1)])
def direct(j,k):
    d=np.zeros((length,6))
    d[j-1,k]=1;d[j,k]=-1
    d[j-1,3+k]=.5;d[j+1,3+k]=-.5
    return d
def project(covariances,j):
    # Forward indices E_l,M_l. Reflected indices E_{-l-1},M_{-l}.
    i,a=np.indices((length,6)).reshape(2,-1)
    def gram(t):
        lag=t[None,:]-t[:,None]
        ab=covariances[abs(lag),a[:,None],a[None,:]]
        return np.where(lag>=0,ab,ab.T)
    G=.5*(gram(i+1)+gram(-i-1-(a<3)))
    base=direct(j,2).ravel()
    D=[]
    for l in range(j+6):
        for b in (0,3):
            for k in (0,1):
                d=np.zeros((length,6));d[l,b+k]=1;d[l,b+2]=-1;D.append(d.ravel())
    D=np.array(D)
    C=D@G@D.T
    assert np.linalg.eigvalsh(C).min()>1e-9
    coeff=np.linalg.solve(C,-D@G@base)
    coeff=np.rint(65536*coeff)/65536
    ans=(base+coeff@D).reshape(length,6)
    assert np.array_equal(ans.reshape(length,2,3).sum(-1),direct(j,0).reshape(length,2,3).sum(-1))
    return ans
def filters(C):
    # order raw, one-edge average, four-edge, learned null contrasts
    return np.array([[direct(j,k) if k<3 else project(C[:12].mean(axis=0),j) for j in J] for k in range(4)])
def arms(x,f):
    # Treat each frame as its own circle.
    h=np.zeros((2,4,3,*x.shape[:3]))
    for side in range(2):
        for r in range(length):
            for start in (0,3):
                idx=np.arange(288)+(r+1 if side==1 else -r-1-(start==0))
                z=x[:,idx%288,:,start:start+3]
                co=f[:,:,r,start:start+3]
                for k,v in zip(*np.nonzero(np.any(co,axis=2))):
                    h[side,k,v]+=z@co[k,v]
    return h
def rows(w,x,f):
    h=arms(x,f)
    # k denotes a method here. h[0] is reflected. q is kept fixed in both.
    Y=np.empty((96,4,7,3,4))
    for i,b in enumerate((0,1,4)):
        q=.5*(w+np.roll(w,-b,axis=1))
        x0,x1,x2=h[0].transpose(1,0,2,3,4)
        y0,y1,y2=np.roll(h[1].transpose(1,0,2,3,4),-b-1,axis=3)
        z=np.stack([x0*y0,x2*y2,x2*(y1-y0)+y2*(x1-x0),(x1-x0)*(y1-y0)],axis=-1)
        Y[:,:,:,i,:]=np.einsum('ntw,kntj->nkwj',q,z.mean(axis=3))/288
    # Per-frame norms for j=1,5,9, and complete inner products for Pz2.
    norm=np.mean(h*h,axis=(0,4,5)).transpose(2,0,1)
    c=h[:,:,1]-h[:,:,0]
    l=np.stack([h[:,:,2]**2,2*h[:,:,2]*c,c*c],axis=-1).mean(axis=(0,3,4))
    return Y,np.concatenate((norm,l.transpose(1,0,2)),axis=-1)
def replay(tmp,mode='full'):
    source=CUT/'star.npz'
    assert sha256(source.read_bytes()).hexdigest()=='e7e101888a85a717746f8666f6fbb23982420c6ac8637f3bbe006f355de33e9b'
    old=np.load(source,allow_pickle=False)['frames']
    prev=HERE/'data.npz'
    if mode!='save':
        frozen=np.load(prev,allow_pickle=False)
        hashes=json.loads((HERE/'streams.json').read_text())
    else:hashes={}
    coeff=[];grams=[];values=[];diagnostics=[];err=[]
    for side,L in enumerate([4,6]):
        ids=[0] if mode=='sample' else range(32)
        C=np.array([cov(read(tmp,L,i)[1]) for i in ids])
        f=filters(C) if mode!='sample' else frozen['filters'][side]
        coeff.append(f);grams.append(C)
        V=[];R=[]
        for i in ids:
            key=name(tmp,L,i).name
            digest=sha256(name(tmp,L,i).read_bytes()).hexdigest()
            if mode=='save':hashes[key]=digest
            else:assert hashes[key]==digest,(key,digest)
            w,x=read(tmp,L,i)
            y,n=rows(w,x,f)
            ref=old[side,i]
            delta=max(np.max(abs(ref[...,0]-w.mean(axis=1))),np.max(abs(ref[...,1:].reshape(96,7,3,5)[...,1:]-y[:,0])))
            assert delta<5e-13,(L,i,delta)
            if mode!='save':
                for a,b in [(C[i],frozen['grams'][side,i]),(f,frozen['filters'][side]),(y,frozen['rows'][side,i]),(n,frozen['norms'][side,i])]:
                    assert np.array_equal(a,b),(L,i,np.max(abs(a-b)))
            err.append(delta);V.append(y);R.append(n)
        values.append(V);diagnostics.append(R)
        print('side',L,'chains',len(ids),'max upstream raw error',max(err),flush=True)
    if mode=='save':
        with prev.open('xb') as o:np.savez_compressed(o,filters=coeff,grams=grams,rows=values,norms=diagnostics)
        (HERE/'streams.json').write_text(json.dumps(hashes,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('scratch',type=Path)
    p.add_argument('mode',choices=['sample','full','save'])
    x=p.parse_args()
    replay(x.scratch,x.mode)
