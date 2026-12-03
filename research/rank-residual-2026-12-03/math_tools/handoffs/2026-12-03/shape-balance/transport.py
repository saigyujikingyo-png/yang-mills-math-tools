"""Replay the same ordinary 4/8 circles and test transport. No production estimates."""
import argparse,json,tempfile,subprocess as sp
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.special import ive
from rebuild import up,replace

here=Path(__file__).resolve().parent
V=216
beta=2.510363
ids=np.arange(V)
step=np.stack([ids+np.where((ids//d)%6==5,-5*d,d) for d in (1,6,36)],1)
back=np.argsort(step,axis=0)
parity=sum(ids//d%6 for d in (1,6,36))%2
edges=np.arange(3)

def inv(q):return q*np.array([1.,-1.,-1.,-1.])
def mul(x,y):
    a,b,c,d=np.moveaxis(x,-1,0)
    e,f,g,h=np.moveaxis(y,-1,0)
    return np.stack([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e],-1)
def unit(x):
    norm=np.linalg.norm(x,axis=-1,keepdims=True)
    assert norm.min()>1e-14
    return x/norm

def gauge(x,y,jmax=16):
    # Maximize sum_e <X_e,g_i Y_e g_j^-1>. Endpoints only.
    g=np.zeros_like(x[...,0,:]);g[...,0]=1.
    for _ in range(jmax):
        for k in (0,1):
            i=ids[parity==k]
            b=back[i,:];f=step[i,:]
            left=mul(mul(x[...,i,:,:],g[...,f,:]),inv(y[...,i,:,:]))
            right=mul(mul(inv(x[...,b,edges,:]),g[...,b,:]),y[...,b,edges,:])
            g[...,i,:]=unit((left+right).sum(-2))
    return g

def rotated(y,g):return mul(mul(g[...,None,:],y),inv(g[...,step,:]))
def spatial(x):
    return sum(np.sum(mul(x[...,i,:],x[...,step[:,i],j,:])*
                      mul(x[...,j,:],x[...,step[:,j],i,:]),axis=(-1,-2))
               for i in range(3) for j in range(i+1,3))
def cross(a,b,u):
    # Sum the four old/new electric seams, and separately integrate all even temporal links.
    i=ids[parity==0];f=step[i];z=back[i]
    terms=mul(mul(a[...,i,:,:],u[...,f,:]),inv(b[...,i,:,:]))
    terms+=mul(mul(inv(a[...,z,edges,:]),u[...,z,:]),b[...,z,edges,:])
    pin=terms.sum(-2)
    raw=np.sum(u[...,i,:]*pin,axis=(-1,-2))
    second=np.sum(mul(a,u[...,step,:])*mul(u[...,None,:],b),axis=(-1,-2,-3))
    assert abs(raw-second).max()<1e-8
    norm=beta*np.linalg.norm(pin,axis=-1)
    assert norm.min()>1e-12
    logz=norm+np.log(2*ive(1,norm)/norm)
    return np.stack((beta*raw,logz.sum(-1)),axis=-1)

def seams(arr,y):
    x=arr[:,:,:,1:,:];u=arr[:,:,:,0,:]
    mid=len(x[0])//2
    i=np.array([0,mid])
    return (cross(y,x[:,i+1],u[:,i])+cross(x[:,i-1],y,u[:,i-1])).sum(1)
def geodesic(arr,y):
    x=arr[:,:,:,1:,:];u=arr[:,:,:,0,:]
    mid=len(x[0])//2
    z=mul(y,inv(x[:,[0,mid]]))
    d=np.linalg.norm(z[...,1:],axis=-1,keepdims=True)
    assert d.min()>1e-12
    log=z[...,1:]*(np.arctan2(d,z[...,:1])/d)
    def rotate(sign):
        out=[]
        for j in range(2*mid):
            a=j//mid;f=(j%mid)/mid
            l=sign*((1-f)*log[:,a]+f*log[:,1-a])
            h=np.linalg.norm(l,axis=-1,keepdims=True)
            out.append(np.concatenate([np.cos(h),l*np.sinc(h/np.pi)],-1))
        return np.stack(out,axis=1)
    def energy(f):
        return (spatial(f)+np.sum(mul(f,u[...,step,:])*mul(u[...,None,:],np.roll(f,-1,axis=1)),axis=(-1,-2,-3))).sum(1)
    new=mul(rotate(1),x)
    assert abs(new[:,[0,mid]]-y).max()<1e-10
    assert abs(mul(rotate(-1),new)-x).max()<1e-10
    return beta*(energy(new)-energy(x))

def test(short,long):
    x=short[:,[0,2],:,1:,:];y=long[:,[0,4],:,1:,:]
    g=gauge(x,y)
    assert np.max(abs(gauge(y,x)-inv(g)))<1e-10
    y1=rotated(y,g);x1=rotated(x,inv(g))
    assert abs(rotated(y1,inv(g))-y).max()<1e-10
    assert abs(spatial(y1)-spatial(y)).max()<1e-8
    base=seams(short,x)+seams(long,y)
    naive=seams(short,y)+seams(long,x)-base
    moved=seams(short,y1)+seams(long,x1)-base
    # The same change realized directly on the actual temporal links.
    def verify(arr,a,b):
        tmp=arr.copy()
        i=np.array([0,len(arr[0])//2])
        time=tmp[:,:,:,0,:]
        time[:,i]=mul(inv(b),time[:,i])
        time[:,i-1]=mul(time[:,i-1],b)
        return seams(tmp,a)
    assert abs(verify(short,y,g)+verify(long,x,inv(g))-base-moved).max()<1e-7
    def overlap(a,b):return np.sum(a*b,axis=-1).mean(axis=(1,2,3))
    return np.column_stack((overlap(x,y),overlap(x,y1),naive,moved,
                            geodesic(short,y)+geodesic(long,x)))

def replay(jobs):
    old=(up/'frames.csv').read_bytes().splitlines()
    h=(here.parents[3]/'slabs/heatbath.cpp').read_text()
    src=replace((up/'probe.cpp').read_text(),'#include "../../../../slabs/heatbath.cpp"',h)
    src=replace(src,'        circle::record(lat,n);',
        '        circle::record(lat,n);\n        if(t%12==0){auto w=lat.snapshot();std::cerr.write(reinterpret_cast<const char*>(w.data()),w.size()*sizeof(Q));}')
    with tempfile.TemporaryDirectory() as d:
        path=Path(d);f=path/'p.cpp';f.write_text(src)
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',path/'p'],check=True)
        def read(n,i):
            a=sp.run(['nice','-n','13',path/'p',str(n),str(i)],capture_output=True,check=True)
            j=96*((n-4)*16+i)
            assert old[j:j+96]==a.stdout.splitlines()
            return np.frombuffer(a.stderr,dtype=np.float64).reshape(8,n,V,4,4)
        def one(i):
            z=test(read(4,i),read(8,i))
            return np.column_stack((np.full(8,i),np.arange(0,96,12),z))
        with ThreadPoolExecutor(max_workers=max(1,min(3,jobs))) as pool:
            return np.vstack(list(pool.map(one,range(16))))

def report(a):
    assert a.shape==(128,9)
    assert np.array_equal(a[:,0],np.arange(16).repeat(8))
    assert np.array_equal(a[:,1],np.tile(np.arange(0,96,12),16))
    def stats(x):
        return [float('%.9g'%y) for y in [min(x),np.median(x),max(x)]]
    names=['frozen','frozen_even','gauge','gauge_even','interpolated']
    costs={k:stats(v) for k,v in zip(names,a[:,4:].T)}
    return dict(scope='128 archived pairs, exploratory only. No population bound.',sample_pairs=128,
                old_columns_checked=2*16*96*9,order=['min','median','max'],
                overlap_original=stats(a[:,2]),overlap_registered=stats(a[:,3]),
                log10_barker={k:stats(-np.logaddexp(0,-v)/np.log(10)) for k,v in zip(names,a[:,4:].T)},
                log_weight_ratio=costs)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--replay',action='store_true')
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--csv',action='store_true')
    args=p.parse_args()
    a=replay(args.jobs) if args.replay else np.loadtxt(here/'transport.csv',delimiter=',')
    if args.csv:
        import sys
        np.savetxt(sys.stdout,a,fmt='%.11g',delimiter=',')
    else:print(json.dumps(report(a),sort_keys=True,indent=2))
