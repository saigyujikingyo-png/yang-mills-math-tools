"""Measured gradients tangent to all spatial face values. Only old outer trajectories."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess,tempfile,sys,json
import numpy as np
from collect import original,here,prior,pools
from fibre import layout,loop
dump=r'''
void fibre_dump(const Field& f,int i,int a,int off){
    for(int k=0;k<8;k++){
        int t=off+4*((7*k+11*a+i)%56),site=(13*k+17*a+i)%64;
        for(int z=0;z<4;z++)for(int y=0;y<4;y++)for(int x=0;x<4;x++)
            for(int d=0;d<3;d++){
                auto v=net::link(f,t,step(step(step(site,0,x),1,y),2,z),d);
                std::cout.write((const char*)&v,sizeof(v));
            }
        for(int x=0;x<2;x++)for(int y=0;y<3;y++)for(int sign:{-1,1}){
            auto v=net::electric(f,t,step(step(site,0,x),1,y),2,sign);
            std::cout.write((const char*)&v,sizeof(v));
        }
        for(int j:{1,2})for(int s:{-1,1}){
            int h=(t+s*j+N)%N;
            auto b=[&](int move){
                auto q=step(site,0,move);
                return dot(net::link(f,h,q,2),net::staple(f,h,q,2,1,1));
            };
            double v=b(1)-b(-1);std::cout.write((const char*)&v,sizeof(v));
        }
    }
}
'''
def build(stage):
    s=(original/'circle.cpp').read_text()
    s=s.replace('void run(int i,int mode){','#include "net.hpp"\n'+dump+'\nvoid run(int i,int mode){')
    a=s.index('        Field w=f;');b=s.index('\n    }\n}',a)
    s=s[:a]+'''        int off=(i+a)%4;
        auto raw=std::make_unique<Tape>();
        for(int t=0;t<N;t++)add(f,(*raw)[t],t,1.);
        auto ref=read(*raw,off,0,0);
        std::cout.write((const char*)ref.data(),sizeof(ref));
        fibre_dump(f,i,a,off);'''+s[b:]
    src=stage/'local.cpp';src.write_text(s)
    exe=stage/'local'
    subprocess.run(['g++','-O3','-ffp-contract=off','-std=c++17','-DSIDE=4','-iquote',prior,'-iquote',original,src,'-o',exe],check=True)
    return exe
def mul(x,y):
    a,b,c,d=np.moveaxis(x,-1,0);e,f,g,h=np.moveaxis(y,-1,0)
    return np.stack((a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e),axis=-1)
def adj(x):return x*np.array([1,-1,-1,-1])
active,faces=layout(2,3)
paths=faces+[loop((0,0,0),[1,1,3,-1,-1,-3])]
unit=np.eye(4);one=unit[0]
def ix(edge):
    (x,y,z),d=edge
    return (16*z+4*y+x)*3+d
def jac(f):
    n=len(f);mat=np.zeros((n,18,18))
    for l,path in enumerate(paths):
        q=[f[:,ix(e)] if pos else adj(f[:,ix(e)]) for e,pos in path]
        pre=[one];post=[one]*(len(q)+1)
        for x in q:pre.append(mul(pre[-1],x))
        for i in reversed(range(len(q))):post[i]=mul(q[i],post[i+1])
        for i,(e,sign) in enumerate(path):
            if e in active:
                off=3*active.index(e)
                for j,t in enumerate(unit[1:]):
                    dp=mul(q[i],t) if sign else -mul(t,q[i])
                    mat[:,l,off+j]+=mul(mul(pre[i],dp),post[i+1])[:,0]
    return mat
def data(x):
    x=x.reshape(-1,820);n=len(x)
    f=x[:,:768].reshape(n,192,4);el=x[:,768:816].reshape(n,6,2,4)
    v=x[:,816:].reshape(n,2,2)
    mat=jac(f);B=mat[:,:17];R=mat[:,17]
    _,sv,V=np.linalg.svd(B,full_matrices=True)
    direction=V[:,-1]
    assert abs(np.einsum('nkl,nl->nk',B,direction)).max()<1e-11
    a2=np.prod(sv,axis=1)**2
    dR=(R*direction).sum(axis=1)
    D2=a2*dR**2
    assert np.allclose(D2,np.linalg.det(mat)**2,atol=1e-25,rtol=1e-8)
    tangent=np.stack([np.stack([mul(f[:,ix(e)],t) for t in unit[1:]],axis=1) for e in active],axis=1)
    cforce=(tangent*(el[:,:,1]-el[:,:,0])[:,:,None,:]).sum(axis=-1).reshape(n,18)
    current=2.299188/2*a2*dR*(cforce*direction).sum(axis=1)
    waves=v[:,:,1]-v[:,:,0]
    obs=np.stack([D2,current*waves[:,0],current*waves[:,1]],axis=1)
    return np.column_stack((obs,obs/(a2[:,None]+2.**-20),a2)).reshape(-1,8,7).mean(axis=1)
def collect(exe,name):
    base,n,archive,_=pools[name]
    reference=np.load(here.parent/archive,allow_pickle=False)['x'].reshape(n,56,100)
    def get(i):
        out=np.frombuffer(subprocess.check_output(['nice','-n','12',exe,str(base+i),'1']),dtype='=f8').reshape(56,-1)
        assert out[:,:20].tobytes()==reference[i,:,:20].tobytes()
        return data(out[:,20:])
    return get,n
def run(jobs,spot=False):
    with tempfile.TemporaryDirectory() as tmp,ThreadPoolExecutor(jobs) as pool:
        exe=build(Path(tmp))
        for name in pools:
            get,n=collect(exe,name)
            x=np.stack(list(pool.map(get,range(1 if spot else n))))
            dest=here/(name+'-local.npz')
            if dest.exists():
                assert np.allclose(x,np.load(dest,allow_pickle=False)['x'][:len(x)],rtol=2e-11,atol=1e-24)
            elif spot:raise FileNotFoundError(dest)
            else:np.savez_compressed(dest,x=x)
            print(name,len(x),flush=True)
def report():
    out={}
    for name in pools:
        x=np.load(here/(name+'-local.npz'),allow_pickle=False)['x'].mean(axis=1)
        full=np.c_[x,x[:,2]-13*x[:,1]/256,x[:,5]-13*x[:,4]/256]
        out[name]={'chains':len(x),'mean':full.mean(axis=0).tolist(),'se':(full.std(axis=0,ddof=1)/len(x)**.5).tolist(),
                   'cross_response_covariance_of_mean':(np.cov(full[:,[1,2,4,5]].T)/len(x)).tolist()}
    return out
if __name__=='__main__':
    if len(sys.argv)>1:run(int(sys.argv[1]),'--spot' in sys.argv)
    else:print(json.dumps(report(),sort_keys=True,indent=2))
