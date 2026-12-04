"""Integrate the fixed nonlinear observable on the same four-step half arcs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import subprocess,tempfile,sys,json
import nonlinear as raw
from collect import original,here,prior,pools
cpp=r'''
namespace conditional_current {
struct Site {
    int t=0,i=0;
    std::array<Q,12> electric{};
    double future[2][2]{};
    Q same[2][6]{};
};
using Sites=std::array<Site,8>;
void start(Sites& sites,const Field& f,int i,int a,int off){
    for(int k=0;k<8;k++){
        auto& q=sites[k];
        q.t=off+4*((7*k+11*a+i)%56);q.i=(13*k+17*a+i)%64;
        for(int z=0;z<4;z++)for(int y=0;y<4;y++)for(int x=0;x<4;x++)for(int d=0;d<3;d++){
            auto u=net::link(f,q.t,step(step(step(q.i,0,x),1,y),2,z),d);
            std::cout.write((const char*)&u,sizeof(u));
        }
    }
}
void update(Sites& sites,const Field& f,double weight){
    for(auto& q:sites) for(int r=0;r<2;r++){
        int s=2*r-1;double v[2];
        for(int j=0;j<2;j++){
            int t=(q.t+s*(j+1)+N)%N;
            auto face=[&](int move){
                int i=step(q.i,0,move);return dot(net::link(f,t,i,2),net::staple(f,t,i,2,1,1));
            };
            v[j]=face(1)-face(-1);q.future[r][j]+=weight*v[j];
        }
        for(int x=0;x<2;x++)for(int y=0;y<3;y++){
            int e=3*x+y;auto h=net::electric(f,q.t,step(step(q.i,0,x),1,y),2,s);
            net::ax(q.electric[6*r+e],weight,h);
            for(int j=0;j<2;j++)net::ax(q.same[j][e],v[j]*weight,h);
        }
    }
}
void finish(Sites& sites){
    for(auto& q:sites)for(int j=0;j<2;j++)for(int e=0;e<6;e++){
        auto f=q.same[j][e];
        for(int r=0;r<2;r++)net::ax(f,-q.future[1-r][j],q.electric[6*r+e]);
        std::cout.write((const char*)&f,sizeof(f));
    }
}
}
'''
def build(stage):
    s=(original/'circle.cpp').read_text()
    for a,b in [('void run(int i,int mode){','#include "net.hpp"\n'+cpp+'\nvoid run(int i,int mode){'),
                ('        auto storage=','        conditional_current::Sites sites{};conditional_current::start(sites,f,i,a,off);\n        auto storage='),
                ('            dump();','            dump();\n            conditional_current::update(sites,w,1./inner);'),
                ('        for(auto& dat:','        conditional_current::finish(sites);\n        for(auto& dat:')]:
        assert s.count(a)==1;s=s.replace(a,b)
    src=stage/'nested.cpp';src.write_text(s);exe=stage/'nested'
    subprocess.run(['g++','-O3','-ffp-contract=off','-std=c++17','-DSIDE=4','-iquote',prior,'-iquote',original,src,'-o',exe],check=True)
    return exe
def collect(exe,name,i,reference,oldraw):
    first,_,_,_=pools[name]
    x=np.frombuffer(subprocess.check_output(['nice','-n','12',exe,str(first+i),'1']),dtype='=f8').reshape(56,-1)
    assert x[:,-100:].tobytes()==reference[i].tobytes()
    f=x[:,:8*768].reshape(-1,192,4)
    h=x[:,8*768:-100].reshape(-1,2,6,4)
    jac=raw.jac(f)
    _,sv,V=np.linalg.svd(jac[:,:17],full_matrices=True)
    a2=np.prod(sv,axis=1)**2;d=V[:,-1]
    dr=(jac[:,17]*d).sum(axis=1)
    old=(a2*dr**2).reshape(56,8).mean(axis=1)
    assert np.allclose(old,oldraw[i,:,0],rtol=2e-11,atol=1e-26)
    tang=np.stack([np.stack([raw.mul(f[:,raw.ix(e)],t) for t in raw.unit[1:]],axis=1) for e in raw.active],axis=1)
    grad=np.einsum('necv,njev->njec',tang,h).reshape(-1,2,18)
    val=2.299188/2*(a2*dr)[:,None]*(d[:,None,:]*grad).sum(axis=-1)
    return np.c_[val,val/(a2[:,None]+2.**-20)].reshape(56,8,4).mean(axis=1)
def run(jobs,spot=False):
    with tempfile.TemporaryDirectory() as tmp,ThreadPoolExecutor(jobs) as pool:
        exe=build(Path(tmp))
        for name,(_,n,archive,_) in pools.items():
            ref=np.load(here.parent/archive,allow_pickle=False)['x'];previous=np.load(here/(name+'-local.npz'),allow_pickle=False)['x']
            v=np.stack(list(pool.map(lambda i:collect(exe,name,i,ref,previous),range(1 if spot else n))))
            dest=here/(name+'-nested.npz')
            if dest.exists():assert np.allclose(v,np.load(dest,allow_pickle=False)['x'][:len(v)],rtol=3e-11,atol=1e-23)
            elif spot:raise FileNotFoundError(dest)
            else:np.savez_compressed(dest,x=v)
            print(name,len(v),flush=True)
def report():
    out={}
    for name in pools:
        a=np.load(here/(name+'-nested.npz'),allow_pickle=False)['x'].mean(axis=1)
        b=np.load(here/(name+'-local.npz'),allow_pickle=False)['x'].mean(axis=1)[:,[1,2,4,5]]
        def stat(v):
            v=np.c_[v,v[:,1]-13*v[:,0]/256,v[:,3]-13*v[:,2]/256]
            return {'mean':v.mean(axis=0).tolist(),'se':(v.std(axis=0,ddof=1)/len(v)**.5).tolist()}
        out[name]={'nested':stat(a),'paired_difference':stat(a-b),
                   'cross_response_covariance_of_mean':(np.cov(a.T)/len(a)).tolist()}
    return out
if __name__=='__main__':
    if len(sys.argv)>1:run(int(sys.argv[1]),'--spot' in sys.argv)
    else:print(json.dumps(report(),indent=2,sort_keys=True))
