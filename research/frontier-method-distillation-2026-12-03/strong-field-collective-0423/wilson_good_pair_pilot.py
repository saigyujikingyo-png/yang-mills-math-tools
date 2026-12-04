#!/usr/bin/env python3
"""Finite thermal Wilson pilot: diagnostic, no certified mixing or continuum limit."""
import argparse,json
import numpy as np
from scipy.special import ive

def mul(a,b):
    w=a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1)
    v=a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate((w[...,None],v),axis=-1)
def conj(x):
    y=x.copy();y[...,1:]*=-1;return y

def unit(rng,shape):
    x=rng.normal(size=shape);return x/np.linalg.norm(x,axis=-1,keepdims=True)

def heat(h,rng):
    r=np.linalg.norm(h,axis=-1);out=np.empty_like(h);pending=np.arange(len(r))
    while len(pending):
        k=pending;r0=r[k];x=unit(rng,(len(k),4));small=r0<1
        accept=np.zeros(len(k),dtype=bool)
        accept[small]=rng.random(np.sum(small))<np.exp(r0[small]*(x[small,0]-1))
        big=~small
        if big.any():
            y=rng.gamma(1.5,1/r0[big]);ok=y<2
            ok &= rng.random(len(y))<np.sqrt(np.maximum(0,1-y/2))
            ii=np.where(big)[0];accept[ii]=ok
            y0=np.clip(y,0,2);n=unit(rng,(len(y),3))
            x[ii,0]=1-y0;x[ii,1:]=np.sqrt(y0*(2-y0))[:,None]*n
        ids=k[accept];axis=np.zeros((len(ids),4));axis[:,0]=1
        nz=r[ids]>0;axis[nz]=h[ids[nz]]/r[ids[nz],None]
        out[ids]=mul(axis,x[accept]);pending=k[~accept]
    return out

def staples(U,mu,nu,plus,minus):
    f=mul(mul(U[nu,plus[mu]],conj(U[mu,plus[nu]])),conj(U[nu]))
    b=mul(mul(conj(U[nu,minus[nu][plus[mu]]]),conj(U[mu,minus[nu]])),U[nu,minus[nu]])
    return conj(f)+conj(b)

def plaquette(U,mu,nu,plus):
    return mul(mul(mul(U[mu],U[nu,plus[mu]]),conj(U[mu,plus[nu]])),conj(U[nu]))[...,0]

def sweep(U,beta,plus,minus,colors,rng):
    for mu in rng.permutation(4):
        for parity in rng.permutation(2):
            ids=colors[parity];H=sum(staples(U,mu,nu,plus,minus) for nu in range(4) if nu!=mu)
            U[mu,ids]=heat(beta*H[ids],rng)

def measure(U,beta,L,Nt,origins):
    V=L**3;S=np.arange(V).reshape(L,L,L)
    ps=[np.roll(S,-1,axis=j).reshape(-1) for j in range(3)]
    ms=[np.roll(S,1,axis=j).reshape(-1) for j in range(3)]
    U=U.reshape(4,V,Nt,4);result=[]
    for t0 in origins:
        g=np.zeros((V,4));g[:,0]=1;X=[]
        for dt in [-1,0,1,2]:
            t=(t0+dt)%Nt
            X.append(np.stack([mul(mul(g,U[mu,:,t]),conj(g[ps[mu]])) for mu in range(3)]))
            g=mul(g,U[3,:,t])
        X=np.array(X);x=X[1];y=X[2]
        Sx=np.stack([sum(staples(x,i,j,ps,ms) for j in range(3) if j!=i) for i in range(3)])
        Sy=np.stack([sum(staples(y,i,j,ps,ms) for j in range(3) if j!=i) for i in range(3)])
        A=Sx+X[0];B=Sy+X[3];good=(np.linalg.norm(A,axis=-1)>=4)&(np.linalg.norm(B,axis=-1)>=4)
        ell=np.stack([staples(x,0,2,ps,ms),-staples(x,1,2,ps,ms),staples(x,2,0,ps,ms)-staples(x,2,1,ps,ms)])/np.sqrt(V)
        h=beta*(A+y);r=np.linalg.norm(h,axis=-1);small=r<1e-4
        safe=np.where(small,1,r);u=ive(2,safe)/ive(1,safe)
        vtan=np.where(small,.25,u/safe);vax=np.where(small,.25,1-u*u-3*u/safe)
        ax=np.where(small,0,np.sum(ell*h,axis=-1)/safe)
        vv=vtan*np.sum(ell*ell,axis=-1)+(vax-vtan)*ax*ax
        assert np.min(vv)>-1e-12
        raw=np.sum(plaquette(x,0,2,ps)-plaquette(x,1,2,ps))/np.sqrt(V)
        result.append([raw,raw*raw,float(good.mean()),float(vv.sum()/6),float((vv*good).sum()/6),float(np.mean(np.minimum(np.linalg.norm(A,axis=-1),np.linalg.norm(B,axis=-1))))])
    return np.mean(result,axis=0)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--L',type=int,default=4);ap.add_argument('--Nt',type=int,default=16);ap.add_argument('--burn',type=int,default=80);ap.add_argument('--frames',type=int,default=16);ap.add_argument('--stride',type=int,default=4);ap.add_argument('--chains',type=int,default=4);ap.add_argument('--beta',type=float,nargs='+',default=[2.299188,4,8]);ap.add_argument('--seed-offset',type=int,default=0);a=ap.parse_args()
    assert a.L>=4 and a.Nt>=8 and a.L%2==0 and a.Nt%2==0
    shape=(a.L,a.L,a.L,a.Nt);N=np.prod(shape);grid=np.arange(N).reshape(shape)
    plus=np.array([np.roll(grid,-1,axis=i).reshape(-1) for i in range(4)]);minus=np.array([np.roll(grid,1,axis=i).reshape(-1) for i in range(4)])
    parity=np.indices(shape).sum(axis=0).reshape(-1)%2;colors=[np.where(parity==p)[0] for p in range(2)]
    out=[]
    for bi,beta in enumerate(a.beta):
        rows=[]
        for ci in range(a.chains):
            seed=12040423+a.seed_offset+10000*bi+ci;rng=np.random.default_rng(seed);U=unit(rng,(4,N,4))
            if ci%2==0:U[:]=0;U[...,0]=1
            for _ in range(a.burn):sweep(U,beta,plus,minus,colors,rng)
            data=[];pl=[]
            for fr in range(a.frames):
                for _ in range(a.stride):sweep(U,beta,plus,minus,colors,rng)
                data.append(measure(U,beta,a.L,a.Nt,range(0,a.Nt,4)))
                pl.append(np.mean([plaquette(U,i,j,plus).mean() for i in range(4) for j in range(i+1,4)]))
            v=np.mean(data,axis=0);rows.append(dict(seed=seed,start='cold' if ci%2==0 else 'hot',mean_plaquette=float(np.mean(pl)),mean_raw=float(v[0]),mean_raw_square=float(v[1]),good_fraction=float(v[2]),one_arm_var=float(v[3]),good_one_arm_var=float(v[4]),mean_min_field_over_beta=float(v[5])))
            print(json.dumps(dict(beta=beta,**rows[-1])),flush=True)
            with open('completed-chains.jsonl','a') as ck: ck.write(json.dumps(dict(beta=beta,**rows[-1]))+'\n')
        avg={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ['seed','start']};avg['good_share_of_one_arm_raw_variance']=avg['good_one_arm_var']/avg['one_arm_var'];avg['good_one_arm_over_raw_second_moment']=avg['good_one_arm_var']/avg['mean_raw_square'];out.append(dict(beta=beta,chains=rows,aggregate=avg))
    with open('wilson_good_pair_results.json','w') as f:json.dump(dict(parameters=vars(a),results=out,scope='Finite periodic thermal Wilson floating-point pilot; raw shear only; no rigorous equilibration, statistical coverage, propagated target, continuum or gap. Good-field exterior-measurable in local temporal gauge. Six-color average conditional variance given neighboring slice and true exterior.'),f,indent=2)
if __name__=='__main__':main()
