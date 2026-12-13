"""Exploration, never part of the certificate. Run with --output FILE."""
from math import comb
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import matrix_check as verify


def solve(p,c,k,M,mode):
    N=2**k
    z=k+1
    weights=np.array([comb(k,i) for i in range(z)],float)
    C=np.array(verify.characters(k),float)/N
    a,b,h,n,g,d,e,S=np.eye(8*z+1)[:-1].reshape((8,z,-1))
    tau=np.eye(8*z+1)[-1]
    H=-C@h-n
    W=C@(a-b+2*d-M*g)
    obj=N*(weights*p)@S-c*tau/2-weights@e
    lower=np.zeros(8*z+1)
    upper=np.full(8*z+1,20.)
    lower[5*z:6*z]=-20
    lower[7*z:8*z]=-100
    upper[7*z:8*z]=100.
    if mode==0:
        lower[2*z:7*z]=upper[2*z:7*z]=0.
    rows=[weights@a]
    targets=[1.]
    seen=set()
    def constraint(v):
        scale=max(abs(v))
        if scale==0:
            return
        frozen=(v/scale).round(13).tobytes()
        if frozen not in seen:
            rows.append(v/scale)
            targets.append(0.)
            seen.add(frozen)
    def cut(i,t):
        constraint(S[i]-t*W[i]/np.sqrt(p[i])+np.log(t)*tau-(1-t*t)*H[i])
    for i in range(z):
        constraint(2*H[i]-tau)
        for u in np.arange(.05,1.01,.05):
            cut(i,min(1.,u))
        for u in np.arange(-1.0,1.01,.25):
            constraint(2*u*d[i]-e[i]-u*u*g[i])
    ix=np.arange(N)
    wt=np.array([int(i).bit_count() for i in ix])
    dist=wt[ix[:,None]^ix[None,:]]
    G=(C@g)[dist]-2*np.eye(N)[:,:,None]*H[wt][:,None,:]
    for j in range(N):
        constraint(-G[j,j])
    best=(-np.inf,None)
    for j in range(150):
        opt=linprog(-obj,A_ub=np.array(rows),b_ub=np.array(targets),
                    bounds=np.stack([lower,upper],axis=1),method='highs',
                    options={'primal_feasibility_tolerance':2.e-9,
                             'dual_feasibility_tolerance':2.e-9})
        if not opt.success:
            if best[1] is not None:
                break
            raise ArithmeticError(opt.message)
        y=opt.x
        newcuts=len(rows)
        ev,vec=np.linalg.eigh(G@y)
        for val,f in zip(ev,vec.T):
            if val<-1.e-10:
                constraint(-np.einsum('i,j,ijk->k',f,f,G))
        loss=max(0.,-float(min(ev)))
        cand=list(y[:6*z])+[y[-1]]
        assert y[-1]>0
        for i in range(z):
            vg=max(0.,g[i]@y)+1.e-11
            vd=d[i]@y
            arg=vd/vg
            loss+=max(0.,vd*arg-e[i]@y)*weights[i]
            constraint(2*arg*d[i]-arg*arg*g[i]-e[i])
            v=W[i]@y/np.sqrt(p[i])
            l=0.
            u=1.
            for _ in range(55):
                x=(l+u)/2
                if v*x-y[-1]-2*(H[i]@y)*x*x>0:
                    u=x
                else:
                    l=x
            x=(l+u)/2
            val=v*x-y[-1]*np.log(x)+(H[i]@y)*(1-x*x)
            loss+=max(0.,S[i]@y-val)*N*weights[i]*p[i]
            cut(i,x)
        if -opt.fun-loss>best[0]:
            best=(-opt.fun-loss,cand)
        if loss<1.e-8 or len(rows)==newcuts:
            break
    return best


def search(case):
    p0,c=verify.source(*case)
    p=np.array(list(map(float,p0)))
    modes=[]
    for mode in (0,1):
        lo,hi=0.,1.
        for _ in range(1 if mode==0 else 22):
            M=(lo+hi)/2 if mode else 1.
            val,candidate=solve(p,float(c),case[0],M,mode)
            trial=[round(v*verify.SCALE) for v in candidate]+[round(M*verify.SCALE)]
            for i in range(5*(case[0]+1)):
                trial[i]=max(trial[i],0)
            try:
                exact=verify.certify(*case,trial)['l_lower']/verify.SCALE
            except ArithmeticError:
                exact=0.
            except AssertionError:
                exact=0.
            if not mode or exact>=M-2.e-11:
                params=trial
                lo=M
            else:
                hi=M
        print(*case,mode,verify.certify(*case,params)['l_lower'],flush=True)
        modes.append(params)
    return modes


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    data={f'{k}-{b}':search((k,b)) for k,b in verify.CASES}
    Path(args.output).write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
