"""Two-dimensional SU(2) test on two radial holonomies, independent forward solver."""
import math, json
import numpy as np
from scipy.special import ive
from scipy.integrate import solve_ivp

def radial(n,neutral,beta=30.,width=8,k=3,h=9):
    theta=np.arange(1,n+1)*np.pi/(n+1)
    x=np.cos(theta)
    w=2*np.sin(theta)**2/(n+1)
    W=np.outer(w,w)
    phi=np.ones((n,n))
    der=np.zeros((n,n))
    phi[:,1]=2*x
    der[:,1]=2
    for j in range(2,n):
        phi[:,j]=2*x*phi[:,j-1]-phi[:,j-2]
        der[:,j]=2*(phi[:,j-1]+x*der[:,j-1])-der[:,j-2]
    d=np.arange(1,n+1)
    weights=(ive(d,beta)/ive(1,beta))**width
    if neutral:weights[d%2==0]=0.
    heat=d[:,None]**2+d[None,:]**2-2
    K,L=[(phi*(weights**a))@phi.T for a in (k,h)]
    z0,zm,z1=[(weights**a).sum() for a in (2*k,k+h,2*h)]
    endpoints=np.array([K*K/z0,L*L/z1,K*L/zm])
    assert np.min(endpoints)>0
    assert np.max(abs(np.sum(W*endpoints,axis=(1,2))-1))<2e-12
    target=math.log(z0*z1/zm**2)
    base=phi.T@(W*endpoints)@phi
    # This tree-reduced example uses no four-dimensional endpoint estimate.
    T=math.log(128)/6
    metric=(1-x*x)[:,None]
    def read(s):
        a=base*np.exp(-s*heat)
        val=phi@a@phi.T
        assert np.min(val)>0
        dx=(der@a@phi.T)/val
        return val,dx
    val,_=read(T)
    kl=-np.sum(W*np.log(val),axis=(1,2))
    minimum=target+2*kl[2]-kl[0]-kl[1]
    def forward(u,c,which):
        s=T-u
        val,dx=read(s)
        m=phi@c[:-4].reshape(n,n)@phi.T
        a,b,r=dx
        v=(a+b if which=='sum' else 2*r if which=='best' else 0.*a)
        X=(m*W)*metric*v
        F=der.T@X@phi
        upd=F+F.T-heat*c[:-4].reshape(n,n)
        E=lambda r:float(np.sum(W*m*metric*r))
        # Symmetric under x,y exchange. Two coordinate contributions are equal.
        observables=[E((a-b)**2),E((v-a-b)**2),E((v-2*r)**2),np.sum(W*m)]
        return np.r_[upd.ravel(),observables]
    out={}
    for name in ('sum','best','zero'):
        init=np.zeros(n*n+4);init[0]=1
        y=solve_ivp(forward,(0,T),init,method='DOP853',args=(name,),rtol=2e-10,atol=3e-13)
        assert y.success
        d,e,slack,mass=y.y[-4:,-1]
        assert abs(mass-T)<1e-9 and abs(d+e-slack-minimum)<4e-9
        if name=='best':
            assert abs(slack)<1e-13 and e>1e-7 and d+kl[0]+kl[1]<target
        if name=='zero':
            assert e>1e-6
            assert bool(d+kl[0]+kl[1]<target)==bool(neutral)
        out[name]=dict(cost=d+e,difference=d,trial_error=e,middle_slack=slack)
    assert out['sum']['cost']>minimum and out['zero']['cost']>out['sum']['cost']
    assert abs(minimum+kl[0]+kl[1]-2*kl[2]-target)<3e-15
    return dict(loss=target,min_cost=minimum,initial_KL=kl.tolist(),trials=out)

def leaves(d):
    if isinstance(d,dict):
        for x in d.values():yield from leaves(x)
    elif isinstance(d,list):yield from d
    else:yield d
def rounded(d):
    if isinstance(d,dict):return {k:rounded(v) for k,v in d.items()}
    if isinstance(d,list):return [rounded(v) for v in d]
    return round(float(d),10)
if __name__=='__main__':
    result={}
    for neutral in (False,True):
        lo=radial(24,neutral)
        hi=radial(32,neutral)
        err=max(abs(x-y) for x,y in zip(leaves(lo),leaves(hi)))
        assert err<1e-10,err
        result['neutral' if neutral else 'ordinary']=rounded(hi)
    print(json.dumps(result,sort_keys=True,indent=2))
