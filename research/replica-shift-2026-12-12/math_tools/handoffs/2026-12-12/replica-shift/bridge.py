"""Exact path enumeration of noncommuting insertions and the conditional JS cost."""
from itertools import product
from math import comb
import numpy as np


def verify():
    rng=np.random.default_rng(11059)
    out=[]
    for N in (3,4,6):
        n=3
        X=np.asarray(list(product(range(n),repeat=N)))
        V=rng.integers(1,9,size=(4,n)).astype(float)
        T=V.T@V
        Xp=np.roll(X,-1,axis=1)
        path=T[X,Xp].prod(axis=1)
        Z=np.trace(np.linalg.matrix_power(T,N))
        assert abs(path.sum()/Z-1)<1e-14
        path/=Z
        # A nonlinear label is attached to the full original path.
        probs=.08+.77*((X[:,0]==1)^(X[:,1]==X[:,-1]))+.06*(Xp[:,0]==0)
        labels=np.stack([probs,1-probs],1)
        info=js=schur=0.
        mbounds=[]
        phi=rng.normal(size=(N,n,2))
        phi=np.concatenate([phi,phi[:,:,:1]-2*phi[:,:,1:2]],2)
        for ell in range(2):
            w=path*labels[:,ell]
            py=w.sum()
            w=w/py
            kl=np.sum(w*np.log(w/path))
            info+=py*kl
            kj=0.
            U=np.eye(n)
            dy=np.zeros(3)
            Gy=np.zeros((3,3))
            for j in range(N):
                # Atom z is conditionally drawn with BOTH endpoint weights.
                a,b=X[:,j],Xp[:,j]
                zprob=(V[:,a]*V[:,b]/T[a,b][None,:]).T
                assert np.max(abs(zprob.sum(1)-1))<1e-14
                zw=zprob*w[:,None]
                p=zw.T@np.eye(n)[a]
                q=zw.T@np.eye(n)[b]
                mid=(p+q)/2
                kj+=np.sum(p*np.log(p/mid)+q*np.log(q/mid))/2
                A=V*np.sqrt(p/mid)
                B=V*np.sqrt(q/mid)
                C=A.T@B
                U=U@C
                sv=2*np.linalg.svd(C,compute_uv=False)
                ev=np.linalg.eigvalsh(A@A.T+B@B.T)[::-1]
                assert np.min(ev[:n]-sv)>-1e-10
                assert np.max(A@A.T+B@B.T-2*V@V.T)<1e-10
                dy+=(p-q).sum(0)@phi[j]
                center=mid@phi[j]/mid.sum(1,keepdims=True)
                res=phi[j][None,:,:]-center[:,None,:]
                Gy+=2*np.einsum('zx,zxi,zxj->ij',mid,res,res)
            assert np.trace(U)<=Z*(1+1e-12)
            mbounds.append(float(np.trace(U)/Z))
            assert np.linalg.matrix_rank(Gy)==2
            val=dy@np.linalg.pinv(Gy)@dy
            assert np.linalg.norm(dy-Gy@np.linalg.pinv(Gy)@dy)<1e-11
            assert -1e-12<=val/4<=kj+1e-12<=kl+2e-12
            js+=py*kj
            schur+=py*val/4
        out.append(dict(N=N,atoms=len(X),JS=round(js,12),KL=round(info,12),
                        schur=round(schur,12),max_trace_ratio=round(max(mbounds),12)))
    # The cost of the centered temporal prefix includes all signed entries.
    cases=0
    for N in range(2,42):
        k=np.arange(N)
        d=abs(k[:,None]-k[None,:])
        R=d*(1-d/N)
        a=rng.integers(-5,6,size=(N,3)).astype(float)
        a[-1]=-a[:-1].sum(0)
        G0=rng.integers(-3,4,size=(2,3))
        g=G0.T@G0
        w=np.cumsum(a,axis=0)
        w-=w.mean(0)
        cost=np.trace(w.T@w@g)
        c2=-np.trace(a.T@R@a@g)/2
        assert abs(cost-c2)<1e-8*max(cost,1)
        assert abs(cost-np.sum((w@G0.T)**2))<1e-8
        cases+=1
    return dict(circles=out,time_tables=cases)
