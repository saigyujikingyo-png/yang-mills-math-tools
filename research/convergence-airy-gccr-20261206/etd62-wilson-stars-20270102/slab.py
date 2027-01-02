"""SL: finite, asymmetric channel with a genuine nontrivial Gauss projection."""
import numpy as np

def check(rng, h, d, u):
    n=6
    D0=.15+rng.random((n,7))
    # Simultaneous swap of first and last three rows paired with columns.
    swap=np.r_[np.arange(3,6),np.arange(3),6]
    D0=(D0+D0[swap[:n],:][:,swap])/2
    D0/=np.linalg.norm(D0,2)
    D=(D0+D0[swap[:n]])/2
    P=D@D.T
    P0=D0@D0.T
    assert np.linalg.norm(P0-P)>1e-5
    ev,e=np.linalg.eigh(P)
    s=ev>1.e-12
    ev,e=ev[s],e[:,s]
    g=D.T@e/np.sqrt(ev)
    Z=lambda j:sum(ev**j)
    power=lambda j:np.linalg.matrix_power(P,j)
    l=h-2*d-1
    v=l-u
    H=power((l-1)//2)@D
    b=(g*g)@(ev**v)
    f=np.sqrt((e*e)@(ev**u))
    assert np.all(H**2<=f[:,None]**2*b+1e-10)
    J=np.einsum('ax,xy,yb->abxy',power(d),P0,power(d)).reshape(n*n,n*n)
    N=f@power(2*d+1)@f
    Q=np.outer(f,f).reshape(-1,1)*J/N
    nu=b/Z(v)
    cap=N*Z(v)/Z(h)
    r=cap*np.einsum('aw,bw->abw',H/f[:,None],H/f[:,None]).reshape(n*n,-1)/b
    assert abs(Q.sum()-1)<1e-11 and abs(Q.sum(1)@r@nu-1)<1e-11
    assert np.max(r)<=cap+1.e-11 and cap<=Z(u)*Z(v)/Z(h)+1.e-11
    k=np.sqrt(np.diag(power(2*d)))
    NX=k@P0@k
    RV=np.outer(f*f,f*f).ravel()/Z(u)**2
    RX=(np.outer(k,k)*P0).ravel()/NX
    assert abs((Q*Q/np.outer(RV,RX)).sum()-(NX*Z(u)/N)**2)<1e-10
    I=(Q*np.log(Q/np.outer(Q.sum(1),Q.sum(0)))).sum()
    assert I<=2*np.log(NX*Z(u)/N)+1.e-10
    X=rng.normal(size=(n,4))
    Y=(X[None,:,:]+X[:,None,:]).reshape(n*n,4)
    for t in (.05,.6,1.8):
        U=rng.normal(size=4)
        q=Q*np.exp(-.5*((U-np.sqrt(t)*Y)**2).sum(-1))
        q/=q.sum()
        prob=q.sum(1)
        F=q@Y/prob[:,None]
        p=prob@r
        bar=prob@F
        wavg=r.T@(prob[:,None]*F)/p[:,None]
        truth=(p*nu)@wavg/(p@nu)
        A=rng.normal(size=(4,4))
        L=(F-bar)@A
        op=np.linalg.eigvalsh(L.T@(prob[:,None]*L))[-1]
        cost=lambda c:(nu*p)@(((wavg-c)@A)**2).sum(1)
        assert cost(truth)<=cost(bar)+1.e-10
        assert cost(bar)<=(cap-p@nu)*op+1.e-10
        residual=(Y[None,:,:]-F[:,None,:])@A
        local=np.einsum('vx,vxi,vxj->ij',q,residual,residual)
        raw=(Y-bar)@A
        assert np.max(abs(raw.T@(q.sum(0)[:,None]*raw)-local-L.T@(prob[:,None]*L)))<1.e-9

if __name__=="__main__":
    rng=np.random.default_rng(6204)
    for h,d in [(6,1),(8,2),(12,2),(16,4)]:
        for u in (.5,1.,1.25):
            for _ in range(4): check(rng,h,d,u)
    print("SL: 48 projected bridges and thermal envelopes, 144 weighted posterior tests.")
