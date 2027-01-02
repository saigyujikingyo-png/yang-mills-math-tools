"""LW. Scalar bounded analogues with nontrivial Gauss reflection and a real cut."""
import numpy as np
from numpy.polynomial.hermite import hermgauss

def check(beta,h):
    x=np.array([-1.,-.56,-.12,.12,.56,1.])
    wt=np.exp(-beta*x*x/2)
    p0=np.exp(beta*np.outer(x,x))*np.outer(wt,wt)
    p0/=np.linalg.eigvalsh(p0)[-1]
    d0=np.linalg.cholesky(p0)
    assert d0.min()>-1.e-10
    d=(d0+d0[::-1])/2
    p=d@d.T
    assert np.linalg.norm(p-p0)>.05
    ev,u=np.linalg.eigh(p)
    ev,u=ev[-1:-4:-1],u[:,-1:-4:-1]
    assert ev.min()>0 and abs(ev.max()-1)<1.e-12
    v=d.T@u/np.sqrt(ev)
    assert np.linalg.norm(v.T@v-np.eye(3))<1.e-10
    zh=sum(ev**h)
    b=sum(ev**(h-1))/zh
    y=x[:,None]+x
    amp=u*ev**((h-1)/2)
    def hidden(k):
        a=amp[:,:k]@v[:,:k].T
        return p0[:,:,None]*a[:,None,:]*a[None,:,:]/zh
    full=hidden(3)
    assert abs(full.sum()-1)<1.e-10
    nodes,weights=hermgauss(160)
    weights/=np.sqrt(np.pi)
    def value(q,r):
        score=np.divide(r,q,out=np.zeros_like(q),where=q>0)
        action=np.clip(score,-2,2)
        return 2*r*action-q*action**2
    if beta==25.: assert hidden(2).min()<-1.e-6
    for t in [.24*beta,.63*beta,beta] if beta<3 else [.28,.76,1.2]:
        z=np.sqrt(2*t)*nodes
        ker=np.exp(z[:,None,None]*y-t*y*y/2)
        S=1-(z[:,None,None]-t*y)**2/t
        def push(arr,meas):
            return np.einsum("zxy,xyw->zw",arr*ker,meas)
        q,r=push(1,full),push(y,full)
        assert q.min()>0 and abs(weights@q.sum(1)-1)<1.e-9
        a=q.sum(1,keepdims=True)
        ell=np.log(q/(a*full.sum((0,1))))
        true=weights@((r/q-r.sum(1,keepdims=True)/a)**2*q).sum(1)
        assert abs(t*true-weights@(ell*push(S,full)).sum(1))<1.e-7
        for k in (1,2,3):
            tail=sum(ev[k:]**(h-1))/zh
            tau=sum(ev[k:]**h)/zh
            signed=hidden(k)
            assert abs(signed-full).sum()<=2*np.sqrt(b*tail)+1.e-10
            w=v[:,:k]
            def mat(g):
                return np.einsum("zxy,xi,yj->zij",ker*p0*g,amp[:,:k],amp[:,:k])/zh
            A,der=mat(1),mat(y)
            eig,U=np.linalg.eigh(A)
            mass=A.trace(axis1=1,axis2=2)
            assert np.all(eig[:,0]>=-1.e-11*mass)
            if t==beta and k>1:
                assert np.all(abs(eig[:,-2])<1.e-11*mass)
            def read(X):
                return np.einsum("zij,wi,wj->zw",X,w,w)
            qi=np.maximum(read(A),0)
            ri=read(der)
            assert np.allclose(qi,push(1,signed),rtol=1.e-9,atol=1.e-11)
            assert np.allclose(read(mat(S)),push(S,signed),rtol=1.e-9,atol=1.e-11)
            assert weights@((np.sqrt(q)-np.sqrt(qi))**2).sum(1)<=tau+1.e-10
            K=1.25
            marg=(w*w)@(ev[:k]**h)/zh
            li=np.clip(np.log(np.maximum(qi,1.e-280)/(mass[:,None]*marg)),-K,K)
            li[qi==0]=0
            assert weights@(q*(li-np.clip(ell,-K,K))**2).sum(1)<144*K*K*tau+1.e-9
            assert abs(weights@((push(S,full)-read(mat(S)))*li).sum(1))<=2*K*np.sqrt(2*b*tail)+1.e-9
            gain=weights@(value(qi,ri).sum(1)-value(mass,ri.sum(1)))
            assert gain>=-1.e-9 and abs(gain-true)<=64*np.sqrt(b*tail)+1.e-9
            center=ri.sum(1)/mass
            G=der-A*center[:,None,None]
            H=U.transpose(0,2,1)@G@U
            den=eig[:,:,None]+eig[:,None,:]
            sld=np.divide(2*H**2,den,out=np.zeros_like(H),where=den>mass[:,None,None]*1.e-13)
            fisher=weights@sld.sum((1,2))
            assert gain<=fisher+1.e-9
            if k==3 and t==beta:
                assert abs(true-fisher)<1.e-7

if __name__=="__main__":
    for beta in (1.2,2.,25.):
        for h in (4,6,8):
            check(beta,h)
    print("LW: 27 Gaussian cut tests, 81 band/risk/SLD checks, signed truncations and rank-one endpoints.")

