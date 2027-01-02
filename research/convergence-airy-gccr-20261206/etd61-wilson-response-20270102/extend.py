"""Continuation beyond the matched observation, no Wilson simulation."""
import numpy as np
from itertools import product

def circle(beta,h):
    x = np.array([-1.,1.])
    y = x[:,None]+x
    w = np.array([1.,.91])
    T = np.exp(beta*np.outer(x,x))*np.outer(w,w)
    lam,v = np.linalg.eigh(T)
    lam /= lam[-1]
    P = (v*lam)@v.T
    H = (v*lam**((h-1)/2))@v.T
    assert np.min(H)>0
    delta = np.log(sum(lam**(h-1))/sum(lam**h))
    p = P[:,:,None]*H[:,None,:]*H[None,:,:]/sum(lam**h)
    z,w = np.polynomial.hermite_e.hermegauss(240)
    w /= w.sum()
    def at(t,K):
        # Condition on each output, then sum over true states.
        u = np.sqrt(t)*y[:,:,None]+z
        L = np.exp(-.5*(u[...,None,None]-np.sqrt(t)*y)**2)
        q = L[...,None]*p
        pv = q.sum((-3,-2))
        pv /= pv.sum(-1,keepdims=True)
        q /= q.sum((-3,-2),keepdims=True)
        qa = (q*pv[...,None,None,:]).sum(-1)
        mu = (qa*y).sum((-1,-2))
        muv = (q*y[...,None]).sum((-3,-2))
        B = (q*y[...,None]**2).sum((-3,-2))-muv**2
        C = (qa*y**2).sum((-1,-2))-mu**2
        D = (pv*(muv-mu[...,None])**2).sum(-1)
        Rv = (q*np.outer(x,x)[...,None]).sum((-3,-2))-muv**2/4
        if t>beta+1e-10:
            assert Rv.max()<1e-12 and Rv.min()<-1.e-6
        E = lambda f: (f*w*p.sum(-1)[:,:,None]).sum()
        der = E((pv*B**2).sum(-1)-C**2)
        tail = E(np.maximum(C-K/t,0)**2)
        assert der>=-2*K/t*E(D)-tail-1e-11
        return E(D),der,tail
    nodes,weights = np.polynomial.legendre.leggauss(28)
    def quad(a,b,K):
        return (b-a)/2*weights@np.array([at((a+b+(b-a)*v)/2,K) for v in nodes])
    c=.5
    top=beta*(1+1/h)
    base=beta*c
    for K in (0.,.09,1.1):
        hi=quad(beta,top,K)
        lo=quad(base,beta,K)
        assert hi[0]<=4*delta+1e-11
        a=at(base,K)[0]
        b=at(top,K)[0]
        assert abs(hi[1]+lo[1]-b+a)<1.e-10
        cap=(top/base)**(2*K)*(hi[0]/(top-beta)+hi[2]+lo[2])
        for t in np.linspace(base,beta,9):
            assert at(t,K)[0]<=cap+1.e-10

def blocks():
    rng=np.random.default_rng(6137)
    for n,K in product((3,6,9),(0.,1.,3.,7.)):
        D=rng.normal(size=(4*n,4*n))/np.sqrt(4*n)
        S=D@D.T
        X=np.linalg.qr(rng.normal(size=(4*n,2*n)))[0]
        A=X.T@S@X-.01*np.eye(2*n)
        tail=(np.maximum(np.linalg.eigvalsh(A)-K,0)**2).sum()
        for radius in (0,1,n):
            R=np.abs(np.subtract.outer(np.arange(n),np.arange(n)))<=radius
            blocks=S.reshape(n,4,n,4).transpose(0,2,1,3)
            b=(np.linalg.norm(blocks,ord=2,axis=(-1,-2))*R).sum(1)
            d=np.maximum(b-K,0)
            N=S*np.kron(R,np.ones((4,4)))-np.diag(np.repeat(d,4))
            assert np.linalg.eigvalsh(N)[-1]<=K+1e-10
            cap=(blocks[~R]**2).sum()+4*(d@d)
            assert abs(cap-((S-N)**2).sum())<1e-10
            assert tail<=cap+1e-10
if __name__=="__main__":
    for beta,h in product((.2,.51,.98),(4,8)): circle(beta,h)
    blocks()
    print("EX: 18 extended intervals, 162 propagated points, 36 spatial bounds.")
