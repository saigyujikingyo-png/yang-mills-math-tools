"""Synthetic finite transfer tests for (86)–(90), no inference on a Wilson chain."""
from itertools import combinations
from math import sqrt, exp, factorial
import numpy as np


def kl(p,q):
    p,q=np.broadcast_arrays(p,q)
    keep=p>0
    assert np.all(q[keep]>0)
    return float((p[keep]*np.log(p[keep]/q[keep])).sum())


def mi(p):
    return kl(p,p.sum(0)[None,:]*p.sum(1)[:,None])


def eh(x,h):
    return sum(np.prod(x[list(idx)]) for idx in combinations(range(len(x)),h))


def dual(b,al,lamb,mu):
    u=np.zeros_like(b)
    v=np.full_like(b,1+lamb)
    for i in range(60):
        z=(u+v)/2
        ix=z*(4*z*z+2*mu)<lamb*b
        u=np.where(ix,z,u)
        v=np.where(ix,v,z)
    return lamb*al-mu-np.sum(lamb*b*u-mu*u*u-u**4)


def matrix(rng,n,k,sparse=False):
    if sparse:
        return np.eye(k)[np.arange(n)%k]
    z=rng.uniform(.03,1.,(n,k))**2
    return z/z.sum(1)[:,None]


def one(p,C,D,rng,miss):
    # x,c,y,d are the two endpoint variables and their local reports
    P=p[:,None,:,None]*C[:,:,None,None]*D[None,None,:,:]
    cd=P.sum((0,2))
    xc=P.sum((2,3))
    yd=P.sum((0,1))
    x_c=xc/xc.sum(0)
    y_d=yd/yd.sum(0)
    qx=(1-miss)*x_c+miss*matrix(rng,C.shape[1],C.shape[0]).T
    qy=(1-miss)*y_d+miss*matrix(rng,D.shape[1],D.shape[0]).T
    Q=cd[None,:,None,:]*qx[:,:,None,None]*qy[None,None,:,:]
    loss=kl(P,Q)
    scalar=mi(p)-mi(cd)+kl(xc,qx*xc.sum(0))+kl(yd,qy*yd.sum(0))
    assert abs(loss-scalar)<1e-11
    # chain order c,d,x,y
    cx=P.sum(2)
    chain=kl(cx,cd[None,:,:]*qx[:,:,None])+kl(P,cx[:,:,None,:]*qy[None,None,:,:])
    assert abs(chain-loss)<1e-11
    b=np.linalg.svd(np.sqrt(cd),compute_uv=False)
    x=np.linalg.svd(np.sqrt(p),compute_uv=False)
    b=np.pad(b,(0,len(x)-len(b)))
    aff=float(np.sqrt(P*Q).sum())
    al=exp(-loss/2)
    assert al-1e-11<=aff<=x@b+1e-11
    pure=float(np.sum(x**4))
    for j in (2,3,4,7):
        assert np.sum(x**(2*j))<=np.sum(b**(2*j))+1e-11
    for k in range(1,len(x)):
        v=min(1.,float(b[:k]@b[:k]))
        w=max(0.,al*sqrt(v)-sqrt(max(0.,(1-al*al)*(1-v))))**2
        assert x[:k]@x[:k]>=w-1e-11
        assert pure+1e-11>=w*w/k
        h=k+1
        assert eh(x*x,h)<=(1-w)/factorial(k)+1e-11
        assert sqrt(eh(x*x,h))<=sqrt(eh(b*b,h))+sqrt(2*h*(1-min(1.,al))/factorial(k))+1e-10
    for lamb in (.1,1,5,20):
        for mu in (0,.2,1,10):
            assert dual(b,al,lamb,mu)<=pure+1e-11
    return loss,pure,float(sum(b**4))


def run():
    rng=np.random.default_rng(8512)
    count=0
    signs=set()
    for n in (3,4,5,6,7,8):
        for r in (1,2,3):
            for _ in range(6):
                L=rng.uniform(0,1,(n,n))**4
                A=np.linalg.matrix_power(L@L.T+.05*np.eye(n),r)
                p=A**2/np.sum(A**2)
                for miss in (0,.07):
                    for k in (1,2,n):
                        a,b=matrix(rng,n,k),matrix(rng,n,n-1,True)
                        loss,pure,approx=one(p,a,b,rng,miss)
                        count+=1
                        if abs(pure-approx)>1e-8:
                            signs.add(int(approx>pure))
    assert signs=={1}
    # The processed purity can be strictly too large
    for A in (np.array([[2.,1],[1,2]]),):
        p=A**2/np.sum(A**2)
        _,y,t=one(p,np.ones((2,1)),np.ones((2,1)),rng,0)
        assert t>y
    # Interchanging an endpoint kernel with a common coin would violate (86)
    shared=np.eye(2)/2
    assert mi(shared)>mi(np.full((2,2),.25))
    print("prefix losses and spectral dual",count,"coarse-minus-true signs seen",sorted(signs))


if __name__=='__main__':
    run()
