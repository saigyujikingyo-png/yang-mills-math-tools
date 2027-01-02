"""Gaussian quadrature, asymmetric binary side information. No Wilson data."""
from math import exp, log, log1p, sqrt
import numpy as np

g, wt = np.polynomial.hermite_e.hermegauss(152)
wt /= wt.sum()
y = np.array([-1.1, 0., .87])
prior = np.array([[1.,3.],[4.,1.],[1.,7.]])/17
px = prior.sum(1)
cond = (prior/px[:,None])[:,None,:]
law = px[:,None]*wt
def E(x): return (law*x).sum()
def logN(n,r,q):
    return -n/(2*q)*(log(r)+(q-1)*log1p(-(r-1)/(q-1)))

def channel(t, r=1.):
    u = sqrt(t)*y[:,None]+g
    def pred(b):
        weights = np.exp(-.5*b*(u[:,:,None]-sqrt(t)*y)**2)
        return (weights@prior)/(weights@px)[:,:,None]
    p = pred(1.)
    ww = np.exp(-.5*(u[:,:,None]-sqrt(t)*y)**2)
    full = (ww@(prior*y[:,None]))/(ww@prior)
    left = (ww@(px*y))/(ww@px)
    M = E(np.sum(cond*(full-left[:,:,None])**2,axis=2))
    K = np.sum(cond*np.log(cond/p),axis=2)
    return E(K), K, M, p, pred(r)

def check(t):
    D,K,M,_,_ = channel(t)
    assert K.min()>-2e-14
    assert abs(E(K*(g*g-1))-t*M)<1e-10
    step = 1.e-5
    assert abs(M+(channel(t+step)[0]-channel(t-step)[0])/step)<1e-8
    B = E((K/D)*np.log(np.maximum(K/D,1.e-300)))
    assert 0<=B<=log(E(K*K)/D**2)
    assert t*M<=2*D*(sqrt(B)+B)
    d = 1.05*D
    b = log(exp(2)+E(K*K)/d**2)
    assert D*(sqrt(B)+B)<=d*(sqrt(b)+b)

def change(q,r):
    t=1.0/r
    _,_,_,p,old = channel(t,r)
    _,K0,_,p0,_ = channel(1.)
    Z = np.log(p/old)
    J = np.log(cond/p)
    Jstar = np.log(cond/old)
    Kstar = np.sum(cond*Jstar,axis=2)
    W = lambda f:E(np.sum(cond*f,axis=2))
    assert abs(W(J)+W(Z)-E(Kstar))<1e-11
    assert W(np.minimum(0,Z)**2)<=2*W(Z)+1e-11
    N = exp(logN(1,r,q))
    a = q/(q-1)
    assert abs((wt@np.exp(a*(-log(r)+(1-1/r)*g*g)/2))**(1/a)-N)<1e-10
    assert K0.min()>-2e-14
    d = N*E(K0.clip(min=0)**q)**(1/q)
    assert W(J)<=E(Kstar)+1e-11<=d+2e-9
    high = N*W(np.log(cond/p0).clip(min=0)**(2*q))**(1/q)
    # Truncated positive powers are not analytic. Verify Holder by direct
    # variable change on the same base quadrature as well.
    lr = np.exp((-log(r)+(1-1/r)*g*g)/2)
    assert W(np.log(cond/p0).clip(min=0)**2*lr[None,:,None]) <= high+1e-10
    assert E((cond*J).sum(-1)**2)<=2*W(Jstar.clip(min=0)**2)+4*d+1e-10

if __name__ == "__main__":
    for t in (.03,.1,.3,.6,.95,1.,1.3,1.8): check(t)
    for q in (1.5,2.,2.75,4.3):
        for r in (1.,1.05,1.14,1.21): change(q,r)
    for c in (.05,.33,.9,1.,1.95,2.6,3.5,3.8):
        q = 1/(1-sqrt(c)/2)
        zeta = (1-sqrt(c)/2)**2
        assert abs(1/q-c/(4*(q-1))-zeta)<1e-14
        for h in (64,128,256,512,1024):
            n = 12*(4*h)**3
            r = 1+sqrt(c*log(h)/n)
            assert abs(logN(n,r,q)/log(h)-1/q+zeta)<.001
    print("KT: 8 derivative and entropy identities, 16 variance changes, 40 real-order band checks.")
