"""Gaussian variance-change controls, unrelated to production trajectories."""
from math import exp,log,log1p,sqrt
import numpy as np

def logN(n,r,q):
    return -n/(2*q)*(log(r)+(q-1)*log1p(-(r-1)/(q-1)))


def check(q,r):
    s,w = np.polynomial.hermite_e.hermegauss(124)
    w /= w.sum()
    p = q/(q-1)
    ll = -.5*log(r)+(1-1/r)*s*s/2
    assert abs(log(w@np.exp(p*ll))/p-logN(1,r,q))<5e-11
    y = np.array([-1.1,0.,.87])
    prior = np.array([[1.,3.],[4.,1.],[1.,7.]])/17
    u = y[:,None]+sqrt(r)*s
    law = prior[:,None,:]*w[None,:,None]
    def posterior(v):
        f = np.exp(-.5*(u[:,:,None]-y)**2/v)@prior
        return f/f.sum(-1,keepdims=True)
    pred,old = posterior(r),posterior(1)
    tr = (prior/prior.sum(1,keepdims=True))[:,None,:]
    J = np.log(tr/pred)
    Z = np.log(pred/old)
    star = np.log(tr/old)
    E = lambda A: (A*law).sum()
    assert abs(E(J)+E(Z)-E(star))<1e-11
    assert E(Z)>=-1e-10 and E(J)>=-1e-10
    assert E(J*J)<=2*E(star.clip(min=0)**2)+4*E(star)+1e-11
    # A general prior uses its own excess exponential moment.
    u = y[:,None]+s
    base = np.log(tr/posterior(1))
    eta = E(np.exp(base/5))-1
    for k in (1,2):
        from math import factorial
        B = exp(logN(1,r,q))*(5**(k*q)*factorial(k*q)*eta)**(1/q)
        assert E(star.clip(min=0)**k) <= B+1e-9


if __name__ == "__main__":
    for q in (2,3,5,9):
        for r in (1.,1.1,1.2,1.42):
            check(q,r)
    for c,q in ((1.95,2),(2.6,3),(3.5,9),(3.8,21)):
        zeta = 1/q-c/(4*(q-1))
        assert zeta>0
        for h in (64,128,256,512,1024):
            n = 12*h**3
            r = 1+sqrt(c*log(h)/n)
            assert abs(logN(n,r,q)/log(h)-1/q+zeta)<.001
    print("HB: 16 variance and conditional-KL checks, 20 positive-rate controls.")

