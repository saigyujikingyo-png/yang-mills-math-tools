"""Finite NS identities, no physical sampling."""
import numpy as np


def check(d, h):
    P = d @ d.T
    w, v = np.linalg.eigh(P)
    om = abs(v[:, -1])
    d = d / np.sqrt(w[-1])
    P = d @ d.T
    H = np.linalg.matrix_power(P, h//2-1) @ d
    K = d.T @ H
    Z = np.sum(K*K)
    Za = np.sum(H*H)
    p0 = Z/Za
    delta = -np.log(p0)
    tol = 2e-11

    pxuv = np.einsum("xu,xv,uv->xuv", d,H,K)/Z
    p = np.einsum("xu,yu,xv,yv->xyuv",d,d,H,H)/Z
    assert np.max(abs(p.sum(1)-pxuv)) < tol
    assert np.max(abs(p * p.sum((0,1))-pxuv[:,None]*pxuv[None,:])) < tol
    cond = lambda a: a/a.sum(-1,keepdims=True)
    L = np.log(cond(p)/cond(p.sum((0,1))))
    c = H @ K.T/(np.linalg.norm(H,axis=1)[:,None]*np.linalg.norm(K,axis=1))
    assert np.sum(pxuv.sum(2)/c) <= np.exp(delta/2)+tol
    assert np.sum(p*L) <= 2*delta+tol
    assert np.sum(p*np.exp(L/5)) <= np.exp(2*delta/5)+tol
    assert np.sum(p*L.clip(min=0)**2) <= 50*np.expm1(2*delta/5)+tol
    assert np.sum(pxuv.sum(2)*c*c) >= p0-tol

    Q = (P*om[None,:]/om[:,None])[:,:,None]*H[:,None,:]**2/Za
    assert abs(Q.sum()-1) < tol
    pp = p.sum(2)
    assert np.max(abs(np.sqrt(Q*Q.transpose(1,0,2))-pp*p0))<tol
    def info(t):
        return np.sum(t*np.log(cond(t)/cond(t.sum((0,1)))))
    q = 1-p0
    binary = -q*np.log(max(q,1e-30))-p0*np.log(p0)
    assert p0*info(pp) <= info(Q)+binary+tol
    psi = H/np.linalg.norm(H,axis=1)[:,None]
    proj = psi[:,:,None]*psi[:,None,:]
    pred = np.einsum("xu,xij->uij",pxuv.sum(2)/pxuv.sum((0,2)),proj)
    risk = np.sum((proj[:,None]-pred[None,:])**2,axis=(2,3))
    b = np.sum(pxuv.sum(2)*risk)
    assert b<= 2*q+tol
    riskQ = np.sum(Q.sum(2)[:,:,None]*cond(p.sum(3))*risk[:,None])
    assert riskQ<=2*p0*b+4*q+tol


def variance():
    z,w = np.polynomial.hermite_e.hermegauss(112)
    w /= w.sum()
    for r in (1.,1.04,1.28,1.52,1.68):
        lr = -np.log(r)/2+(r-1)*z*z/(2*r)
        assert abs(w@np.exp(2*lr)-(1-(r-1)**2)**(-.5)) < 1e-11
        assert abs(w@(lr*np.exp(lr))-(r-1-np.log(r))/2)<1e-12


if __name__ == "__main__":
    rng = np.random.default_rng(608)
    for n in (2,4,7):
        for h in (4,6,8,10):
            for i in range(10):
                check(rng.uniform(.001,.12,(n,n+1))+rng.uniform(.6,1.4)*np.eye(n,n+1),h)
    variance()
    print("NS: 120 finite spectral/overlap/mixture checks and 5 Gaussian variance changes.")

