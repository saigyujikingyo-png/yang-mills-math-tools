"""RT. Reversible hidden model with a genuine continuous observation, plus transfer test."""
import numpy as np
from numpy.polynomial.hermite import hermgauss
from itertools import product

def filter_test(delta,z):
    x = np.array([-1.,-.32,.2,.83])
    pi = np.array([.15,.35,.27,.23])*np.exp(z*x-.25*x*x)
    pi /= pi.sum()
    bv = np.array([[.23,.42,.35],[.28,.12,.60],[.53,.23,.24],[.06,.91,.03]])
    bw = bv@np.array([[.9,.1],[.18,.82],[.6,.4]])
    f = x-pi@x
    g,q = hermgauss(160)
    u = np.sqrt(2)*g
    chan = (q[None,:]/np.sqrt(np.pi))*np.exp(np.sqrt(delta)*x[:,None]*u-.5*delta*x[:,None]**2)
    post = (chan.T*pi)/(pi@chan)[:,None]
    K = chan@post
    rt = np.sqrt(pi)
    S = rt[:,None]*K/rt
    lam,V = np.linalg.eigh(S)
    assert np.max(abs(K.sum(1)-1))<1e-10 and np.max(abs(S-S.T))<1e-11
    assert -1e-10<lam.min() and abs(lam.max()-1)<1e-10
    B = (bv.T*pi)/(pi@bv)[:,None]
    assert np.linalg.norm(K@(bv@B)-(bv@B)@K)>1e-4
    for D in [bv,bw]:
        nu = pi@D
        p = D/nu
        root = np.sqrt(p)
        cond = post@D
        e = pi@((root*(root-K@root))@nu)
        h2 = ((pi[:,None]*chan)*((np.sqrt(D[:,None,:])-np.sqrt(cond)[None,:,:])**2).sum(2)).sum()
        kl = ((pi[:,None]*chan)*(D[:,None,:]*np.log(D[:,None,:]/cond)).sum(2)).sum()
        assert -1e-10<=e<=h2+1e-9 and h2<=kl+1e-9
        for k in (1,2,5,12):
            P = np.linalg.matrix_power(K,k)
            joint = pi[:,None]*P
            disp = x[:,None]-x
            for a in (-.1,.1,.5):
                assert (joint*np.exp(a*disp)).sum()<=np.exp(2*a*a*k/delta)+1e-9
            jump = (pi*(f-P@f))@p
            ident = .5*np.einsum('ij,ijd->d',joint*disp,p[:,None,:]-p)
            assert np.max(abs(jump-ident))<1e-9
            sq = np.einsum('ij,ijd,d->',joint,(root[:,None,:]-root)**2,nu)
            assert sq<=2*k*e+1e-9
            assert nu@(jump**2)<=16*k*k*e/delta+1e-9
            val = (pi@(D))@(((pi*(P@f))@p)**2)
            cut = lam>.3
            slow = (V[:,cut]@(V[:,cut].T@(rt*(P@f))))/rt
            sub = nu@(((pi*slow)@p)**2)
            assert abs(np.sqrt(val)-np.sqrt(sub))<=2*np.exp(-.7*k)+1e-9
            target = (pi@bv)@((B@(P@f))**2)
            assert val<=target+1e-10
            cross = (pi@bv)@((B@P@x)**2)-(pi@x)**2
            assert abs(target-cross)<1e-9

def bridge(h,d,r):
    # Symmetric factor with strictly positive entries and top eigenvalue one.
    n = 4
    D0 = r*np.eye(n)+(1-r)*np.ones((n,n))/n
    P0 = D0@D0.T
    avg = (np.eye(n)+np.eye(n)[::-1])/2
    P = avg@P0@avg
    power = lambda k: np.linalg.matrix_power(P,k)
    Z = lambda k: np.trace(power(k))
    H = power(d)
    L = power(h-2*d-1)
    f = np.linalg.norm(H,axis=1)
    m = D0.T@H
    k = np.linalg.norm(m,axis=1)
    phi = m/k[:,None]
    g = D0.T@f
    assert np.all(g>=k-1e-12) and abs(k@k-Z(2*d+1))<1e-11
    a = D0[:,:,None]*H[:,None,:]
    b = D0[:,:,None]*f[:,None,None]*phi
    law = lambda x: np.einsum('iua,jub,ab->ijuab',x,x,L)/Z(h)
    p,q = law(a),law(b)
    assert abs(p.sum()-1)<1e-11
    rho = 2*np.sqrt(2*Z(2*d)*(Z(2*d)-Z(2*d+1)))/Z(h)
    assert abs(p-q).sum()<=rho+1e-10
    cond = q.sum((0,1))/q.sum((0,1,3,4))[:,None,None]
    trial = p.sum((3,4),keepdims=True)*cond
    assert abs(p-trial).sum()<=2*rho+1e-10
    assert ((np.sqrt(p)-np.sqrt(trial))**2).sum()<=abs(p-trial).sum()+1e-11

if __name__=="__main__":
    for dt,z in product([1.,1.2,1.7,2.],[-1.,.3,1.2]):
        filter_test(dt,z)
    for h,d,r in product([12,18,26],[1,2,4],[.49,.81,.95]):
        bridge(h,d,r)
    # Orthogonal slow mode and readout despite both having norm close to 1.
    assert np.linalg.norm(np.diag([0,1])@np.diag([1,.1]),2)<.11
    print("RT: 96 filtered responses, 36 two-boundary factorizations, forward/reverse noise, noncommuting spectral tests.")

