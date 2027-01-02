"""BR. Exact sufficient comparison and toy probability identities."""
from fractions import Fraction as Q
from math import isqrt, log
import numpy as np


def low(x):
    n = 10**16
    return Q(isqrt(x.numerator*n*n//x.denominator), n)


def bound(p, d):
    if type(p) is not Q or type(d) is not Q or not Q(1,2) < p <= 1 or not 0 <= d <= 2:
        raise ValueError("need rational p in (1/2,1], d in [0,2]")
    l = (1+low(2*p-1))/2
    h = 1-d/2
    c = h*low(l)-low((1-l)*(1-h*h))-Q(1,10**16)
    return max(Q(0), c)**4


def kl(p,q):
    return np.sum(p*np.log(p/q))


def mi(p):
    return kl(p, np.outer(p.sum(axis=1),p.sum(axis=0)))


def sv(p):
    return np.linalg.svd(np.sqrt(p), compute_uv=False)


def check(p,q):
    nz = q.shape[0]
    z = p.reshape(nz,2,nz,2)
    coarse = z.sum(axis=(1,3))
    x,y = z.sum(axis=(2,3)), z.sum(axis=(0,1))
    x /= x.sum(axis=1,keepdims=True)
    y /= y.sum(axis=1,keepdims=True)
    lifted = (q[:,None,:,None]*x[:,:,None,None]*y[None,None,:,:]).reshape(p.shape)
    assert abs(lifted.sum()-1)<1e-13
    assert np.max(abs(sv(q)-sv(lifted)[:nz])) < 1e-13
    assert sv(lifted)[nz] < 1e-13
    d = kl(p,lifted)
    loss = mi(p)-mi(coarse)
    assert loss >= -1e-13
    assert abs(d-kl(coarse,q)-loss)<1e-13
    assert np.power(sv(p),4).sum() <= np.power(sv(coarse),4).sum()+1e-13
    assert np.arccos(sv(p)[0]) <= np.arccos(sv(q)[0])+np.arccos(np.exp(-d/2))+1e-11


if __name__ == "__main__":
    b = bound(Q(99,100), Q(1,1000))
    assert b > Q(1000,1023)
    assert bound(Q(99,100),Q(2)) == 0
    entropy = -.996*log(.996)-.004*log(.004/1024)
    assert .996**2+.004**2/1024>.99 and entropy>.05
    assert np.sum(sv(np.eye(2)/2)**4)<.501
    rng = np.random.default_rng(157)
    for n in (2,3,4,5):
        for _ in range(25):
            p = np.exp(rng.normal(size=(2*n,2*n)))
            p /= p.sum()
            q = np.exp(rng.normal(size=(n,n)))
            check(p,q/q.sum())
            check(p,p.reshape(n,2,n,2).sum(axis=(1,3)))
    print(f"BR: rational purity > {int(b*10**7)}/10^7, 200 lifts, hidden bit, 1024 rare labels")
