"""WT and EH: rational thresholds and finite positive-factor tests."""
from fractions import Fraction as Q
from math import exp, log, factorial
import numpy as np


def mi(p):
    x,y = p.sum(axis=1),p.sum(axis=0)
    mask = p>0
    return np.sum(p[mask]*np.log(p[mask]/np.outer(x,y)[mask]))


def sv4(p):
    a = np.sqrt(p)
    return np.sum((a@a.T)**2)


def entropy(rho):
    p = np.linalg.eigvalsh(rho)
    p = p[p>0]
    return -np.dot(p,np.log(p))


def test(b,j,l):
    p = b@b.T
    p /= np.linalg.eigvalsh(p)[-1]
    power = lambda k: np.linalg.matrix_power(p,k)
    f = lambda k: log(np.trace(power(k)))
    a = power(j//2)*exp(-f(j)/2)
    if l == 1:
        d = b/np.sqrt(np.linalg.eigvalsh(b@b.T)[-1])
        h = d.T@power(j//2-1)*exp(-f(j)/2)
    else:
        d = power(l//2)
        h = power((j-l)//2)*exp(-f(j)/2)
    assert abs(np.linalg.norm(d,2)-1)<2e-12 and np.allclose(d@h,a)
    law = a**2
    x = law.sum(axis=1)
    joint = d*(a@h.T)
    assert np.max(abs(joint.sum(axis=1)-x))<2e-12
    q = joint/x[:,None]
    psi = a/np.sqrt(x[:,None])
    phi = h/np.linalg.norm(h,axis=1)[:,None]
    affinity = psi@phi.T
    delta = f(j-l)-f(j)
    B = 2*f(j//2)-f(j)
    assert delta<=l*B/j+2e-12
    assert (joint/affinity).sum() <= exp(delta/2)+2e-12
    dx = 1-(joint*affinity**2).sum()
    t = 1-((joint.T@psi)**2/joint.sum(axis=0)[:,None]).sum()
    assert max(dx,t) <= 1-exp(-delta)+3e-12
    coarse = q.T@law@q
    holevo = 0.
    for weights in joint.T:
        rho = psi.T@((weights/weights.sum())[:,None]*psi)
        holevo += weights.sum()*entropy(rho)
    assert mi(law)-mi(q.T@law) <= holevo+2e-11
    assert mi(law)-mi(coarse) <= 2*holevo+2e-11
    if 1e-14<dx<=.5:
        assert holevo <= dx*(1+B-2*log(dx))+2e-11
    p0 = sv4(coarse)
    lower = p0*max(0,1-2*t-np.sqrt(max(0,(p0**(-.5)-1)*2*t)))**4
    assert lower-1e-10 <= sv4(law)<=p0+1e-10


def thresholds():
    assert Q("1.00504")**2*Q(".99") > 1
    assert Q(".002219")**2 > Q(".00504")/1024
    assert Q(".99")*(1-Q(1,1024)-Q(".002219"))**4 > Q(".97740")
    assert 1-Q(".023")+Q(".023")**2/2 < Q(".97740")
    # e^.6932>2
    assert sum(Q(".6932")**k/factorial(k) for k in range(10)) > 2
    assert 2*(2+32*Q(".6932"))/65536 < Q(".000738")


def poisson(rng):
    # Check local positive factorization by an independent Taylor sum.
    for beta in (.1,2.299188,7.):
        for _ in range(12):
            x,y = rng.normal(size=(2,4))
            x,y = x/np.linalg.norm(x),y/np.linalg.norm(y)
            rates = [beta/2*(1+s*u)*(1+s*v) for u,v in zip(x,y) for s in (-1,1)]
            assert 3*beta<=sum(rates)<=5*beta
            z = exp(-4*beta)
            for r in rates:
                z *= sum(r**k/factorial(k) for k in range(100))
            assert abs(z/exp(beta*x@y)-1) < 1.e-12


if __name__ == "__main__":
    rng = np.random.default_rng(5801)
    thresholds()
    poisson(rng)
    for n in (2,4,7,11):
        for _ in range(6):
            b = rng.uniform(.001,.1,size=(n,n+2))
            b[:,:n] += np.diag(rng.uniform(.8,1.2,size=n))
            for j,l in ((4,1),(8,2),(8,4),(20,6),(36,1)):
                test(b,j,l)
    print("WT: 120 Gram/thermal controls, 36 Poisson kernels. t<=1/1024 and P0>=.99 imply P1>.97740.")
