"""BI, FC and RP controls. Finite normalized positive kernels, not Wilson data."""
from itertools import product
from math import exp, log
from fractions import Fraction as Q
import numpy as np


def mi(p):
    x,y = p.sum(axis=1),p.sum(axis=0)
    mask = p>0
    return np.sum(p[mask]*np.log(p[mask]/np.outer(x,y)[mask]))


def alpha(p):
    v = p.sum(axis=0)
    signs = np.array(list(product((0.,1.),repeat=len(v))))
    return ((signs@(p-np.outer(v,v)))*signs).sum(axis=1).max()


def binary(a):
    n = len(a)
    v,u = np.linalg.eigh(a)
    v,u = v[::-1], u[:,::-1]
    probs = v**2
    M = v.sum()
    p = a**2
    x = p.sum(axis=0)
    c = p-np.outer(x,x)
    gram = (u[:,:,None]*u[:,None,:])*np.sqrt(np.outer(v,v))
    H = (gram-x[:,None,None]*np.diag(v)).reshape(n,-1)
    assert np.max(abs(c-H@H.T))<1e-12
    tv = np.sum(abs(c))/2
    al = alpha(p)
    assert 1-np.linalg.norm(v,ord=4) <= tv+1e-12
    assert tv <= np.sqrt(max(0,al*(M**2-1)))+1e-12
    assert probs[1]/(2+np.sqrt(2))**2<=al+1e-12
    # Conditional mean on a partition, evaluated in probability weights x.
    group = np.eye(2)[np.arange(n)%2]
    project = group@((group.T@H)/(group.T@x)[:,None])
    residual = np.linalg.norm(H-x[:,None]*project,axis=1).sum()
    assert np.sqrt(al)<=np.sqrt(alpha(group.T@p@group))+residual/2+2e-12
    # Finite prototype table; evaluate actual coding losses.
    psi = a/np.sqrt(x[:,None])
    proto = np.array([0,n-1])
    sim = psi@psi[proto].T
    q = np.eye(2)[sim.argmax(axis=1)]
    dx = 1-x@(sim.max(axis=1)**2)
    var = 1-((q.T@(x[:,None]*psi))**2/(q.T@x)[:,None]).sum()
    assert var <= 2*dx+1e-11
    residual_mi = mi(p)-mi(q.T@p@q)
    if 1e-13 < dx <= .5:
        assert residual_mi <= 2*dx*(1+2*log(M)-2*log(dx))+1e-10
    for d in range(1,n):
        assert probs[d:].sum()<=M*M/(d+1)+1e-12


def replicas(a):
    law = a**2
    x = law.sum(axis=1)
    kernel = law/x[:,None]
    v = np.linalg.eigvalsh(a)[::-1]
    shape = x[:,None]
    slopes = []
    g = lambda t: np.log1p(t)+t*np.log1p(1/t)
    for k in range(1,6):
        old = mi(shape)
        shape = (shape[:,:,None]*kernel[:,None,:]).reshape(len(x),-1)
        # Conditional samples are independent given the common label X.
        new = mi(shape)
        slopes.append(new-old)
        assert new <= np.sum(g(k*v[1:]**2))+1e-10
        assert new <= 2*np.sqrt(k)*(v.sum()-1/v.sum())+1e-10
        assert k*slopes[-1]<=new+1e-11
        if k<=3:
            q = shape/x[:,None]
            assert mi(law)-mi(q.T@law@q) <= 2*slopes[-1]+1e-10
    assert max(np.diff(slopes))<=1e-10


if __name__ == "__main__":
    rng = np.random.default_rng(5802)
    # 1-exp(-x) >= x/(1+x). RP sample bound checked without a square root.
    assert (Q(23,4023))**2 > Q(".000032")
    assert (4*(Q(11,10)-Q(10,11)))**2 < Q(600001,10**6)
    for n in range(2,9):
        for _ in range(16):
            b = rng.uniform(.05,1,size=(n,n))
            a = b@b.T+.05*np.eye(n)
            a /= np.linalg.norm(a)
            binary(a)
            if n<=4:
                replicas(a)
    print("BI/FC: 112 full event enumerations and prototype tables. RP: 240 slopes, 144 paired records.")
