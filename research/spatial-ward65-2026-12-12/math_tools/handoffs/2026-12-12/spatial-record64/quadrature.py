"""Spatial slice cubature. Exact rational bounds and a finite positive-cycle test."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, ceil, log2
import numpy as np


def bessel(n, r, m=42):
    x = r/2
    part = acc = x**n/factorial(n)
    for j in range(1, m+1):
        part *= x*x/(j*(j+n))
        acc += part
    ratio = x*x/((m+1)*(m+n+1))
    assert ratio < 1
    return acc, acc+part*ratio/(1-ratio)


def loss(n, b, chords, bits=24):
    """Round the bounds upward for readable rational comparisons."""
    if n < 2:
        raise ValueError("The relative tail bound requires n >= 2 (nonzero Haar T_2 moment).")
    r = 6*b
    tail_ratio = r*r/(4*(2*n+1)*(2*n+2))
    assert 0 < tail_ratio < 1
    eps = r*bessel(2*n, r)[1]/bessel(1, r)[0]/(1-tail_ratio)
    assert eps < 1
    def up(x):
        return Q(ceil(10**bits*x), 10**bits)
    # Negative logarithm on [1-eps,1+eps].
    log_price = up(eps/(1-eps))
    return dict(one_link=up(eps), log_price=log_price,
                log_p=8*chords*log_price, log_top=4*chords*log_price)


def hopf(n):
    """Positive spherical rule exact up to degree 2n-1 in exact arithmetic."""
    y, w = np.polynomial.legendre.leggauss((n+1)//2)
    p = (1+y)/2
    i, j, k = np.indices((n, n, 2)).reshape(3, -1)
    a = (2*i+k)*np.pi/n
    b = (2*j+k)*np.pi/n
    u = np.sqrt(p)[:, None]
    v = np.sqrt(1-p)[:, None]
    nodes = np.stack((u*np.cos(a), u*np.sin(a), v*np.cos(b), v*np.sin(b)), -1)
    size = len(a)
    return nodes.reshape(-1, 4), np.repeat(w/(2*size), size)


def design_check(n):
    for i, j in product(range(1-2*n, 2*n), repeat=2):
        if abs(i)+abs(j) < 2*n:
            assert bool(i%n == j%n == 0 and (i+j)%(2*n) == 0) == (i == j == 0)
    assert 2*((n+1)//2)-1 >= n-1
    x,w = hopf(n)
    assert len(w) == 2*n*n*((n+1)//2)
    assert np.all(w > 0) and abs(w.sum()-1.) < 2.e-15
    assert np.max(np.abs(np.linalg.norm(x,axis=1)-1)) < 1.e-15
    v = np.r_[np.eye(4), np.random.default_rng(265).normal(size=(11,4))]
    v /= np.linalg.norm(v,axis=1)[:,None]
    mat = x@v.T
    p0 = np.ones_like(mat)
    p1 = mat
    for degree in range(1,2*n):
        assert np.max(abs(w@p1-(-.5 if degree==2 else 0.))) < 1.e-13
        p0,p1 = p1,2*mat*p1-p0
    return len(w)


def cycle():
    """Sum all paths through four conditional replacements on a small cylinder.

    Slice = two 3-state spins coupled magnetically. The perturbed integration
    weights have the same support. The proof does not need this overlap.
    """
    X = np.array(list(product(range(3), repeat=2)))
    mag = np.array([[2,3,1],[3,4,2],[1,2,3]],dtype=float)
    ele = np.array([[5,1,2],[1,4,1],[2,1,6]],dtype=float)
    T = ele[X[:,None,0],X[None,:,0]]*ele[X[:,None,1],X[None,:,1]]
    r = np.sqrt(mag.ravel())
    T *= np.outer(r,r)
    A = T@T
    P = A*A
    Z = P.sum()
    grid = np.array([.93,1.025,1.045])
    lo,hi = 1.,1.
    def step(f, obs, var):
        nonlocal lo,hi
        idx = X[:,1-var]
        z = np.zeros_like(obs)
        F = np.zeros_like(obs)
        rr = np.zeros_like(f)
        for i in range(3):
            ok = np.flatnonzero(idx==i)
            W = f[ok].copy()
            H = W * grid[X[ok,var],None]
            rat = H.sum(0)/W.sum(0)
            F[ok] = H
            z[ok] = obs[ok].sum(0)*H/H.sum(0)
            rr[ok] = rat
            lo=min(lo,rat.min())
            hi=max(hi,rat.max())
        return F,z,rr
    # Keep both intermediate slices. Conditional on them the same update
    # is applied independently to each endpoint.
    raw = (T[:,:,None]*T[:,None,:]).reshape(9,-1)
    np.testing.assert_allclose(raw@raw.T,P,rtol=2e-14)
    disc, obs, wt = raw.copy(), raw.copy(), raw.copy()
    for var in (0,1):
        disc1,obs1,ratio = step(disc,obs,var)
        _,wt1,_=step(disc,wt*ratio,var)
        disc,obs,wt=disc1,obs1,wt1
    disc,obs,wt = disc@disc.T,obs@obs.T,wt@wt.T
    np.testing.assert_allclose(disc,wt,atol=1e-9,rtol=1e-14)
    g=grid[X].prod(axis=1)
    np.testing.assert_allclose(P*np.outer(g,g),disc,rtol=2e-14)
    C=np.sqrt(obs/Z)
    np.testing.assert_allclose(C,C.T,atol=3e-15)
    assert not np.allclose(obs/Z,disc/disc.sum(),rtol=1e-8,atol=0)
    D=A/np.sqrt(Z)
    for k in (1,2,4,11,27):
        true=np.trace(np.linalg.matrix_power(D,2*k))
        got=np.trace(np.linalg.matrix_power(C,2*k))
        assert (lo/hi)**(2*k*2)*true <= got <= (hi/lo)**(2*k*2)*true
    return [round(float(np.trace(np.linalg.matrix_power(A0,4))),10) for A0 in (D,C)]


def verify():
    rows=[]
    for n in (16,18,20):
        m=design_check(n)
        for b in (Q('2.299188'),Q('2.510363')):
            out=loss(n,b,3457)
            cap={16:Q(3,10**7),18:Q(6,10**10),20:Q(71,10**14)}[n]
            assert out['log_p'] < cap
            if n==20 and b==Q('2.299188'):
                assert out['log_p'] < Q(53,10**15)
            rows.append({'n':n,'beta':str(b),'nodes':m,'bits_per_slice':3457*ceil(log2(m)),
                         **{k:str(v) for k,v in out.items()}})
    return {'rules':rows,'finite_cycle_p_and_observed':cycle()}


if __name__ == '__main__':
    print(verify())
