"""LO. Rational threshold, finite coarsening and stopping identities. No Wilson sample."""
from fractions import Fraction as Q
from math import comb, sqrt
import numpy as np


def thresholds():
    a, b, p, v = Q(8, 5), Q(7, 3), Q(99, 100), Q(504, 100000)
    lo, hi = Q(4777, 10000), Q(4778, 10000)

    def sign(d):
        return 6-46*d+70*d*d
    assert sign(lo) < 0 < sign(hi)
    z = lo/(2-lo)
    assert 4*(z+z**3/3+z**5/5) > a*hi+b*hi**2
    assert (1+v)**2*p > 1
    x = Q(23, 1000)
    assert p*(1-Q("0.00378")/a-a*v/(4*b))**4 > Q("0.9772847") > 1-x+x*x/2
    # Separate sufficient budgets for mismatch on the coarse variables and lost information.
    l, h, coarse = Q(".994974"), Q(".99995"), Q(".98695")
    assert (2*l-1)**2 <= 2*p-1 and h == 1-Q(".0001")/2
    assert Q(".997483")**2 <= l and Q(".000710")**2 >= (1-l)*(1-h*h)
    assert (Q(".997483")*h-Q(".000710"))**4 > coarse
    v = Q(".0066")
    assert coarse*(1+v)**2 > 1
    assert coarse*(1-Q(".0021")/a-a*v/(4*b))**4 > Q(".97733") > 1-x+x*x/2
    assert p-2*Q(".00636") > 1-x+x*x/2
    assert 8*Q(".03")**2*Q(".11") - Q(".001")**3 > Q(".0007")*Q("1.01")
    assert (1+Q(".11"))**2 < Q(5, 4)


def purity(p):
    k = np.sqrt(p)
    return np.sum((k @ k.T)**2)


def mi(p):
    return np.sum(p*np.log(p/np.outer(p.sum(axis=1), p.sum(axis=0))))


def compare(p):
    # Fine axes ordered u,a,v,b. Drop a,b on the two sides.
    nu, na, nv, nb = p.shape
    fine = p.reshape(nu*na, nv*nb)
    coarse = p.sum(axis=(1, 3))
    p0, p1 = purity(coarse), purity(fine)
    info = mi(fine)-mi(coarse)
    left, right = fine.sum(axis=1).reshape(nu,na), fine.sum(axis=0).reshape(nv,nb)
    left /= left.sum(axis=1,keepdims=True)
    right /= right.sum(axis=1,keepdims=True)
    cond = p/coarse[:,None,:,None]
    prod = left[:,:,None,None]*right[None,None,:,:]
    delta = 1-np.sqrt(cond*prod).sum(axis=(1,3))
    assert abs(info-np.sum(p*np.log(cond/prod))) < 1e-12
    assert info >= -1e-12 and p0 >= p1-1e-12
    B = np.sqrt(coarse)
    w = (B @ B.T @ B)/B
    assert abs((coarse*w).sum()-p0) < 1e-12
    assert (coarse*w*w).sum() <= p0**1.5+1e-12
    cost = (coarse*w*delta).sum()
    assert p1+1e-12 >= max(0,p0-cost)**4/p0**3
    a, b = 8/5, 7/3
    assert (coarse*(a*delta+b*delta**2)).sum() <= info+1e-12
    assert cost/p0 <= info/a+a*(1/sqrt(p0)-1)/(4*b)+1e-12
    assert p1+1e-12 >= p0*max(0,1-info/a-a*(1/sqrt(p0)-1)/(4*b))**4
    return p0,p1,info


def one_reveal(p):
    # Reveal all 4 bits on one side and stop at the first '11' prefix.
    nu,ny,nv = p.shape
    old = p.sum(axis=1)
    loss = purity(old)-purity(p.reshape(nu*ny,nv))
    exact, full, stopped = 0., 0., 0.
    pv = old.sum(axis=0)
    for v in range(nv):
        for w in range(nv):
            left = p[:,:,v]/old[:,v,None]
            right = p[:,:,w]/old[:,w,None]
            h = np.sqrt(left*right).sum(axis=1)
            mass = np.sqrt(old[:,v]*old[:,w])
            exact += mass.sum()**2-(mass@h)**2
            full += old[:,v]@(1-h)*pv[w]
            # Ordinary histories from the matched side, with the other endpoint independent.
            cur = np.ones((nu,1),dtype=bool)
            partial = np.zeros(nu)
            telescoped = np.zeros(nu)
            for width in (1,2,4,8):
                l = left.reshape(nu,width,2,-1).sum(axis=-1)
                r = right.reshape(nu,width,2,-1).sum(axis=-1)
                wl,wr = l.sum(axis=2),r.sum(axis=2)
                l /= wl[:,:,None]
                r /= wr[:,:,None]
                coin = (l-r)/(l+r)
                moment = (.5*(l+r)*coin**2).sum(axis=2)
                affloss = 1-np.sqrt(l*r).sum(axis=2)
                assert np.all(affloss <= moment+1e-12)
                assert np.all(moment <= 2*affloss+1e-12)
                telescoped += (np.sqrt(wl*wr)*affloss).sum(axis=1)
                abort = cur & ((np.arange(width)%4)==3)
                cur = cur & ~abort
                partial += (wl*(abort+cur*moment)).sum(axis=1)
                cur = np.repeat(cur,2,axis=1)
            assert np.max(abs(telescoped-(1-h))) < 1e-12
            stopped += old[:,v]@partial*pv[w]
    assert abs(loss-exact) < 1e-12
    assert loss <= 2*full+1e-12 and full <= stopped+1e-12


def rare(t):
    b = np.array([[.004,t,.03],[t,.004,.03],[.03,.03,1.]])
    g = (t/2)*np.outer([1,1,0],[1,1,0])
    j = np.ones((2,2))/2
    x = np.kron(b,j)+np.kron(g,np.eye(2)-j)
    assert x.min()>0 and np.linalg.eigvalsh(x).min()>-1e-12
    p = x*x
    p0,p1,info = compare((p/p.sum()).reshape(3,2,3,2))
    assert p0>.99 and p0-p1>.0007*t and info <= 4*t*t+1e-14


def coin_checks():
    for n in (2,3,6,20,100):
        for a in (.001,.1,.25,.5,.8,.99):
            x = (2*a-1)**2
            u = [((2*i-n)**2-n)/(n*(n-1)) for i in range(n+1)]
            weight = [comb(n,i)*a**i*(1-a)**(n-i) for i in range(n+1)]
            assert abs(sum(p*t for p,t in zip(weight,u))-x)<1e-13
            expected = (4*(n-2)*x*(1-x)+2*(1-x*x))/(n*(n-1))
            assert abs(sum(p*(t-x)**2 for p,t in zip(weight,u))-expected)<1e-13
            assert 1-sqrt(1-x) <= (x+x*x)/2 + 1e-13


def example():
    def pair(r):
        return np.array([[1+r,1-r],[1-r,1+r]])/4
    r = .086
    p = np.kron(pair(sqrt(.02)),pair(r))
    p0,p1,info = compare(p.reshape(2,2,2,2))
    assert abs(p0-.99)<1e-12 and abs(p1-.98633898)<1e-12
    assert .0037<info<.00378
    l = (1+sqrt(2*p0-1))/2
    h = np.exp(-info/2)
    assert .9657 < (sqrt(l)*h-sqrt((1-l)*(1-h*h)))**4 < .9658


def main():
    thresholds()
    example()
    coin_checks()
    for t in (.001,.0001,.00001,.000001,.0000001):
        rare(t)
    rng = np.random.default_rng(581)
    for i in range(120):
        s = (.01,.1,1.,2.)[i%4]
        p = np.exp(s*rng.normal(size=(3,4,4,3)))
        compare(p/p.sum())
        if i<20:
            p = np.exp(s*rng.normal(size=(3,16,4)))
            one_reveal(p/p.sum())
    print("LO: P0>=.99 and lost MI<=.00378 => P1>.9772847. "
          "120 lifts, 20 reveal/stop tests, 5 rare controls, 30 sign laws.")


if __name__ == "__main__":
    main()
