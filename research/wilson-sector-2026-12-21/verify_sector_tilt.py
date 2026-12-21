"""Finite Gibbs and tilt identities for SX. The costs are synthetic, not Wilson data."""
from itertools import product
import numpy as np

bits = np.array(list(product((0, 1), repeat=3)))
j = bits.sum(axis=1)
signs = 1-bits


def weights(cost, c):
    w = np.exp(-2*c*cost)
    w /= w.sum()
    dw = 2*w*(w@cost-cost)
    return w,dw


def root(cost, level):
    lo,hi = 0.,1.
    while weights(cost, hi)[0][0] < level:
        hi *= 2
    for _ in range(70):
        mid = (lo+hi)/2
        if weights(cost, mid)[0][0] < level:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def test_laws():
    rng = np.random.default_rng(202612215)
    err = 0.
    for n in range(64):
        if n<32:
            cost = np.r_[0.,np.cumsum(rng.uniform(.35,1,3))][j]
        else:
            cost = np.sqrt(bits@rng.uniform(.35,2,3))
        lo,hi = root(cost,.25),root(cost,.5)
        assert 0<lo<hi
        for c in np.linspace(lo,hi,17):
            w,dw = weights(cost,c)
            # Independent complex-step derivative, still normalizing the law.
            dp = weights(cost,c+1e-20j)[0].imag/1e-20
            err = max(err,np.max(abs(dw-dp)),abs(dw[0]-2*w[0]*(w@cost)))
            assert dw[0]>0
            if n<32:
                cubic = (2/3)*(w@(j*cost) - (w@j)*(w@cost))
                err = max(err,np.max(abs(dw@signs-cubic)))
                assert cubic>0
    assert err<2e-13
    print(f'SX6–9: {64*17} Gibbs checks, max error {err:.3g}')


def discrete_check(h):
    # A translation-invariant symmetric kernel with prescribed log costs.
    cost = np.sqrt(bits@np.array([.8,1.1,1.5]))
    mat = np.exp(-cost[np.bitwise_xor.outer(np.arange(8),np.arange(8))]/h)
    mat /= mat.sum(axis=1,keepdims=True)
    power = lambda n: np.linalg.matrix_power(mat,n)
    pi = mat*power(3)/np.trace(power(4))
    q = power(2)[0,:,None]*mat*power(3)[None,:,0]/power(6)[0,0]
    psi = np.log(q/pi)
    err = 0.
    for c in np.linspace(.1,1.4,17):
        mu = pi*np.exp(c*h*psi)
        mu /= mu.sum()
        dmu = mu*(h*psi - (mu*h*psi).sum())
        w,dw = weights(cost,c)
        err = max(err,np.sum(abs(mu-np.diag(w))),np.sum(abs(dmu-np.diag(dw))))
    return err


if __name__ == '__main__':
    test_laws()
    errs = np.array([discrete_check(1/k) for k in (10,20,40,80)])
    assert np.all(errs[1:]<errs[:-1]) and errs[-1]<.08
    print('SX1 finite eight-state toy law, combined maximum TV and derivative errors:',errs)
