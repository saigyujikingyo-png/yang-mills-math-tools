"""SD checks. Finite models and an exact arithmetic control for the WG input."""
from fractions import Fraction as Q
import math
import numpy as np
from scipy.special import i1


def radial(v):
    z = np.linalg.norm(v, axis=-1)
    return np.divide(2*i1(z), z, out=np.ones_like(z), where=z != 0)


def mixture_check():
    # Project Haar S^3 onto its first two coordinates: uniform unit disk.
    nodes, weights = np.polynomial.legendre.leggauss(56)
    angles = np.arange(128) * (2*np.pi/128)
    u = ((np.sqrt((nodes+1)/2)[:, None, None]) *
         np.stack([np.cos(angles), np.sin(angles)], axis=1)).reshape(-1, 2)
    du = np.repeat(weights/256, 128)
    vs = np.array([[0., 0.], [1.1, -.2], [-.8, .6], [.1, -1.4]])
    density = np.exp(u @ vs.T)/radial(vs)
    assert np.max(abs(du @ density - 1)) < 2e-14
    rng = np.random.default_rng(20270102)
    cube = (radial(vs[:, None, None]+vs[None, :, None]-vs[None, None, :]) *
            radial(vs)[None, None, :] / (radial(vs)[:,None,None]*radial(vs)[None,:,None]))
    for i in range(41):
        a, b = rng.dirichlet(np.ones(4), size=2)
        if not i:
            a = b.copy()
        p, r = density @ a, density @ b
        kl = du @ (p*np.log(p/r))
        chi = du @ ((p-r)**2 / r)
        indirect = du @ ((p-r)**2 * ((1/density) @ b))
        exact = np.einsum('ijk,i,j,k', cube, a-b, a-b, b)
        assert abs(exact-indirect) < 1e-12
        assert -1e-12 <= kl <= chi+1e-12 and chi <= exact+1e-12
        if not i:
            assert abs(exact) < 1e-12
            assert np.einsum('iik,i,k', cube, b, b) - 1 > .01


def trace_check():
    rng = np.random.default_rng(566)
    for dim in range(2, 10):
        for _ in range(12):
            a = rng.random((dim,dim))
            t = a @ a.T
            t /= np.linalg.norm(t)
            k = t @ t
            mu = np.diag(k)/np.trace(k)
            pred = t**2/np.diag(k)[:, None]
            aff = np.sqrt(pred) @ np.sqrt(pred).T
            purity = mu @ (aff**2) @ mu
            assert abs(purity - np.trace(k @ k)/np.trace(k)**2) < 1e-12
            info = mu @ np.sum(pred*np.log(pred/mu), axis=1)
            assert -math.log(purity) <= 2*info+1e-12


def strong():
    beta, q, j = Q(1, 14), Q(1, 30), 4
    assert (beta*(12+q+1/q))**2 < 12
    cap = 12*beta*(2*j)**3*q**(j-1)
    assert cap == Q(6144, 14*27000) < Q("0.01626")
    z = (Q(".023")-cap)/(Q(".023")+cap)
    assert 2*(z+z**3/3)/j > Q(".086")
    assert (Q("2.299188")*14)**2 > 12
    print(f"SD: 96 heat matrices, 41 staple mixtures, WG conditional at beta=1/14: A_4 <= {cap}, E1(y>=8) > .086")


if __name__ == "__main__":
    trace_check()
    mixture_check()
    strong()
