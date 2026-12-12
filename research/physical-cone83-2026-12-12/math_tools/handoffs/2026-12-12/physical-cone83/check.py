"""Finite audits of the physical-cone statements. No chain or outside service."""
from __future__ import annotations

import math
from itertools import product
import numpy as np


def positive_kernels():
    # Nonuniform reference is absorbed in a unitary change of density.
    # For positive kernels all entries and diagonal marginals are strictly positive.
    rng = np.random.default_rng(830012)
    for n in (2, 3, 6, 11, 23):
        for inverse_width in (.1, 1., 8., 30.):
            x = rng.standard_normal((n, 3))
            r = rng.uniform(.1, 2., n)
            p = np.exp(-inverse_width * np.square(x[:, None] - x[None, :]).sum(2))
            p = (.02 + p) * np.outer(r, r) + .03 * np.eye(n)
            yield p
    # Two-dimensional Z/2 Wilson with a genuine magnetic plaquette on 2x2 space.
    vertices = list(product(range(2), repeat=2))
    edges = [(v, i) for v in vertices for i in range(2)]
    def step(v, j):
        return tuple(a ^ (i == j) for i, a in enumerate(v))
    links = np.array(list(product((-1., 1.), repeat=len(edges))))
    orbits = [links * np.array([z[v] * z[step(v, j)] for v, j in edges])
              for z in [dict(zip(vertices, s)) for s in product((-1., 1.), repeat=4)]]
    index = (np.array(orbits) > 0) @ (1 << np.arange(len(edges))[::-1])
    labels = index.min(0)
    keep = np.where(labels == np.arange(len(links)))[0]
    x = links[keep]
    b = 0.
    for v in vertices:
        plaquette = [(v, 0), (step(v, 0), 1), (step(v, 1), 0), (v, 1)]
        b += np.prod(x[:, [edges.index(e) for e in plaquette]], axis=1)
    for beta in (.17, .45, .88, 1.2):
        t = sum(np.exp(beta * (x @ y[keep].T)) for y in orbits) / len(orbits)
        t *= np.exp(.5 * beta * (b[:, None] + b[None, :])) / len(x)
        assert len(x) == 32 and np.max(abs(t - t.T)) < 1e-9
        yield t


def entropy_test():
    n, nt, nf = 0, 0, 0
    for t in positive_kernels():
        ee, basis = np.linalg.eigh(t)
        assert min(ee) > 0.
        for q, length in product((4, 6, 8, 10), (1, 2, 3)):
            norm = max(ee)
            base = ee / norm
            logz = math.log((base ** (q * length)).sum())
            lam = base ** (q * length) * math.exp(-logz)
            x = np.linalg.matrix_power(t / norm, length)
            a = x * math.exp(-logz/q)
            b = np.linalg.matrix_power(a, q-1)
            p = a * b
            pi = p.sum(1)
            assert min(pi) > 0 and abs(p.sum()-1.) < 1e-12
            i = np.log(p / np.outer(pi, pi))
            h = np.sum(p * np.log(a / b)) + (2/q - 1.) * logz
            ent = -lam @ np.log(lam)
            tol = 3e-10
            assert (1.-2./q)*(ent-logz) <= h + tol
            assert h <= np.sum(i*p) - logz + tol
            assert logz - tol <= np.sum(i*p)
            # Direct, unnormalised ratio of two thermal circles.
            a2 = 2 * logz - math.log((base ** (2*q*length)).sum())
            assert a2 <= 2*logz + tol
            n += 1
            c = .5-1./q
            # Verify the interpolating scalar on complex points in the strip.
            for z in (.001, .51+.5j, .95j, 1.+2.j):
                az = a * np.exp(z * np.log(np.sqrt(p)/a))
                val = (lam ** (1.-1./q-c*z)) @ np.diag(basis.T @ az @ basis)
                assert abs(val) < 1. + tol
                nf += 1
            a1 = a / np.sqrt(np.outer(pi, pi))
            for u in (.01, .5, 1., 3., 7., 12., 19., 40., 80., 110., 200.):
                r = lam[-np.log(lam)>u].sum()
                hi = a1 > np.exp(c*u)
                mass = p[hi].sum()
                assert np.trace(np.linalg.matrix_power(a*hi,q)) < mass + tol
                assert r <= np.exp(-c*u/2.)*math.sqrt(r)+r**(1.-1./q)*mass**(1./q)+tol
                right = 2**q * (p[i>c*u/2].sum() + np.exp(-c*u/2)) + 4*np.exp(-c*u)
                assert r <= right + tol
                nt += 1
    return n, nf, nt


def info_test():
    rng = np.random.default_rng(830413)
    def marginal(x, axes):
        return np.sum(x, axis=tuple(i for i in range(x.ndim) if i not in axes), keepdims=True)
    n = 0
    for k in range(60):
        lp = rng.normal(size=(2,3,4,5)) * 3
        # Include genuine Markov factorizations in which both errors vanish.
        if k%2:
            lp = lp[:, :1, :, :1]+lp[:1, :, :1, :]+lp[:1, :1, :, :]
        p = np.exp(lp)
        p /= p.sum()
        def info(i,j):
            return np.log(marginal(p,i+j) / marginal(p,i) / marginal(p,j))
        ab, cd = info((0,),(1,)), info((2,),(3,))
        full = info((0,2),(1,3))
        e1 = np.log(p/marginal(p,(1,2,3))*marginal(p,(2,))/marginal(p,(0,2)))
        e2 = np.log(marginal(p,(1,2,3))/marginal(p,(2,3))*marginal(p,(3,))/marginal(p,(1,3)))
        assert np.max(abs(full - cd - e1 - e2)) < 2e-12
        def average(u):
            return np.sum(p*u)
        def cost(t):
            kl = max(0., average(t))
            assert average(np.maximum(t,0)) <= kl+math.sqrt(.5*kl)+1e-12
            return kl+math.sqrt(.5*kl)
        for t in (0.,.25,.5,1.,3.,5.,8.):
            def excess(u):
                return average(np.maximum(u-t,0))
            assert excess(ab) <= excess(full)+2e-12
            assert excess(full) <= excess(cd)+cost(e1)+cost(e2)+2e-12
            n += 1
    return n


def test_failure_controls():
    for m in (10, 100, 10000, 1000000):
        z = 1./m
        r = 2*math.sqrt(z)/(1.+z)
        ent = m*(math.log1p(z)-z*math.log(z)/(1.+z))
        antipodal = .5*m*((1+r)*math.log1p(r)+(1-r)*math.log1p(-r))
        assert antipodal <= 2.01 and ent >= math.log(m)
    # Distinct spectra with a fleet of very rare eigenvalues.
    for m in (10000,100000,1000000):
        l = math.log(m)**3
        assert 20*math.log(m) < l < .25*m
        assert -.5*m + m - l > .25*m
    # SO(3) commutation with anticommuting spin lifts.
    x = np.array([[0,1j],[1j,0]])
    y = np.array([[0,1],[-1,0]])
    assert np.array_equal(x@y, -y@x)
    assert np.array_equal(x@y@x.conj().T@y.conj().T,-np.eye(2))
    # Rectangular lift bound is specific to semisimple groups.
    for k in (17, 41, 73):
        assert k**4/k**2 > 4*k*3


def cone_test():
    rng = np.random.default_rng(830607)
    for _ in range(60):
        E = rng.exponential(size=50)
        E -= E.min()
        def s(t):
            return math.log(np.exp(-t*E).sum())
        r = int(rng.integers(1,100))*4
        for t in (.2, r/8., r/3., r/2.):
            j = s(t)+s(2*r-t)-2*s(r)
            a = 2*s(r)-s(2*r)
            assert j > -1e-11 and 2*s(r/2)-s(r) <= 2*s(t)+1e-11
            assert s(t) <= j+2*a+1e-11


if __name__ == "__main__":
    print("entropy, interpolation, tail checks", *entropy_test())
    print("joint conditional information", info_test())
    test_failure_controls()
    cone_test()
    print("cone, two spectral counterexamples and lift checks passed")
