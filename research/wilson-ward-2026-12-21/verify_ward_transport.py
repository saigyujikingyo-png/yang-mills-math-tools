"""Algebra and quadrature checks of HT, not Wilson trajectory sampling."""
import numpy as np
from scipy.special import ive
from scipy.integrate import quad

rng = np.random.default_rng(930806)
def unit(n=4):
    a = rng.normal(size=n)
    return a / np.linalg.norm(a)


def auxiliary():
    residuals = []
    for _ in range(300):
        beta = rng.uniform(1., 700.)
        s = sum(unit() for _ in range(6))
        z = 12*beta*unit()+np.sqrt(12*beta)*rng.normal(size=4)
        u, v = unit(), unit()
        def original(x):
            t = z - 12*beta*x
            return beta*(s@x) - (t@t)/(24*beta)
        err = original(u)-original(v)-(beta*s+z)@(u-v)
        residuals.append(abs(err)/beta)
    assert max(residuals)<1e-12
    print('HT1 conditional log density, max abs error / beta',len(residuals),max(residuals))


def spherical():
    errors, gaps = [], []
    for k in np.geomspace(1.,1024.,36):
        def j(n):
            return quad(lambda r: np.exp(-2*k*np.sin(r/2)**2)*np.sin(r)**n,
                        0.,np.pi,epsabs=1e-17,epsrel=1e-12)[0]
        ad = 1 - (4./3)*j(4)/j(2)
        # S^3 integral for the normalized spin-one character.
        errors.append(abs(ad-ive(3,k)/ive(1,k)))
        gaps.append(k*(1-abs(ad)))
    assert max(errors)<1e-11 and min(gaps)>0.8
    print('HT3 S3 quadrature, max error, min gap*k',len(errors),max(errors),min(gaps))


def shells():
    seen = set()
    for k in range(4,18):
        L = 2**k
        D = set(range(3*L//8,5*L//8+1))
        assert not seen.intersection(D)
        assert {L-j for j in D}==D
        assert len(D)>=L/8
        seen.update(D)
    print('HT6 disjoint shells, time bands',14,len(seen))


def two_faces():
    bad = 0
    for _ in range(500):
        p,q = unit()[1:],unit()[1:]
        if np.linalg.norm(q)>np.linalg.norm(p):
            p,q=q,p
        t = (p@p+q@q)*np.eye(3)-np.outer(p,p)-np.outer(q,q)
        vals, vec = np.linalg.eigh(t)
        ell = 4*vals[0]
        assert np.linalg.norm(np.cross(p,q))/np.linalg.norm(p) <= np.sqrt(ell)+1e-11
        b = vec[:,0]
        mis = 4*(np.linalg.norm(np.cross(p,b))**2+np.linalg.norm(np.cross(q,b))**2)
        bad += int(abs(ell-mis)>1e-11)
    assert not bad
    print('HT7 two-face color minima and angle containment',500)


if __name__ == '__main__':
    auxiliary()
    spherical()
    shells()
    two_faces()
