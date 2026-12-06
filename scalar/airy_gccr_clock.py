"""Finite SU(2) no-magnetic one-link clock: exact algebra + quadrature.
No Wilson production, no interval error certificates, no mass-gap claim.
"""
import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss
import sympy as sp

def exact_endpoint_algebra():
    r, a = sp.symbols('r a', positive=True)
    ap = (1-a*a)/(2*r*a)
    app = -(3/r+2*a)*ap+3*a/r**2
    qp = -4*a*ap-2*r*(ap*ap+a*app)
    atroot = sp.factor((r*qp).subs(r, 1/(2*a)+3*a/(1-a*a)))
    assert sp.simplify(atroot-(1-a*a)*(5*a*a-1)/(2*a*a)) == 0
    print('endpoint first-crossing algebra verified')

def clock(beta, t, n=160):
    assert 0 < t <= beta
    q, w = leggauss(n)
    th = (q+1)*np.pi/2
    rw = w*np.pi/2*np.sin(th)**2
    R = 2*np.cos(th/2)
    upper = 2*t+12*np.sqrt(t)
    z = (q+1)*upper/2
    zw = w*upper/2
    lam = z[:,None]*R[None,:]
    A = ive(2,lam)/ive(1,lam)
    weights = rw[None,:]*np.exp((beta-t)*(np.cos(th)[None,:]-1) + lam - 2*z[:,None])*2*ive(1,lam)/lam
    normal = weights.sum(axis=1)
    p = weights/normal[:,None]
    m = (p*R[None,:]*A).sum(axis=1)
    perpendicular = (p*R[None,:]**2*A/lam).sum(axis=1)
    longitudinal = (p*R[None,:]**2*(1-3*A/lam)).sum(axis=1)-m*m
    trC = longitudinal+3*perpendicular
    trC2 = longitudinal**2+3*perpendicular**2
    mark = zw*z**3*np.exp(-(z-2*t)**2/(2*t))*normal
    mark /= mark.sum()
    mu = np.dot(mark,m*m)/4
    muprime = np.dot(mark,trC2)/4
    ratio = t*np.dot(mark,trC2)/np.dot(mark,trC)
    k = ive(2,beta)/ive(1,beta)
    identity_error = abs(np.dot(mark,trC)/4-((1+k)/2-mu))
    return ratio, mu, muprime, identity_error

if __name__ == '__main__':
    exact_endpoint_algebra()
    print('beta, max ratio on grid, t/beta, endpoint ratio, cross-resolution error, identity error')
    for beta in (.25,1,2.299188,2.510363,4,8,16,32,64):
        fs = np.unique(np.r_[np.geomspace(.002,1,28),np.linspace(.1,1,24)])
        results = [clock(beta,beta*f) for f in fs]
        rs = np.array([r[0] for r in results]); j=rs.argmax()
        check = clock(beta,beta*fs[j],240)[0]
        error = abs(check-rs[j])
        identity = max(r[3] for r in results)
        print(f'{beta:g}, {rs[j]:.9f}, {fs[j]:.6f}, {rs[-1]:.9f}, {error:.2g}, {identity:.2g}')
        assert max(rs)<1+1e-7 and identity<1e-8 and error<1e-7
