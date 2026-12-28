"""Quadrature sanity checks of the tilted Haar constants and R5.

No sample of the Wilson Gibbs measure is required or used here.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import ive
from math import pi, exp, log, sin, cos, sqrt

def logZ(a):
    return log(2*ive(1,a)/a)+a if a else 0.0

def angle(t,a,gamma):
    r = a*sin(t)*sin(gamma)
    c = a*cos(t)*cos(gamma)
    f = -np.expm1(-2*r)/(2*r) if r else 1.
    return 2/pi * sin(t)**2*exp(c+r-logZ(a))*f

def check():
    n = 0
    worst = 0
    mingap = 1
    for a in [0.,.2,1.,3.,12.,80.,600.]:
        for gamma in np.linspace(0,pi,13):
            I = [quad(lambda t:angle(t,a,gamma)*cos(t)**d,0,pi,
                      epsabs=1e-11)[0] for d in (0,1,2)]
            assert abs(I[0]-1)<1e-10, I
            h = max(angle(t,a,gamma) for t in np.linspace(0,pi,1001))
            worst = max(worst,h/sqrt(1+a))
            mingap = min(mingap,(I[2]-I[1]**2)*(1+a)**2)
            n += 1
    print("angle checks",n,"normalised density peak",worst,"variance lower",mingap)
    rng = np.random.default_rng(20261228)
    for beta in (1,5,20,100):
        for _ in range(1000):
            x = rng.normal(size=(7,4))
            x /= np.linalg.norm(x,axis=1,keepdims=True)
            h = beta*x[:6].sum(axis=0)
            g = h+beta*(x[6]-x[5])
            neglog = .5*(logZ(np.linalg.norm(h))+logZ(np.linalg.norm(g)))-logZ(np.linalg.norm((h+g)/2))
            assert abs(np.linalg.norm(g-h)-beta*np.linalg.norm(x[6]-x[5]))<1e-10
            assert neglog >= .01*np.linalg.norm(g-h)**2/(1+6*beta)**2
    print("R5 one-staple checks",4000)

if __name__ == "__main__": check()
