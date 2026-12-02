"""Weak-coupling magnetic-scalar propagation on finite open three-dimensional boxes."""

from functools import lru_cache
from math import pi, sin, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


def lowest_shell(cells):
    if cells < 1:
        raise ValueError("Use a box containing at least one cube.")
    sine = sin(pi/(2*(cells+1)))
    return 4*sqrt(2)*sine, 2*sine**2/(cells**2*(cells+1))


@lru_cache(maxsize=6)
def box_spectrum(cells):
    """Positive frequencies and their magnetic weights, including transverse multiplicity."""
    if cells < 1:
        raise ValueError("Use a box containing at least one cube.")
    k = np.arange(cells+1)
    laplacian = 4*np.sin(pi*k/(2*(cells+1)))**2
    energy2 = laplacian[:,None,None]+laplacian[None,:,None]+laplacian[None,None,:]
    active = (k>0).astype(np.int8)
    transverse = active[:,None,None]+active[None,:,None]+active[None,None,:]-1
    keep = transverse>0
    return np.sqrt(energy2[keep]), transverse[keep]*energy2[keep]


def correlation_and_slope(u, frequencies, weights):
    """Normalized scalar two-point function and minus its logarithmic derivative."""
    if u < 0:
        raise ValueError("Use nonnegative scaled time.")
    base = frequencies.min()
    evolved = weights*np.exp(-2*(frequencies-base)*u)
    total = np.sum(evolved)
    return (np.exp(-2*base*u)*total/np.sum(weights), 2*np.dot(frequencies,evolved)/total)


@lru_cache(maxsize=2)
def continuum_quadrature(order=48):
    """Gauss product rule for the infinite-volume harmonic density on [0,pi]^3."""
    points, weights = leggauss(order)
    component = 4*np.sin(pi*(points+1)/4)**2
    energy2 = component[:,None,None]+component[None,:,None]+component[None,None,:]
    measure = weights[:,None,None]*weights[None,:,None]*weights[None,None,:]
    return np.sqrt(energy2).ravel(), (measure*energy2).ravel()


def scaling_sum(v, cutoff):
    """Truncated positive sum for (N+1)^5 R_N((N+1)v) in the harmonic limit."""
    if v <= 0 or cutoff < 1:
        raise ValueError("Use positive scaled time and a nonzero mode cutoff.")
    n = np.arange(cutoff+1)
    n2 = n*n
    squared = n2[:,None,None]+n2[None,:,None]+n2[None,None,:]
    active = (n>0).astype(np.int8)
    multiplicity = np.maximum(0,active[:,None,None]+active[None,:,None]+active[None,None,:]-1)
    return pi**2*np.sum(multiplicity*squared*np.exp(-2*pi*np.sqrt(squared)*v))/12


if __name__ == "__main__":
    for n in (1,2,4,8,16,32,64):
        gap, weight = lowest_shell(n)
        f, w = box_spectrum(n)
        finite = (n+1)**5*correlation_and_slope((n+1)*.5,f,w)[0]
        print(n, "transverse_modes", 3*n*(n+1)**2-(n+1)**3+1,
              "gap", f"{gap:.8f}", "weight", f"{weight:.10g}",
              "volume_scaled_response_at_v=1/2",f"{finite:.8f}")
    print("limit_at_v=1/2", scaling_sum(.5,25))
    frequencies, weights = continuum_quadrature()
    for t in (2,4,8,16,32):
        val, slope = correlation_and_slope(t,frequencies,weights)
        print(t, "16pi^2 t^5 R(t)",16*pi**2*t**5*val, "t_effective_mass",t*slope)
