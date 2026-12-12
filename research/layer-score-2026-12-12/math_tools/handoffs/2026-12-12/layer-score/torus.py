#!/usr/bin/env python3
"""1+1 dimensional SU(2) character test of two independently varied electric layers."""
from math import exp
import numpy as np
import mpmath as mp
mp.mp.dps=65
from numpy.polynomial.legendre import leggauss
from scipy.special import ive,logsumexp


def test(D,order,jmax):
    # P=1, R=2, kappa=1, a=1/D.
    beta=float(D**2)
    L,M=D,2*D
    j=np.arange(jmax+1)
    W=lambda arg:ive(j+1,arg)/ive(1,arg)
    E=lambda ell:logsumexp(ell*L*np.log(W(beta)))
    curv=D**2*(E(M)+E(M-2)-2*E(M-1))
    x,wt=leggauss(order)
    pts=np.r_[0.,(x+1)/2,1.]
    wt=np.r_[0.,wt/2,0.]
    A,B=[],[]
    energies=j*(j+2)*.5
    for s in pts:
        if s==0:
            A.append(np.ones_like(j,dtype=float))
            B.append(-energies)
            continue
        arg=mp.mpf(beta)/mp.mpf(s)
        # The logarithmic derivative subtracts terms of order 1/arg;
        # form its O(1/arg^2) remainder before rounding to floats.
        vals=[mp.mpf(1),mp.besseli(2,arg)/mp.besseli(1,arg)]
        for i in range(2,jmax+2):
            vals.append(vals[-2]-2*i*vals[-1]/arg)
        y=np.array([float(x**L) for x in vals[:-1]])
        dy=np.array([float(-D*L*arg/s*(vals[i+1]/vals[i]-vals[1]+i/arg)) for i in range(jmax+1)])
        A.append(y)
        B.append(y*dy)
    a,b=np.array(A),np.array(B)
    q=W(beta)**(L*(M-2))
    prod=lambda x,y:(x*q)@y.T
    Z=prod(a,a)
    H=prod(b,b)/Z-prod(b,a)*prod(a,b)/(Z*Z)
    assert abs(H-H.T).max()<5e-12
    assert min(H.diagonal())>0
    length2=(wt@np.sqrt(H.diagonal()))**2
    integral=wt@H@wt
    assert abs(integral-curv)<2e-7
    target=2*D*D*(-np.expm1(-curv/(2*D*D)))
    assert length2>=target-1e-7
    p=np.exp(-2*energies)
    p/=p.sum()
    limit=p@(energies-p@energies)**2
    return np.array([curv,integral,length2,H.min(),H.max(),limit])


def main():
    print("1+1 SU2 P=1 R=2 kappa=1; each value in physical units")
    print("D   curvature, signed integral, squared path length, min and max, variance limit")
    tail=[]
    for D in (4,8,16,32,64):
        v=test(D,20,24)
        y=test(D,12,16)
        assert abs(v[:3]-y[:3]).max()<4e-7
        print("%2d "%D+" ".join("%.9f"%x for x in v))
        tail.append(max(abs(v[3:5]-v[-1])))
    assert np.all(np.diff(tail)<0.)
    j=np.arange(32)
    E=j*(j+2)*.5
    for R in (2,4,8,16):
        p=np.exp(-R*E)
        p/=p.sum()
        print("R=%2d variance multiplied by exp(3R/2) %.10f"%(R,(p@(E-p@E)**2)*exp(1.5*R)))
    print("PASS")


if __name__=="__main__":
    main()
