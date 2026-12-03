"""Numerical diagnostics only. Direct rapidity, imaginary Bessel order, Abel real times."""
import numpy as np
from scipy.special import k0e,k1e
import mpmath as mp
from math import atan,sqrt,exp

def grid(n,b):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)*(b/2),w*(b/2)

def run():
    theta,wt=grid(128,np.pi/2)
    err=0.
    cases=0
    with mp.workdps(40):
        for M in [0.5,1.,1.5]:
            for T in [2.,8.,32.,128.]:
                for b in [0.,1.,2.]:
                    alpha=sqrt(T)
                    tau=(b==2.)
                    x=b*alpha
                    a=T+tau
                    R=np.hypot(a,x)
                    u,wu=grid(192,np.arccosh(1+55/(M*a)))
                    v,wv=grid(192,np.arccosh(1+55/(M*R)))
                    rho=M*R*np.cosh(v)
                    B=2/np.pi*(np.cos(alpha*np.arcsinh(np.outer(np.sinh(v),np.sin(theta))))@wt)
                    real=sum(wv*B*M*R*np.sinh(v)*k1e(rho)*np.exp(M*T-rho))/k0e(M*T)
                    I=mp.besselk(1j*alpha,M*R)/mp.besselk(0,M*T)
                    assert abs(I.imag)<1e-24
                    for sign in ([-1,1] if x else [1]):
                        direct=sum(wu*np.cos(M*sign*x*np.sinh(u)-alpha*u)*np.exp(M*(T-a*np.cosh(u))))/k0e(M*T)
                        scale=exp(alpha*atan(sign*x/a))
                        diff=max(abs(direct-scale*real),abs(direct-scale*float(I.real)))
                        err=max(err,diff)
                        assert diff<3e-11
                        cases+=1
    print('Massive fixed-shell checks',cases,'max absolute difference',err)

if __name__=='__main__':run()
