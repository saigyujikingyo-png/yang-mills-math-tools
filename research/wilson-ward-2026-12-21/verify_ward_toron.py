"""Finite checks for WT4-6 using the exact quadratic lattice Hessian.

No SU(2) posterior sampling, asymptotic spectral solvers or transfer gap claims.
"""
from itertools import product
from math import pi, sqrt, exp, asinh
import numpy as np


def g(t):
    return np.arcsinh(np.sqrt(np.maximum(t, 0))/2)


def spatial_symbol(N,alpha):
    k=np.array(list(product(*map(range,N))),dtype=float)
    return 4*np.sum(np.sin((2*pi*k+alpha)/(2*np.array(N)))**2,axis=1)


def twist_excess(N,alpha):
    return 4*(g(spatial_symbol(N,alpha)).sum()-g(spatial_symbol(N,np.zeros(3))).sum())


def curl_gram(N,alpha):
    # Genuine SO(3) adjoint rotations about a common third axis.
    size=int(np.prod(N))
    shifts=[]
    for i in range(3):
        p=np.roll(np.arange(size).reshape(N),-1,axis=i).ravel()
        t=alpha[i]/N[i]
        c,s=np.cos(t),np.sin(t)
        rot=np.array([[c,-s,0],[s,c,0],[0,0,1.]])
        shifts.append(np.kron(np.eye(size)[p,:],rot)-np.eye(3*size))
    x,y,z=shifts
    o=np.zeros_like(x)
    curl=np.block([[o,-z,y],[z,o,-x],[-y,x,o]])
    return curl.T@curl


def check_gram(N,alpha):
    h=curl_gram(N,alpha)
    actual=np.linalg.eigvalsh(h)
    target=np.concatenate([np.tile(spatial_symbol(N,q*alpha),2) for q in (0,1,-1)]
                          +[np.zeros(3*int(np.prod(N)))])
    error=max(abs(actual-np.sort(target)))
    assert error<1.e-11
    return error


def oscillator(t):
    # Numerical integration of the eigenfunction equation from WT.2.
    a=1+t/2
    b=sqrt(a*a-1)
    x=np.linspace(-14.,14.,16001)
    dx=x[1]-x[0]
    test=np.array([-.7,-.2,0.,.6,1.3])[:,None]
    gram=np.exp(-.5*(x-test)**2-t/4*(x*x+test**2)-b*x*x/2)
    actual=np.sum(gram,axis=1)*dx/sqrt(2*pi)
    target=exp(-asinh(sqrt(t)/2))*np.exp(-b*test[:,0]**2/2)
    error=max(abs(actual-target))
    assert error<1e-11
    return error


if __name__ == '__main__':
    print('max oscillator error',max(oscillator(t) for t in (1e-4,.01,.3,1.,3.,6.,9.,12.)))
    tests=[np.array(t) for t in ((0.,0.,0.),(pi,0.,0.),(.3,.4,-.7),(pi,.7,1.2))]
    print('max Gram error',max(check_gram((4,4,4),alpha) for alpha in tests))
    for N in ((4,4,4),(4,5,6),(8,8,8),(16,16,16)):
        e=[twist_excess(N,alpha) for alpha in tests]
        assert e[0]==0 and min(e[1:])>0
        assert abs(twist_excess(N,np.array([2*pi,0,0])))<1e-10
        print(N, 'noncentral excesses', *(float(v) for v in e[1:]))
