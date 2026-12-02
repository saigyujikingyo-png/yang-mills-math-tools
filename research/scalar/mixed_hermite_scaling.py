"""Deterministic SU(2) electric Wilson midpoint and a magnetic square Hamiltonian check."""

from itertools import product
from math import gamma, pi, sqrt

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.special import eval_chebyu, ive, roots_genlaguerre, roots_hermitenorm, roots_jacobi


def rotor(beta, order, degree=1):
    # w = X.Y, with X stationary Haar. Relative electric weight e^(beta*w).
    w, outer = roots_jacobi(2*order, .5, .5)
    outer *= np.exp(beta*(w-1))
    outer /= outer.sum()
    mu = np.sqrt(2*beta*(1+w))
    normal, wn = roots_hermitenorm(order)
    transverse, wt = roots_genlaguerre(order, .5)  # squared norm of three normals / 2
    weights = wn[:,None]*wt[None,:] / (sqrt(2*pi)*gamma(1.5))
    transverse = 2*transverse[None,:]
    rho = ive(degree+1,beta)/ive(1,beta)
    h = s = second = 0.
    for r, v in zip(mu,outer):
        if v == 0:continue
        longitudinal = r + normal[:,None]
        distance = np.sqrt(longitudinal**2+transverse)
        k = sqrt(beta)*distance
        a = ive(degree+1,k)/ive(1,k)
        angular = longitudinal/distance
        if degree==1:
            value=a*angular
            derivative = 1-a*a-3*a/k
            jp = np.sum(weights*(sqrt(beta)*derivative*angular**2+a*transverse/distance**3))
        else:
            value=a*eval_chebyu(degree,angular)/(degree+1)
            jp=np.sum(weights*normal[:,None]*value)  # Gaussian Stein derivative
        j=np.sum(weights*value)
        casimir=degree*(degree+2)
        h += v*(jp*jp+casimir*(j/r)**2)/(degree+1)**2
        s += v*j*j
        # Independent exact identity coming from the original transfer: this integral equals rho.
        second += v*np.sum(weights*a*a)
    return rho,h,s,second


def fractions(rho,h,s,length):
    log_r=length*np.log(rho)
    true_full=-np.expm1(2*log_r)/4
    true_back=-np.exp(log_r)*np.expm1(log_r)/4
    first=length*h*s**(length-1)
    return first/true_back,first/true_full


def scale_limit(u):
    return 3*u/(8*np.sinh(3*u/4)), (3*u/4)*np.exp(-9*u/4)/(-np.expm1(-3*u))


def quat_mul(a,b):
    scalar=a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1)
    vector=a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate((scalar[...,None],vector),axis=-1)


def orientation_check():
    # The signed orthonormal basis integrates every quadratic function on S^3.
    # Summing the squared derivatives over coordinates reduces each orientation to degree <=2.
    unit=np.eye(4)
    states=np.concatenate((unit,-unit))
    choices=np.asarray(list(product(range(8),repeat=4)))
    mu=states[choices]
    radial=np.array([.61,.76,.53,.83])
    tangent=np.array([.42,.35,.29,.56])
    along=np.array([.18,.21,.13,.32])
    ref=sum((along[j]**2+3*tangent[j]**2)*np.prod(np.delete(radial,j)**2)/4
            for j in range(4))
    total=0.
    for j in range(4):
        for coordinate in range(4):
            link=tangent[j]*unit[coordinate]+(along[j]-tangent[j])*mu[:,j,coordinate,None]*mu[:,j]
            value=np.broadcast_to(unit[0],(len(choices),4))
            for i in range(4):
                v=link if i==j else mu[:,i]*radial[i]
                if i>=2:v=v*np.array([1,-1,-1,-1])  # actual oriented square
                value=quat_mul(value,v)
            total+=np.mean(value[:,0]**2)
    assert abs(total-ref)<1e-14
    return abs(total-ref)


def magnetic_square(beta, magnetic, cutoff):
    # SU(2) character basis U_n(cos theta), each of the four electric links contributes rho_n.
    a=1/beta
    n=np.arange(cutoff+1)
    diag=2*n*(n+2.)
    eigen,states=eigh_tridiagonal(diag,np.full(cutoff,-magnetic/2),select="i",select_range=(0,1))
    p,rot=eigh_tridiagonal(np.zeros(cutoff+1),np.full(cutoff,.5))
    half=(rot*np.exp(a*magnetic*p/2))@rot.T
    rho=ive(n+1,beta)/ive(1,beta)
    mat=(half*rho**4)@half
    top=eigh(mat,eigvals_only=True,subset_by_index=(cutoff-1,cutoff))
    ratio=top[0]/top[1]
    # Uniform theta mesh midpoint trapezoid in the probability Haar class measure.
    theta=(np.arange(1024)+.5)*pi/1024
    angle=np.outer(theta,n+1)
    sine=np.sin(theta)[:,None]
    basis=np.sin(angle)/sine
    deriv=((n+1)*np.cos(angle)*sine-np.sin(angle)*np.cos(theta)[:,None])/sine**2
    omega,excitation=(basis@states).T
    do,de=(deriv@states).T
    grad=de-excitation*do/omega
    energy=4*np.mean(2*np.sin(theta)**2*grad**2)
    gap=eigen[1]-eigen[0]
    assert abs(energy/(2*gap)-1)<2e-11
    return gap,energy,ratio*(1-ratio)/a


def main():
    print("beta  4*beta*H1   beta*(1-S)  H1/back H1/full  Hsquare/back Hsquare/full")
    last=None
    for beta in (4,16,64,256,1024):
        large=rotor(beta,56)
        small=rotor(beta,38)
        rho,h,s,second=large
        # At large beta use extra angular nodes; their required number grows as sqrt(beta).
        if beta>=256:
            large=rotor(beta,112)
            small=rotor(beta,84)
            rho,h,s,second=large
        relative=max(abs(np.array(large[:3])/small[:3]-1))
        assert relative<8e-8 and abs(second-rho)<8e-8
        assert 0<4*h<=rho-s+1e-12 and 0<s<rho
        back,full=fractions(rho,h,s,1)
        back4,full4=fractions(rho,h,s,4)
        print(f"{beta:4}  {4*beta*h:.8f}   {beta*(1-s):.8f}  {back:.7f} {full:.7f}   "
              f"{back4:.7f}    {full4:.7f}   nodes {relative:.1e}, midpoint {abs(second-rho):.1e}")
        if beta==1024:last=(rho,h,s)
    print("perimeter/beta   back half-step share, full-step share: beta=1024 vs limit")
    for u in (.25,1,4,8):
        h1,h2=fractions(*last,round(1024*u))
        l1,l2=scale_limit(u)
        print(f"{u:5.2f}  {h1:.8f} {l1:.8f}   {h2:.8f} {l2:.8f}")
    print("oriented SU(2) square product identity, absolute error",orientation_check())
    print("electric harmonic degrees (1,2,1), physical energy and both fractions")
    for beta in (16,64,256):
        first=rotor(beta,48)
        second=rotor(beta,48,degree=2)
        assert abs(second[3]-second[0])<1e-9
        r=first[0]**2*second[0]
        # The norm cancels: unit-normalized harmonics carry h_n*(n+1)^2.
        g=2*4*first[1]*first[2]*second[2]+9*second[1]*first[2]**2
        print(f"{beta:4}  {-beta*np.log(r):.8f}  {g/(r*(1-r)):.8f}  {g/(1-r*r):.8f}")
    print("magnetic square, V=-2 P, D=1: beta    gap     Dirichlet I     actual back loss / a")
    for beta in (32,128,512,2048):
        value=magnetic_square(beta,2.,24)
        alternate=magnetic_square(beta,2.,16)
        assert max(abs(np.array(value)-alternate))<4e-11
        print(f"{beta:4}   {value[0]:.8f}   {value[1]:.8f}   {value[2]:.8f}")


if __name__=="__main__":
    main()
