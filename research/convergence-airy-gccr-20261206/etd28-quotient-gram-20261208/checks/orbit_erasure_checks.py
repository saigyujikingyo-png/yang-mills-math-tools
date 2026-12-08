"""Original 4D SU(2) geometry controls; floating diagnostics, not Gibbs samples."""
from itertools import product, combinations
import json
import math
import numpy as np


def qmul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qinv(a):
    return a*np.array([1., -1., -1., -1.])


def neighbor(x, mu, dims):
    y=list(x)
    y[mu]=(y[mu]+1)%dims[mu]
    return tuple(y)


def face(U, x, mu, nu, dims):
    return qmul(qmul(qmul(U[x+(mu,)], U[neighbor(x,mu,dims)+(nu,)]),
                     qinv(U[neighbor(x,nu,dims)+(mu,)])), qinv(U[x+(nu,)]))


def base_field(dims):
    U=np.zeros(dims+(4,4))
    U[...,0]=1.
    return U


def corrected_faces(U, m, dims):
    result=[]
    for x in product(*(range(n) for n in dims)):
        for mu,nu in combinations(range(4),2):
            p=face(U,x,mu,nu,dims)
            if (mu,nu)==(2,3) and x[2]==dims[2]-1 and x[3]==dims[3]-1:
                p*=(-1)**m
            result.append((x,mu,nu,p))
    return result


def check_winding(dims, lower, width):
    U0=base_field(dims)
    U1=base_field(dims)
    for y0,y1,z in product(range(dims[0]),range(dims[1]),range(dims[3])):
        theta=math.pi*min(1,max(0,(z-lower)/width))
        U1[y0,y1,dims[2]-1,z,2]=[math.cos(theta),0,0,math.sin(theta)]
    count=0
    E=0.
    for x,mu,nu,p in corrected_faces(U1,1,dims):
        target=(mu,nu)==(2,3) and x[2]==dims[2]-1 and lower<=x[3]<lower+width
        expected=math.cos(math.pi/width) if target else 1.
        assert abs(p[0]-expected)<2e-14
        if target:count+=1
        E+=1-p[0]
    M=dims[0]*dims[1]
    assert count==M*width
    assert abs(E-M*width*(1-math.cos(math.pi/width)))<1e-10
    # Exact retained orbit action: all upper retained X spins flip, and m toggles.
    for x in product(*(range(n) for n in dims)):
        for mu in range(4):
            if mu==2 and x[2]==dims[2]-1 and lower<x[3]<lower+width:
                continue
            expected=U0[x+(mu,)].copy()
            if mu==2 and x[2]==dims[2]-1 and x[3]>=lower+width:
                expected*=-1
            assert np.max(np.abs(U1[x+(mu,)]-expected))<2e-14
    return len(corrected_faces(U1,1,dims)),E


def check_flat_twist(dims):
    U=base_field(dims)
    A=np.array([0.,1.,0.,0.])
    B=np.array([0.,0.,1.,0.])
    for x in product(*(range(n) for n in dims)):
        if x[2]==dims[2]-1:U[x+(2,)]=A
        if x[3]==dims[3]-1:U[x+(3,)]=B
    values=corrected_faces(U,1,dims)
    assert all(np.max(np.abs(p-np.array([1.,0.,0.,0.])))<1e-14 for _,_,_,p in values)
    assert np.max(np.abs(qmul(qmul(qmul(A,B),qinv(A)),qinv(B))+np.array([1.,0.,0.,0.])))<1e-14
    return len(values)


def check_sharp_fair_pair(dims, lower, width):
    assert dims[3]>=2*width
    U0=base_field(dims)
    U1=base_field(dims)
    for y0,y1,z in product(range(dims[0]),range(dims[1]),range(dims[3])):
        t=(z-lower)%dims[3]
        theta0=math.pi*t/(2*width) if t<=width else math.pi*(dims[3]-t)/(2*(dims[3]-width))
        theta1=theta0
        if lower<z<lower+width:
            theta1=-math.pi*(z-lower)/(2*width)
        elif z>=lower+width:
            theta1=theta0-math.pi
        U0[y0,y1,dims[2]-1,z,2]=[math.cos(theta0),0,0,math.sin(theta0)]
        U1[y0,y1,dims[2]-1,z,2]=[math.cos(theta1),0,0,math.sin(theta1)]
    allfaces=[corrected_faces(U0,0,dims),corrected_faces(U1,1,dims)]
    energies=[]
    for faces in allfaces:
        for x,mu,nu,p in faces:
            if (mu,nu)==(2,3) and x[2]==dims[2]-1:
                ang=math.pi/(2*width) if lower<=x[3]<lower+width else math.pi/(2*(dims[3]-width))
                expected=math.cos(ang)
            else:expected=1.
            assert abs(p[0]-expected)<2e-14
        energies.append(sum(1-p[0] for _,_,_,p in faces))
    assert abs(energies[0]-energies[1])<1e-10
    for x in product(*(range(n) for n in dims)):
        for mu in range(4):
            if mu==2 and x[2]==dims[2]-1 and lower<x[3]<lower+width:
                continue
            expected=U0[x+(mu,)].copy()
            if mu==2 and x[2]==dims[2]-1 and x[3]>=lower+width:
                expected*=-1
            assert np.max(np.abs(U1[x+(mu,)]-expected))<2e-14
    return sum(len(f) for f in allfaces),energies[0]


def check_global_haar_rotation(rng, n_cases=1000):
    # Integrands are exactly preserved under the left rotation proving equal kernels.
    maximum=0.
    for _ in range(n_cases):
        spins=rng.normal(size=(12,4))
        spins/=np.linalg.norm(spins,axis=1,keepdims=True)
        a=rng.normal(size=4)
        a/=np.linalg.norm(a)
        rotated=np.array([qmul(a,u) for u in spins])
        err=float(np.max(np.abs(spins@spins.T-rotated@rotated.T)))
        maximum=max(maximum,err)
        assert err<2e-14
    return maximum


def check_fair_involution(rng, n_cases=1000):
    A=np.array([0.,1.,0.,0.])
    lower=np.array([1.,0.,0.,0.])
    upper=np.array([0.,0.,0.,1.])
    assert np.max(np.abs(qmul(qmul(A,lower),qinv(A))-lower))<1e-14
    assert np.max(np.abs(qmul(qmul(A,upper),qinv(A))+upper))<1e-14
    maximum=0.
    for _ in range(n_cases):
        spins=rng.normal(size=(12,4))
        spins/=np.linalg.norm(spins,axis=1,keepdims=True)
        rotated=np.array([qmul(qmul(A,u),qinv(A)) for u in spins])
        err=max(float(np.max(np.abs(spins@spins.T-rotated@rotated.T))),
                float(abs(lower@spins[0]-lower@rotated[0])),
                float(abs(upper@spins[-1]+upper@rotated[-1])))
        maximum=max(maximum,err)
        assert err<2e-14
    return maximum


def check_angle_energy(rng):
    checks=0
    for w in range(2,65):
        for _ in range(100):
            theta=math.pi*rng.dirichlet(np.ones(w))
            E=float(np.sum(1-np.cos(theta)))
            assert E+2e-13>=w*(1-math.cos(math.pi/w))
            checks+=1
    return checks


if __name__=='__main__':
    rng=np.random.default_rng(271828)
    geometries=[((4,4,4,9),2,2),((4,6,4,12),2,3),((6,4,5,13),2,4),((4,4,4,18),3,9)]
    winding=[check_winding(*args) for args in geometries]
    flat=[check_flat_twist(dims) for dims,_,_ in geometries]
    fair=[check_sharp_fair_pair(*args) for args in geometries]
    rotation_error=check_global_haar_rotation(rng)
    fair_error=check_fair_involution(rng)
    angle_cases=check_angle_energy(rng)
    print(json.dumps({'status':'PASS','original_4d_faces_winding':sum(x[0] for x in winding),
      'original_4d_faces_flat_twist':sum(flat),'winding_energies':[x[1] for x in winding],
      'original_4d_faces_sharp_fair_pairs':sum(x[0] for x in fair),'sharp_fair_energies':[x[1] for x in fair],
      'haar_rotation_integrand_cases':1000,'max_gram_rotation_error':rotation_error,
      'fair_band_involution_cases':1000,'max_fair_band_involution_error':fair_error,
      'angle_simplex_cases':angle_cases,'limitations':['floating arithmetic','explicit configurations, not Gibbs samples','no uniform free-energy theorem']},indent=2))
