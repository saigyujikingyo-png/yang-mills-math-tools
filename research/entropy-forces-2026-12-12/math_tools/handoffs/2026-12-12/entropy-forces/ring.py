#!/usr/bin/env python3
"""SU(2) pure gauge theory in one spatial dimension. No simulation or writes."""
import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss


def grid(n):
    j=np.arange(n)
    th=(j+1)*np.pi/(n+1)
    sn=np.sin(th)
    w=2*sn**2/(n+1)
    m=(j+1)[None,:]
    a=th[:,None]*m
    U=np.sin(a)/sn[:,None]
    dU=(np.cos(a)*m-U*np.cos(th[:,None]))/sn[:,None]
    assert np.max(abs(U.T@(w[:,None]*U)-np.eye(n))) < 1e-12
    return w,U,dU,j*(j+2)


def heat(x,att,U,w):
    h=(U*att[None,:])@(U.T*w[None,:])
    return np.einsum("ij,...j->...i",h,x,optimize=True)


def ent(x,y,w):
    ratio=x/y
    assert min(x.min(),y.min())>0
    return (w*x*np.log(ratio)).sum()


def trial(beta,L,n,M=20,d=48):
    assert n%2==0 and n>=4
    w,U,dU,c=grid(M)
    a=ive(np.arange(1,M+1),beta)/ive(1,beta)
    r=a**(L*n//2)
    K=(U*r)@U.T
    assert K.min()>0
    Z=r@r
    S2=2*np.log(Z)-np.log((r*r)@(r*r))
    p=K*K/Z
    b=p@w
    assert abs(w@b-1)<1e-12
    wt=w[:,None]*w
    I=ent(p,b[:,None]*b,wt)
    pop=r**2/Z
    nz=pop>0
    H=-(pop[nz]@np.log(pop[nz]))
    assert np.log(Z)<=I+1e-13 and I<=H+1e-13
    assert H <= (n*np.log(np.sum(a**(L*(n-1))))-(n-1)*np.log(Z))+1e-12
    # Observe noisy first holonomy while keeping second fixed. All tree coordinates
    # are known and Haar, so right or left noise has the same projected law.
    C=U.T@(w[:,None]*p)
    def at(s):
        h=np.exp(-s*c)[:,None]*C
        P=U@h
        B=P@w
        dP=dU@h
        force=dP/P-((dP@w)/B)[:,None]
        return ent(P,B[:,None]*b,wt), np.sum(wt*P*force**2)
    u,v=leggauss(d)
    J=sum(l*at(.5*(1+x))[1] for l,x in zip(v,u))*.5
    assert abs(J-(I-at(1.)[0]))<3e-9
    assert .79*I-1e-11<=J<=I+1e-11
    # Two independent short circles and one ordinary twice-as-long circle.
    x,y,z,t=np.ix_(np.arange(M),np.arange(M),np.arange(M),np.arange(M))
    ref=p[x,y]*p[z,t]
    cross=p[y,z]*p[t,x]
    H4=np.sqrt(ref*cross)
    haar=w[x]*w[y]*w[z]*w[t]
    aff=(haar*H4).sum()
    assert abs(aff-np.exp(-S2))<1e-12
    R=H4/aff
    assert max(abs(ent(R,g,haar)-S2) for g in (ref,cross))<3e-12
    full=now=0.
    for j in (4,3,2,1):
        # R and ref are densities on the first j variables.
        D=ent(R,ref,haar)
        T=ent(heat(R,np.exp(-c),U,w),heat(ref,np.exp(-c),U,w),haar)
        M0=R@w
        M1=ref@w
        haar=haar.sum(axis=-1)
        D0=ent(M0,M1,haar)
        assert D-T>=.79*(D-D0)-1e-12 and D-T<=D-D0+1e-12
        full+=D-D0
        now+=D-T
        R,ref=M0,M1
    assert abs(full-S2)<1e-12 and abs(R-1)<1e-12
    return np.array([Z,S2,I,H,J,now])


if __name__=="__main__":
    print("SU(2) spatial ring L=4, finite character/quadrature diagnostic")
    print("beta n   logZ      S2       I       H       J2       J4")
    for beta in (8,12,16,24):
        for n in (4,6):
            r=trial(beta,4,n,20,56)
            q=trial(beta,4,n,28,72)
            assert np.max(abs(r-q))<1e-6
            q[0]=np.log(q[0])
            print(beta,n,*("%.8f"%x for x in q))
    print("matched SU(2) rings, two and four cuts")
