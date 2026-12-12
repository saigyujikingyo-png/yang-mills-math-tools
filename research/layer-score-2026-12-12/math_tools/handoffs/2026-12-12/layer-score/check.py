#!/usr/bin/env python3
"""Independent same-box Fisher, activation, quadrature and sharpness checks."""
from fractions import Fraction as Fr
import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss


def close(x,y,tol=1e-11):
    assert np.max(abs(np.asarray(x)-np.asarray(y)))<tol, (np.max(abs(x-y)),tol)


def experiment(matrix,n,sigma):
    # e^(-s matrix) with strictly positive entries. Subtract thermal mean.
    R,t,u,v,a=16.,2.,3.,8.-2*sigma,1./n
    e,U=np.linalg.eigh(np.array(matrix,dtype=float))
    e-=np.min(e)
    e-=e@np.exp(-R*e)/np.exp(-R*e).sum()
    assert abs(round(n*sigma)-n*sigma)<1e-12 and v>6
    def K(l,d=0):
        return (U*(np.exp(-np.asarray(l)[...,None]*e)*(-e)**d)[...,None,:])@U.T
    def Z(l,d=0):
        return np.dot(np.exp(-l*e),(-e)**d)
    def W(l):
        return (K(l)+K(l+sigma))/2
    def f(l):
        return (K(l+sigma)-K(l))/(sigma*W(l))
    def z(y,d=0):
        return Z(R+y,d)/Z(R)
    N=(z(-sigma)+2+z(sigma))/4
    base=Z(R)*N
    B=(z(sigma)+z(-sigma)-2)/(sigma**2*N)
    V=(z(sigma,1)-z(-sigma,1))/(2*sigma*N)
    J=np.log(Z(t)*Z(2*R-t)/Z(R)**2)
    def moment(l):
        return (W(l)*W(R-sigma-l)*f(l)**2).sum((-1,-2))/base
    grid=np.arange(round(u*n),round(v*n)+1)/n
    l=grid[:-1]
    c=R-sigma-l
    assert K(a).min()>0 and W(grid).min()>0 and W(c-a).min()>0
    A=moment(grid)
    w=A-B
    assert w.min()>-1e-10 and np.max(np.diff(w))<=1e-11
    om=W(l)[:,:,:,None]*K(a)[None,None,:,:]*W(c-a)[:,:,None,:]/base
    p=W(l)*W(c)/base
    pn=W(l+a)*W(c-a)/base
    close(om.sum(-1),p)
    close(om.sum(-2),pn)
    fl=f(l)
    fn=f(l+a)
    close((om*fl[:,:,:,None]).sum(-2),pn*fn)
    close((om*(fl[:,:,:,None]-fn[:,:,None,:])**2).sum((1,2,3)),-np.diff(A))
    close((fl*W(l)*((K(c,1)+K(c+sigma,1))/2)).sum((1,2))/base,V)
    close((fl*W(l)*W(c)*f(c)).sum((1,2))/base,B)
    H2=((np.sqrt(om)-np.sqrt(om.swapaxes(-1,-2)))**2).sum((1,2,3))
    H=np.sqrt(H2)
    D=H2.sum()
    diff=((pn-p)*fl).sum((1,2))
    m=np.sqrt((pn*(fl-fn)**2).sum((1,2)))
    assert np.all(abs(diff)<=H*(np.sqrt(np.maximum(-np.diff(A),0))+m)+3e-13)
    r=l-u
    resid=np.maximum(a*w[:-1]-diff,0)+H*m
    error=r@resid
    X=a*r@w[:-1]
    Y=a*r.sum()*w[-1]
    close(r**2@(-np.diff(A)),2*X-a*a*w[1:-1].sum()-r[-1]**2*w[-1])
    assert X+Y<=2*(D+error)+1e-10
    L,U2=.5,1.
    far=R-sigma-np.where(l<=6,L+U2,2*a)-l
    assert far.min()>v
    Dfull=w[:-1]+moment(far)-B
    assert Dfull.min()>-1e-11
    total=a*r@Dfull
    assert total<=X+Y+1e-10
    def law(b):
        return np.einsum("ij,jk,kl,li->ijkl",K(L),K(b),K(U2),K(R-L-U2-b))/Z(R)
    rng=np.random.default_rng(310)
    for b in (3.,3.25,4.,4.75,5.,5.5,6.):
        y=R-sigma-L-U2-b
        P=np.einsum("ij,jk,kl,li->ijkl",K(L),W(b),K(U2),W(y))/base
        F=f(b)[None,:,:,None]
        G=f(y).T[:,None,None,:]
        close(P.sum(),1.)
        close(np.sum(P*F*G),B)
        cost=moment(b)+moment(y)-2*B
        close(np.sum(P*(F-G)**2),cost)
        close(P*(F-G),(law(b+sigma)-law(b))/(sigma*N))
        obs=rng.standard_normal(P.shape)
        lhs=np.sum(obs*(law(b+sigma)-law(b)))**2
        rhs=sigma**2*N**2*np.sum(P*(obs-np.sum(P*obs))**2)*cost
        assert lhs<=rhs+1e-14
    # The original g_u excludes a one-sided relative entropy.
    short=K(u)
    long=K(R-u)
    mu=short*long/Z(R)
    ref=short**2/Z(2*u)
    gc=np.sum(mu*np.log(short/long))
    close(gc,np.log(Z(2*u)/Z(R))-np.sum(mu*np.log(mu/ref)))
    assert gc<=J
    ang=0
    for x,y in [(3.5,4.),(4.,4.5),(4.5,5.),(5.,6.)]:
        affinity=np.sqrt(law(x)*law(y)).sum()
        ang+=4*np.arccos(min(1.,affinity))**2/np.log((y-u)/(x-u))
    print("%4d %.6f  %.9f %.9f %.9f %.9f %.9f %.9f"%(n,sigma,ang,total,2*D,2*error,gc,J))
    # Sample numerical inequalities; only the correction using D+error is exact at finite n.
    assert ang<gc and total<J and 2*D<J
    return error


def ibp():
    # First coordinate x of S^3 Haar; conditional direction of other coordinates
    # is uniform on S^2. The SO(3) test is in the adjoint (quotient) representation.
    k=192
    t=np.pi*np.arange(1,k+1)/(k+1)
    x=np.cos(t)[:,None]
    z,c=leggauss(64)
    weight=(np.sin(t)**2)[:,None]*c[None,:]/(k+1)
    count=0
    for adj in (False,True):
        metric=3./8 if adj else 1.
        def phi(x):
            return (4*x*x-1)/3. if adj else x
        def deriv2(x):
            return metric*(1-x*x)*((8*x/3)**2 if adj else 1)
        v=1-phi(x)
        for beta in (1.,2.299188,2.510363,7.):
            for s in (.125,.25,.375,.5,.75,1.):
                lam=beta/s
                E0=weight*np.exp(-lam*v)
                bar=(v*E0).sum()/E0.sum()
                for rho in (-1.,-.625,0.,.625,1.):
                    y=rho*x+np.sqrt((1-rho*rho)*(1-x*x))*z
                    for q in (0.,.65,1.):
                        amp=q*beta*(1+4*s)
                        w=weight*np.exp(-lam*v+amp*phi(y))
                        w=w/w.sum()
                        ref=lam**2*((w*v).sum()-bar)/beta
                        raw=(lam**2*(v-deriv2(x)/2-bar)+1.5*lam*phi(x)
                             +.5*(amp**2*deriv2(y)-3*amp*phi(y)))/beta
                        close((w*raw).sum(),ref,2e-9)
                        if not adj:
                            radius=np.sqrt(max(0.,lam**2+amp**2+2*lam*amp*rho))
                            mean=0. if radius<1e-10 else (ive(2,radius)/ive(1,radius))*(lam+amp*rho)/radius
                            expected=(ive(2,lam)/ive(1,lam)-mean)*lam**2/beta
                            close(expected,ref,2e-9)
                            assert -2<=expected<=(9+np.sqrt(17))*beta
                        count+=1
    print("conditional integral checks (SU2 and SO3)",count)


def sharp():
    t=Fr(7,25)
    c=1+4*t
    old=c*c+Fr(3,2)*c/(1-c*t)
    assert old<13 and 1/t**2<13
    assert 4*(1+t+4*t*t)-3*(1+4*t)==(4*t-1)**2
    assert 2/(1/(.5*(1+np.sqrt(17))))**2<9+np.sqrt(17)+1e-13
    print("small s rational bounds",old,1/t**2)
    star=2/(np.sqrt(17)+1)
    def A(x):
        return ive(2,x)/ive(1,x)
    for beta in (100,1000,10000,100000):
        b=beta/.25
        lower=(A(b)-A(b+2*beta))*b*b/beta
        s=star+1/np.sqrt(beta)
        up=(A(beta/s)+A(beta*(1+4*s-1/s)))/s**2
        assert -2<lower<-1.95 and up<9+np.sqrt(17)
        print("beta, aligned, opposed/beta",beta,"%.8f %.8f"%(lower,up))
    assert abs(lower+2)<1e-4 and up>12.8


if __name__=="__main__":
    print("n=1/a, sigma, angular sum, integrated score, twice swap, finite correction, g_u, J")
    for mat in ([[2.,-1.25,-.45],[-1.25,1.9,-.55],[-.45,-.55,1.3]],
                [[1.1,-.12,-.13],[-.12,.98,-.23],[-.13,-.23,1.21]],
                [[.3,-.064,-.04],[-.064,.39,-.09],[-.04,-.09,.48]]):
        errors=[experiment(mat,n,sig) for n,sig in [(32,.25),(128,.125),(512,.0625),(2048,.03125)]]
        assert errors[-1]<errors[0]
    ibp()
    sharp()
    print("PASS")
