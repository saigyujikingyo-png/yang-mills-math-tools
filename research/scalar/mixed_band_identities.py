"""Checks of reflection, two-arm score, weighted divergence, and physical taper limits."""

from itertools import product
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import solve_banded
from scipy.special import roots_chebyu


def two_arm_circle():
    m,b,beta=48,3,1.35
    grid=2*np.pi*np.arange(m)/m
    diff=grid[:,None]-grid[None,:]
    trans=np.exp(beta*np.cos(diff))
    trans/=trans[0].sum()
    offsets=[0,m//3,m//4,m//3+m//4]
    signs=np.array([1.,-1.,-1.,1.])
    source=np.eye(m)[:,offsets]/4
    plus,minus=source.sum(axis=1),source@signs
    P=[np.linalg.matrix_power(trans,j) for j in range(2*b+1)]
    s,c=[p@plus for p in P],[p@minus for p in P]
    norm=s[b]@s[b]
    mass=s[b]**2/norm
    g=c[b]/s[b]
    u=mass@g**2
    h=np.cos(grid[:,None]-grid[offsets])@signs/4
    v=-np.sin(grid[:,None]-grid[offsets])@signs/4
    rawmark=source*4
    for k in (1,2):
        w=0. if k==1 else .5
        eta=.6
        labels=signs[None,None,:]
        # Conditional short arm has indices (x two steps before, y one step before, label).
        base=(P[b-2]@rawmark)[:,None,:]*trans[:,:,None]
        early=h[:,None,None] if k==2 else h[None,:,None]
        pre_score=(c[b-k]/s[b-k])[:,None,None] if k==2 else (c[b-k]/s[b-k])[None,:,None]
        a=d=bochner=base_bound=ar=actual=post=0.
        for j,z in enumerate(grid):
            law=base*trans[:,j][None,:,None]
            law/=law.sum()
            avg=lambda f: np.sum(law*f)
            central=-beta*np.sin(z-grid)[None,:,None]
            neighbor=-beta*(np.sin(grid-z)[None,:]+np.sin(-diff))[:,:,None]
            ca=central+w*neighbor
            vl=v[j]
            # f0 = -div(v) - v times log density gradient, v'=-h.
            mean_score=avg(ca)
            conditional=(h[j]-2*vl*mean_score)**2+2*vl**2*(avg(ca**2)-mean_score**2)
            d+=mass[j]*conditional
            bochner+=mass[j]*(h[j]**2+2*beta*vl**2*((1-w)**2*avg(np.cos(z-grid)[None,:,None])
                                                        +w**2*avg(np.cos(diff)[:,:,None])))
            cov=lambda f,t: avg(f*t)-avg(f)*avg(t)
            derivative=cov(labels,central)
            spectral=np.fft.ifft(1j*np.fft.fftfreq(m,d=1/m)*np.fft.fft(g)).real
            assert_allclose(derivative,spectral[j],atol=5e-12)
            a+=mass[j]*vl*derivative
            ar+=mass[j]*vl*cov(labels-eta*early,central)
            base_bound+=mass[j]*(2*eta*cov(labels,early)-eta**2*cov(early,early))
            actual+=mass[j]*(avg(pre_score**2)-avg(pre_score)**2)
            post_score=(c[b+k]/s[b+k])[:,None,None] if k==2 else (c[b+k]/s[b+k])[None,:,None]
            post+=mass[j]*avg((g[j]-post_score)**2)
        assert_allclose(d,bochner,atol=3e-13)
        assert 0<a*a/d<=post<=actual and base_bound+ar*ar/d<=actual
        assert 0<a*a/(u*d)<=post/u<=actual/(u+actual)
        print(f"Positive four-label circle, k={k}: post {post:.9g}, pre {actual:.9g}, "
              f"current {a*a/d:.9g}, residual improvement {ar*ar/d:.9g}")


def su2_curvature():
    # Product of independent Haar links on one genuine plaquette, with its magnetic Wilson weight.
    p,weights=roots_chebyu(100)
    for beta in (.1,2.510363,8.):
        w=weights*np.exp(beta*p)
        avg=lambda x: w@x/w.sum()
        direct=16*avg((3*p-beta*(1-p**2))**2)
        curvature=16*avg(2+p**2+beta*p*(1-p**2))
        assert_allclose(direct,curvature,atol=3e-12)
    def mul(x,y):
        return np.r_[x[0]*y[0]-x[1:]@y[1:],x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])]
    def inv(x):return x*np.array([1.,-1.,-1.,-1.])
    def expq(x):
        length=np.linalg.norm(x)
        return np.r_[np.cos(length),np.sinc(length/np.pi)*x]
    rng=np.random.default_rng(7363921)
    for mask in product([0,1],repeat=4):
        links=rng.normal(size=(4,4))
        links/=np.linalg.norm(links,axis=1)[:,None]
        vec=rng.normal(size=(4,3))
        def hol(step):
            w=np.array([1.,0.,0.,0.]); transported=[]
            for g,v,b in zip(links,vec,mask):
                q=mul(expq(step*v),g)
                if b:w=mul(w,inv(q))
                transported.append(mul(mul(w,np.r_[0.,(-1 if b else 1)*v]),inv(w))[1:])
                if not b:w=mul(w,q)
            return w,np.asarray(transported)
        W,aa=hol(0.)
        term=W[0]*np.linalg.norm(aa.sum(axis=0))**2
        term+=2*sum(W[1:]@np.cross(aa[i],aa[j]) for i in range(4) for j in range(i+1,4))
        size=.0007
        traces=np.array([hol(j*size)[0][0] for j in (-2,-1,0,1,2)])
        direct=np.array([1.,-16.,30.,-16.,1.])@traces/(12*size**2)
        assert_allclose(term,direct,atol=3e-8)
    print("Genuine SU(2) magnetic plaquette Hessian, weighted divergence and all 16 orientation checks passed.")


def physical_gaussian():
    for Et in (.03,.7,3.):
        for k in (1,3,16,128):
            x=Et/k;r=np.exp(-x)
            # Pinned endpoints. In stationary unit-variance time units this is the interior precision.
            d=2*k-1
            prec=np.zeros((3,d))
            prec[1]=(1+r*r)/(1-r*r)
            prec[0,1:]=prec[2,:-1]=-r/(1-r*r)
            center=np.eye(1,d,k-1).ravel()
            column=solve_banded((1,1),prec,center)
            shape=column/column[k-1]
            assert_allclose(column[k-1],np.tanh(Et),rtol=8e-11)
            assert_allclose(shape,np.sinh(x*(k-abs(np.arange(1-k,k))))/np.sinh(Et),atol=1e-11)
            triangle=np.maximum(0,1-np.abs(np.arange(-k,k+1))/k)
            energy=np.sum((triangle[1:]-r*triangle[:-1])**2)/(1-r*r)
            analytic=(2*r/k+(1-r)**2*(2*k*k+1)/(3*k))/(1-r*r)
            assert_allclose(energy,analytic,rtol=2e-13)
        limit=Et/(1+Et**2/3)
        print(f"Gaussian physical band Et={Et}: optimal {np.tanh(Et):.9f}, "
              f"triangle continuum {limit:.9f}, single-slice {np.tanh(Et/128):.9f} at k=128")


if __name__=="__main__":
    two_arm_circle()
    su2_curvature()
    physical_gaussian()
