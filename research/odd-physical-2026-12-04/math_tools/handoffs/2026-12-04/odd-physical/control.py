"""Exact rational compact tests, angular/Ritz checks, specified-phase controls and GFF integrals."""
from fractions import Fraction as F
from itertools import product
from math import pi, sqrt, log
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_genlaguerre,roots_legendre

def tail(power):
    # 25**power is exactly 5**(2*power) for all half-integral powers in this calculation.
    return 5**int(2*power)*F(3,8)**25/(1-power/25)

def ball_certificate(n):
    g=F(3*n,2)
    a=F(1,2) if n==1 else F(1,4)+F(7,44)
    gamma_lower=F(17,20) if n==1 else F(2)
    err=F(2,3)*(tail(g)+tail(g+2))/gamma_lower
    k=F(3,10) if n==1 else F(1,2)
    d0,d1,d2=1,g,g*(g+1)
    u=2*a*g/3-k*d0-err
    v=2*a*g*(g+1)/3-k*d1
    w=2*a*g*(g+1)*(g+2)/3-k*d2-err
    assert u>0 and w>0 and u*w>v*v
    return float(err),float(u*w-v*v)

def rayleigh():
    for n in (1,2):
        g=1.5*n
        a=(1+2*(n-1)/pi)/2**n
        ans=[]
        for k in (1,2,3,8,32,128):
            # Symmetric tridiagonal Jacobi versus roots of the orthogonal polynomial.
            i=np.arange(k);off=np.sqrt((i[1:])*(i[1:]+g-1))
            J=np.diag(2*i+g)+np.diag(off,1)+np.diag(off,-1)
            x=eigh(J,subset_by_index=[0,0],eigvals_only=True)[0]
            ref=roots_genlaguerre(k,g-1)[0][0]
            assert abs(x-ref)<4e-13
            ans.append((k,float(2*a*x/3)))
        assert abs(ans[1][1]-2*a*(g+1-sqrt(g+1))/3)<1e-13
        print("particles",n,"ball bound (tail,det)",ball_certificate(n),"half-space K and coefficient",ans)

def quadrature(T,R=1,nodes=110):
    xi,wi=roots_legendre(nodes)
    q=(xi+1)*12;qw=wi*12
    ucap=min(92.,T)
    u=(xi+1)*ucap/2;uw=wi*ucap/2
    p=q/np.sqrt(T);mu=1+u[None,:]/T
    energy=np.sqrt(mu**2+p[:,None]**2)
    exponent=(2*u[None,:]+u[None,:]**2/T+q[:,None]**2)/(energy+1)
    i1=(np.exp(-exponent)/(2*energy))@uw
    ih=(np.exp(-exponent/2)/(2*energy))@uw
    # omit the common exp and 1/T factors of I_T, I_{T/2}.
    i0=(np.arcsinh(2/p)-np.arcsinh(1/p))/2
    z=p*R
    angular=np.where(abs(z)<.075,z*z*(1/3-z*z/60+z**4/2520-z**6/181440),2*(1-np.sinc(z/pi)))
    mass=qw*q*q
    return T/R**2*np.dot(mass,angular*ih**2/i0)/np.dot(mass,i1)

def blind():
    out=[]
    for t in (64,512,4096,32768):
        v=quadrature(t);v2=quadrature(t,nodes=160)
        assert abs(v-v2)<2e-9
        out.append((t,v))
    assert abs(out[-1][1]-4/log(2))<.002
    print("GFF T² L/(R²D)",out,"limit",4/log(2))

def phase():
    rng=np.random.default_rng(370029)
    count=0
    for rank,k in product((1,2,3,4),(1,2,3)):
        for _ in range(12):
            S=rng.normal(size=(5,rank,4)); N=rng.normal(size=(5,rank,k))
            G=np.swapaxes(S,-1,-2)@S
            C=np.swapaxes(S,-1,-2)@N
            s=.17; A=G+s*np.eye(4)
            B=np.linalg.solve(A,C)
            b=np.linalg.solve(A.mean(0),C.mean(0))
            lhs=(np.swapaxes(C,-1,-2)@B).mean(0)-C.mean(0).T@b
            diff=B-b; rhs=(np.swapaxes(diff,-1,-2)@A@diff).mean(0)
            assert np.linalg.norm(lhs-rhs)<3e-12 and np.linalg.eigvalsh(rhs).min()>-1e-12
            count+=1
    for i,j in product(range(1,20),range(1,20)):
        l,e=F(i,13),F(j,17)
        loss=e/(l+e)
        assert loss==(1-l/(e+l))
        if l<=e:assert 2*loss>=1
        for p in (1,3,8):
            used=sum(l/(l+e/2**(k+1))-l/(l+e/2**k) for k in range(p))
            assert used+e/2**p/(l+e/2**p)==loss
    print("Phase price:",count,"matrix families; 1083 exact prefix and tail identities")
if __name__=="__main__":
    rayleigh();blind();phase()
