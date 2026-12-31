"""Deterministic checks for MI3, MI6, LA1/2 and BT. Not Wilson samples."""
from math import pi, exp, sqrt, log1p
from itertools import product
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad
from scipy.special import eval_chebyu, eval_gegenbauer, gammainc, ndtr, gammaln
from scipy.optimize import brentq

def near(a,b,tol=3e-10):
    assert norm(np.asarray(a)-b) <= tol*(1+norm(b)), (a,b)

def irrep(n):
    p = np.diag(np.sqrt(np.arange(1,n+1)*np.arange(n,0,-1)),1)
    a = np.array([1j*(p+p.T),p-p.T,1j*np.diag(np.arange(n,-n-1,-2))])
    near(-sum(t@t for t in a),n*(n+2)*np.eye(n+1))
    for i in range(3):
        near(a[i]@a[(i+1)%3]-a[(i+1)%3]@a[i],-2*a[(i+2)%3])
    return a

def cross(u,v,b):
    return sum(b[j,i]*np.kron(u[i],v[j]) for i,j in product(range(3),repeat=2))

def trace_pair():
    rng=np.random.default_rng(302041)
    for j,k in product(range(8),repeat=2):
        u,v=irrep(j),irrep(k)
        for _ in range(4):
            b,c=rng.normal(size=(2,3,3))
            h,l=cross(u,v,b),cross(u,v,c)
            near(h-h.conj().T,np.zeros_like(h))
            near(h.trace(),0)
            a=j*(j+2)*k*(k+2)/9
            near((h@l).trace()/len(h),a*(b*c).sum())
            near((np.trace((h+l)@(h+l))-np.trace(h@h)-np.trace(l@l))/(2*len(h)),a*(b*c).sum())
    print("MI3 256 tensor trace checks")

def radial(t,n=640):
    th=(np.arange(n)+.5)*pi/n
    x=np.cos(th)
    p=grad=lap=0.
    for j in range(36):
        l=j*(j+2)
        w=(j+1)*exp(-.5*t*l)
        p=p+w*eval_chebyu(j,x)
        lap=lap-l*w*eval_chebyu(j,x)
        if j: grad=grad+2*w*eval_gegenbauer(j-1,2,x)*np.sin(th)
    assert min(p)>0 and min(grad)>0
    w=2*np.sin(th)**2/n
    near(w@p,1.)
    near(w@lap,0.)
    near(w@(p*np.cos(th)),exp(-1.5*t))
    near(w@(grad*np.sin(th))/3,exp(-1.5*t))
    u=w@(grad**2/p)/3
    v=w@(lap**2/p)
    h=(w@grad)**2/6
    # cos angle of independent directions is uniform on [-1,1].
    near(quad(lambda x: abs(x)/2,-1,1)[0]*(w@grad)**2/3,h)
    assert exp(-3*t)<h<u/2
    return np.array([u,v,h])

def radial_tv(k,c):
    if not c: return 0.
    x=.5*k*(1+c)*log1p(c)/c
    near(x*c/(1+c),.5*k*log1p(c))
    tv=gammainc(k/2,x)-gammainc(k/2,x/(1+c))
    def density(y):
        return exp((k/2-1)*np.log(y)-y-gammaln(k/2))
    check=quad(lambda y:density(y/(1+c))/(1+c)-density(y),x,np.inf,epsabs=1e-12)[0]
    near(tv,check)
    return tv

def av(fn):
    return quad(lambda x: exp(3.5*np.log(x)-x-gammaln(4.5))*fn(2*x),0,np.inf,
                epsabs=2e-12,epsrel=3e-12)[0]

def limit(t,j,ell):
    u,v,h=radial(t)
    near([u,v,h],radial(t,384))
    s=t*j/9
    near(av(lambda x:s*x),t*j)
    near(av(lambda x:(s*x)**2),11*(t*j)**2/9)
    shift=sqrt(ell)*v*s/18
    same=sqrt(ell*s)*u
    # Solve by comparing densities under a positive translation mixture.
    def logdiff(z):
        return av(lambda x:exp(-.5*(z-shift*x)**2))-exp(-.5*z*z)
    y=brentq(logdiff,0,10)
    mix=ndtr(y)-av(lambda x:ndtr(y-shift*x))
    assert all(sign*logdiff(y+sign*.025)>0 for sign in [-1,1])
    direct=radial_tv(9,same**2)
    sign=radial_tv(1,3*ell*s*h*h)
    common=radial_tv(1,same**2)
    pub1=av(lambda x: 2*ndtr(.5*same*sqrt(x))-1)
    pub2=av(lambda x: 2*ndtr(.5*shift*x)-1)
    assert 0<sign<common<direct<pub1<1 and 0<mix<pub2<1, (t,j,ell,sign,common,direct,pub1,mix,pub2)
    if t==1.0 and j==.5 and ell==1.0:
        print("illustrative t,J,ell",t,j,ell,"U,V,H",u,v,h)
        print("directions, joint classes, bit, traces, public1, public2",
              " ".join("%.10g"%x for x in [direct,common,sign,mix,pub1,pub2]))

def charge():
    rng=np.random.default_rng(873)
    for _ in range(2000):
        z,w=rng.normal(size=(2,4))
        z=z/norm(z)
        w=w/norm(w)
        diff=(z@w)-(z[0]*w[0]-z[1:]@w[1:])
        near(diff,2*z[1:]@w[1:])
        avg=np.zeros((3,3))
        m=rng.normal(size=(3,3))
        for i in range(3):
            r=np.roll(np.eye(3),i,axis=0)
            for a,b in product([-1,1],repeat=2):
                h=r@np.diag([a,b,a*b])
                avg+=h@m@h.T/12
        near(avg,np.eye(3)*np.trace(m)/3)
    print("BT1,5 2000 reconnects and 24000 rotations")

if __name__=="__main__":
    trace_pair()
    charge()
    for v in product([.5,.75,1.,1.5],[.25,.5],[.5,1.,2.]):
        limit(*v)
    print("24 heat, Gaussian and chi-square calibrations, illustrative only")
