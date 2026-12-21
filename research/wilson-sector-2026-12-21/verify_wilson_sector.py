"""Finite lattice and continuum checks for WS525–540. NumPy, SciPy.
Floating diagnostics, not interval certification or Monte Carlo sampling.
"""
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.special import k1, roots_legendre, roots_jacobi
pi=np.pi

@lru_cache(None)
def lattice(n):
    return 4*np.sin(pi*np.arange(n)/n)**2


def heat(theta,n):
    return 4*np.sin((pi*np.arange(n)+theta)/n)**2


def S(theta,N):
    a,b,c=[heat(t,n) for t,n in zip(theta,N)]
    return np.sum(np.arcsinh(.5*np.sqrt(a[:,None,None]+b[None,:,None]+c[None,None,:])))


def axis_potential(x,N):
    # Direct WT5 subtraction with paired differences instead of subtracting
    # the two full vacuum energies.
    a,b,c=map(lattice,N)
    y=b[:,None]+c[None,:]
    v=0.
    for w0,w1 in zip(a,heat(x,N[0])):
        v+=np.sum(np.arcsinh(.5*np.sqrt(w1+y))-np.arcsinh(.5*np.sqrt(w0+y)))
    return 4*v


def log_product_potential(t,N):
    # Independent integration using
    # 2 asinh(sqrt(z)/2)=average_u log(2+z-2cos u).
    # Multiply the twisted longitudinal factors before integrating.
    p,b,c=N
    y=lattice(b)[:,None]+lattice(c)[None,:]
    def integrand(v):
        u=pi*v*v
        denominator=np.sinh(p*np.arcsinh(.5*np.sqrt(y+4*np.sin(u/2)**2)))
        return 4*v*np.log1p((np.sin(t)/denominator)**2).sum()
    return quad(integrand,0,1,epsabs=4.e-12,epsrel=4.e-12)[0]


def actions(N,order):
    r,w=roots_legendre(order)
    u=(r+1)*.5
    z=.5*pi*u**2
    V=np.array([axis_potential(t,N) for t in z])
    assert min(V)>0
    g=N[1]*N[2]/N[0]
    A=np.dot(w,pi*u*np.sqrt(2*g*V))
    return A,np.sqrt(2*g*axis_potential(pi/2,N))


def sequential(cut,order):
    # WS537 via Gauss-Jacobi for sqrt(t(pi-t)) endpoint weight
    p=np.hypot(*np.mgrid[-cut:cut+1,-cut:cut+1])
    r=p[p>0]
    n=np.arange(1,cut+1)
    c=4*pi**2*np.sum(k1(2*pi*n[:,None]*r)*r,axis=1)/n
    x,w=roots_jacobi(order,.5,.5)
    t=pi*(1+x)*.5
    z=2*pi*t*(pi-t)+2*c@np.sin(n[:,None]*t)**2
    return .5*pi*np.dot(w,np.sqrt(z/(t*(pi-t))))


def direct_fourier(cut):
    # Independent raw cube sums converge from below (no Bessel functions).
    y=np.arange(-cut,cut+1,dtype=float)**2
    v=y[:,None]+y[None,:]
    n=np.arange(1,cut+1)
    q=np.array([np.sum((i*i+v)**(-2)) for i in n])
    x,w=roots_legendre(4*cut+100)
    t=pi*(x+1)*.5
    return np.dot(w,np.sqrt(4*q@np.sin(n[:,None]*t)**2))


def tilted(rng):
    # Fourier hard and soft split for the Gaussian block exponential.
    d=6
    q=np.linalg.qr(rng.normal(size=(d,d)))[0]
    eig=np.r_[rng.uniform(.02,16,4),0.,0.]
    z=rng.normal(size=d)
    y=rng.normal(size=d)
    p=np.r_[np.zeros(4),rng.normal(size=2)]
    b=np.sqrt((1+eig/2)**2-1)
    a=1/(1+eig/2+b)
    J=-.5*np.sum((z-y)**2)-.25*np.sum(eig*(z*z+y*y))
    val=J-.5*b@(y*y-z*z)+p@(z-y)
    logR=-np.arcsinh(np.sqrt(eig)*.5).sum()
    expected=logR+.5*p@p-.5*np.log(a).sum()-.5*np.sum((y-a*z+p)**2/a)
    drift=rng.normal(size=d)
    delta=rng.normal(size=(10,d))
    lhs=np.sum((delta@q+drift)**2-delta**2)*.5
    rhs=5*drift@drift+(delta.sum(axis=0)@q)@drift
    return max(abs(val-expected),abs(lhs-rhs))


def main():
    rng=np.random.default_rng(525)
    err=max(tilted(rng) for _ in range(512))
    assert err<1e-11
    print("512 hard/soft tilted blocks and moving-path actions, max error",err)
    diff=0.
    for N in [(4,4,4),(4,5,6),(6,4,5),(5,6,4)]:
        for j in range(48):
            x=rng.uniform(.03,pi-.03,3)
            full=4*(S(x,N)-S([0,0,0],N))
            V=axis_potential(x[0],N)
            assert full>=V-1e-10
            e=x.copy()
            e[j%3]=pi-e[j%3]
            assert abs(S(x,N)-S(e,N))<1e-10
            if j<8:
                diff=max(diff,abs(V-log_product_potential(x[0],N)))
    assert diff<1e-9
    print("192 wall / axis checks, 32 log-product comparisons, max error",diff)
    print("space: A_i, 2A_i, kappa_i")
    for N in [(4,4,4),(6,6,6),(8,8,8),(12,12,12),(16,16,16),(24,24,24),
              (32,32,32),(4,5,6),(5,4,6),(6,4,5)]:
        A,k=actions(N,44)
        assert abs(A-actions(N,28)[0])<2.e-8
        print(N,"%.10f %.10f %.10f"%(A,2*A,k))
        f=lambda z:2*k/np.cosh(2*k*z)
        assert abs(quad(f,-30/k,30/k)[0]-pi)<1e-9
        assert abs(quad(lambda z:f(z)**2,-30/k,30/k)[0]-4*k)<1e-9
    A=sequential(12,96)
    assert abs(A-sequential(6,64))<1e-11
    print("sequential limit %.13f %.13f"%(A,2*A))
    print("raw Fourier cube lower approximations")
    lower=[direct_fourier(n) for n in (16,32,64,128)]
    print(lower)
    assert np.all(np.diff(lower+[A])>0)
    assert abs(2*A-12.4637)<5.e-5


if __name__=="__main__":
    main()
