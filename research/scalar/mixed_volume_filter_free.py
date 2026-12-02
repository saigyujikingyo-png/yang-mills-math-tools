"""Spatial heat filter on the leading massive real-scalar posterior, in three dimensions."""

from math import factorial, pi, sqrt
import numpy as np
from scipy.integrate import quad


def corner_average(y):
    # Four times the angular average equals 1 - 2 j0(y) + j0(sqrt(2) y).
    if abs(y)<.25:
        return sum((-1)**n*(2**n-2)*y**(2*n)/factorial(2*n+1) for n in range(2,9))/4
    return (1-2*np.sinc(y/pi)+np.sinc(sqrt(2)*y/pi))/4


def radial(b,m,m0,s=1.,t=.6,cutoff=.7):
    def integral(fun):
        return quad(fun,0,np.inf,epsabs=2e-13,epsrel=2e-12,limit=160)[0]
    def density(p):
        return 4*pi*p*p*corner_average(s*p)*(-np.expm1(-2*t*np.hypot(m,p)))
    def scaled_score(p):
        om=np.hypot(m,p)
        return 2*np.exp(-b*p*p/(om+m))/(-np.expm1(-2*b*om))
    # Work in p sqrt(b/m) and cancel the common small low-momentum power before integration.
    scale=sqrt(m/b)
    def moment(mode):
        def integrand(z):
            p=scale*z
            a=scaled_score(p)
            f=np.exp(-.5*p*p/cutoff**2)
            adaptive=np.exp(-.5*m*z*z/m0)
            coeff={"aa":a*a,"af":a*f,"ah":a*adaptive,"hh":adaptive**2}[mode]
            return density(p)*coeff/scale**6
        return integral(integrand)
    aa,af,ah,hh=[moment(key) for key in ("aa","af","ah","hh")]
    ff=integral(lambda p:density(p)*np.exp(-p*p/cutoff**2))
    fixed=scale**7*af**2/(aa*ff)
    running=ah**2/(aa*hh)
    K=s**4*(-np.expm1(-2*t*m))/16
    constant=32*pi**1.5*K/ff
    return fixed,running,constant


def box(P,b,m,m0,s=1.,t=.6,cutoff=.7):
    # Common factor 1/(3-volume) and the half-mode convention cancel in a cosine squared.
    limit=int(np.ceil(6*max(cutoff,sqrt(m0/b),sqrt(m/b))*P/(2*pi)))
    p=np.arange(-limit,limit+1)*2*pi/P
    x,y=np.meshgrid(p,p,indexing="ij")
    pxy=x*x+y*y
    angle=np.sin(s*x/2)**2*np.sin(s*y/2)**2
    aa=af=ff=ah=hh=lowest=0.
    for j,z in enumerate(p):
        p2=pxy+z*z
        om=np.sqrt(m*m+p2)
        a=2*np.exp(-b*p2/(m+om))/(-np.expm1(-2*b*om))
        nu=angle*(-np.expm1(-2*t*om))
        f=np.exp(-p2/(2*cutoff**2))
        h=np.exp(-b*p2/(2*m0))
        aa+=np.sum(nu*a*a);af+=np.sum(nu*a*f);ff+=np.sum(nu*f*f)
        ah+=np.sum(nu*a*h);hh+=np.sum(nu*h*h)
        if j==limit:
            lowest+=sum(nu[limit+i,limit+j]*a[limit+i,limit+j]**2
                        for i in (-1,1) for j in (-1,1))
    return af*af/(aa*ff),ah*ah/(aa*hh),lowest/aa


def band_current(B,m,m0,t,s=1.):
    scale=sqrt(m/B)
    def moment(z,which):
        p=scale*z
        om=np.hypot(m,p)
        common=4*pi*z*z*corner_average(s*p)/scale**4
        a=2*np.exp(-B*p*p/(om+m))/(-np.expm1(-2*B*om))
        f=np.exp(-.5*m*z*z/m0)
        tau=np.tanh(om*t)
        q=1/(om*t)+om*t/3
        return common*(a*a,a*f*tau,f*f*tau,a*f,f*f*q)[which]
    aa,af,ff,at,ft=[quad(moment,0,np.inf,args=(j,),epsabs=2e-12,epsrel=2e-12)[0] for j in range(5)]
    return af**2/(aa*ff),at**2/(aa*ft)


if __name__=="__main__":
    m,m0=.6,1.2
    limit=(2*sqrt(m*m0)/(m+m0))**7
    for P in (24,48,96,192):
        b=.375*P
        v=box(P,b,m,m0)
        print(f"P={P:3}, leading-mode box efficiencies: fixed {v[0]:.8f}, running {v[1]:.8f}, "
              f"four lowest modes {v[2]:.8f}")
    for b in (32,128,512,4096,32768):
        fixed,h,cf=radial(b,m,m0)
        print(f"b={b:5}, continuum momentum integral: scaled fixed {fixed*(b/m)**3.5/cf:.8f}, "
              f"running {h:.8f}, target {limit:.8f}")
    assert abs(fixed*(b/m)**3.5/cf-1)<.001
    assert abs(h-limit)<.0002
    for mass_ratio in (.5,1,2):
        _,out,_=radial(16384,m,m*mass_ratio)
        target=(2*sqrt(mass_ratio)/(1+mass_ratio))**7
        assert abs(out-target)<.001
    for test in (m,m0):
        ou,triangle=band_current(32768,m,test,1.5)
        share=(2*sqrt(m*test)/(m+test))**7
        target=np.array([np.tanh(1.5*m),1.5*m/(1+(1.5*m)**2/3)])*share
        np.testing.assert_allclose([ou,triangle],target,atol=.00022,rtol=0)
        print(f"Full free-field band-current relative lower functions at m0={test}: "
              f"{ou:.7f}, {triangle:.7f}, limiting {target}")
