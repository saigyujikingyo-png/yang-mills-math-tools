"""Check the 4D spectral ratios and the odd spatial profile in a scalar model."""
from math import exp,sqrt,pi
import numpy as np,json
from scipy.integrate import quad
from scipy.special import kve
def g(m,t):
    # Remove exp(-mt).
    if not m:return 1/(4*pi**2*t*t)
    return m*kve(1,m*t)/(4*pi*pi*t)
def bessel(m,t):
    return quad(lambda y:exp(-y)*sqrt(y*(2*m*t+y)),0,np.inf,epsabs=2e-12,epsrel=2e-12)[0]/(4*pi*pi*t*t)
def ratio(T,m,b,pole):
    # Uniform continuum on [m,m+1] in addition to a possible atom.
    def F(t):
        return pole*g(m,t)+quad(lambda y:exp(-y)*g(m+y/t,t),0,min(t,60),
                   epsabs=1.e-30,epsrel=1.e-12)[0]/t
    return T**1.5*exp(-2*m*b)*F(T/2+b)**2/F(T)
def main():
    for m in (0,.2,1,2,4):
        for t in (1,2,7,15,1024):
            assert abs(bessel(m,t)/g(m,t)-1)<1e-11
    cases=[]
    for m in (0.,.7,1.5):
        for pole in (0.,.5):
            b=.75
            vals=[ratio(T,m,b,pole) for T in (16,256,4096,65536,2**28)]
            expected=8*sqrt(m)/(2*(2*pi)**1.5)*exp(-2*b*m)*pole
            assert abs(vals[-1]-expected)<1.5e-5
            cases.append(dict(m=m,pole=pole,expected=round(expected,10),ratio=[round(x,11) for x in vals]))
            if m:
                norm=pi**1.5/(4*(2*m)**3.5)
                c=sqrt(m)/(2*(2*pi)**1.5)
                assert abs(16*m**3*norm**2*8*c/(norm/(2*m))-m)<1e-13
    # Four separated terms against the analytic mixed derivative.
    for m in [.5,1.,2.]:
        for x,y in [(.25,.75),(.5,-.25),(-1.,.375)]:
            T=100000.;u=T/2+.75;R=1.;l=.5
            def F(a,b):
                v=sqrt(u*u+(x*sqrt(T)-a)**2+(y*sqrt(T)-b)**2)
                return exp(-m*(v-u))*g(m,v)/g(m,u)
            mixed=T*(F(0,l)-F(0,0)-F(R,l)+F(R,0))
            expected=-4*m*m*R*l*x*y*exp(-m*(x*x+y*y))
            assert abs(mixed/expected-1)<.025
    print(json.dumps(dict(mixtures=cases,bessel=25,sign_check=9,physical_bound=False),indent=2))
if __name__=='__main__':main()
