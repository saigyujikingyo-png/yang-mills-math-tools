#!/usr/bin/env python3
"""A4/A5 exact interval geometry and continuous group diagnostics.

No lattice Gibbs draws, certified intervals, or formal verification.
Random frozen quaternions test identities, not probability estimates.
"""
from fractions import Fraction as F
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def ell(t, p):
    return max(F(0), min(t, 2-t-p)-abs(t-p))


exact_ratios = 0
exact_sharpness = 0
for i in range(65, 128):
    t = F(i, 128)
    d = 1-t
    for j in range(257):
        p = F(j, 512)
        lo, hi = ell(t,p), ell(t,1-p)
        assert lo <= hi <= 2*lo
        exact_ratios += 1
    p = min(d, 1-2*d)/2
    assert p > 0 and ell(t,1-p) == 2*ell(t,p) > 0
    exact_sharpness += 1
for j in range(513):
    p = F(j,512)
    assert ell(F(1,2),p) == ell(F(1,2),1-p)


def length(theta, phi):
    return max(0.,min(theta,2*math.pi-theta-phi)-abs(theta-phi))


def angle_mass(theta, t):
    den = 2*(1-math.cos(theta))*math.sin(theta)
    points = sorted(set([0.,math.pi] + [v for v in
        [theta,2*theta,2*math.pi-2*theta] if 0<v<math.pi]))
    def fun(phi):
        return (length(theta,phi)*math.sin(phi)
                *math.exp(t*math.cos(phi)-abs(t))/den)
    return sum(quad(fun,a,b,epsabs=2e-13,epsrel=2e-12)[0]
               for a,b in zip(points[:-1],points[1:]))


angle_cases = []
normalization_error = 0.
for theta_pi in [.06,.18,.35,.49,.5,.51,.6,.75,.9,.98]:
    theta = theta_pi*math.pi
    e = abs(angle_mass(theta,0.)-1)
    normalization_error = max(normalization_error,e)
    assert e < 2e-10
    for t in [.5,4.,32.,128.]:
        zp,zm=angle_mass(theta,t),angle_mass(theta,-t)
        b=(zp-zm)/(zp+zm)
        if theta_pi>.5:
            assert -1/3-3e-10 <= b <= 3e-10
        if theta_pi==.5:
            assert abs(b)<2e-10
        angle_cases.append({'theta_over_pi':theta_pi,'terminal_t':t,'bias':b})


def M(t):
    if abs(t)<1e-6: return 1+t*t/6+t**4/120
    return math.sinh(t)/t


def langevin(t):
    if abs(t)<1e-4: return t/3-t**3/45+2*t**5/945
    return 1/math.tanh(t)-1/t


sphere_integral_cases=0
sphere_error=0.
for k in [-16.,-4.,-.1,0.,.1,1.,4.,8.,16.]:
    z=quad(lambda c:math.exp(k*c)/2,-1,1,epsabs=1e-12,epsrel=1e-12)[0]
    mean=quad(lambda c:c*math.exp(k*c)/(2*z),-1,1,
              epsabs=1e-12,epsrel=1e-12)[0]
    err=max(abs(z/M(k)-1),abs(mean-langevin(k)))
    sphere_error=max(sphere_error,err)
    assert err<3e-12
    sphere_integral_cases+=1

fisher_terminals=[]
for k in [.1,1.,4.,8.]:
    for t in [.2,2.,16.,64.]:
        zp=quad(lambda c:math.exp(k*c+t*c-abs(k)-t)/2,-1,1,
                epsabs=1e-13,epsrel=2e-12)[0]
        zm=quad(lambda c:math.exp(k*c-t*c-abs(k)-t)/2,-1,1,
                epsabs=1e-13,epsrel=2e-12)[0]
        b=(zp-zm)/(zp+zm)
        want=(M(k+t)-M(k-t))/(M(k+t)+M(k-t))
        assert abs(b-want)<3e-12
        assert abs(b)<=math.tanh(k)+3e-12
        fisher_terminals.append({'kappa':k,'t':t,'bias':b,'capacity':math.tanh(k)})


def qmul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]


def qinv(a): return a*np.array([1.,-1.,-1.,-1.])
def comm(a,b): return qmul(qmul(qmul(a,b),qinv(a)),qinv(b))


rng=np.random.default_rng(2026120830)
max_quaternion_error=0.
for _ in range(1600):
    axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
    p=np.r_[0.,axis]
    q=rng.normal(size=4);q/=np.linalg.norm(q)
    r=rng.normal(size=4);r/=np.linalg.norm(r)
    v=qmul(qmul(q,qinv(p)),qinv(q))
    vp=qmul(qmul(r,qinv(p)),qinv(r))
    n=qmul(qmul(qinv(p),v),p)
    w=qmul(comm(p,q),comm(p,r))
    err=max(np.max(np.abs(w+qmul(n,vp))),abs(w[0]-n[1:]@vp[1:]))
    max_quaternion_error=max(max_quaternion_error,err)
    assert err<6e-14

# Continuous S^2 quadrature verifies unchanged conditional orbital marginals
# at frozen axes, rather than sampling a finite subgroup.
z,zwt=roots_legendre(48)
phi=2*math.pi*np.arange(96)/96
axes=np.stack(np.broadcast_arrays(
    np.sqrt(1-z*z)[:,None]*np.cos(phi)[None,:],
    np.sqrt(1-z*z)[:,None]*np.sin(phi)[None,:],z[:,None]),axis=-1)
weights=np.broadcast_to(zwt[:,None]/(2*96),(48,96))
max_marginal_error=0.
for i in range(40):
    axis=rng.normal(size=3);axis/=np.linalg.norm(axis)
    k=[.1,1.,4.,8.,16.][i%5]
    value=float(np.sum(weights*np.exp(k*(axes@axis))/M(k)))
    max_marginal_error=max(max_marginal_error,abs(value-1))
    assert abs(value-1)<2e-11

# Full-Haar, smooth and strictly positive finite-parameter O14 law.
# Q,R have already been integrated exactly in O16. The remaining P
# integral is a continuous one-dimensional Weyl integral, not Gibbs data.
smooth_results=[]
for sigma in [4.,16.,64.,256.]:
    def wt(r):return math.sqrt(max(0.,1-r*r))*math.exp(-sigma*r*r)
    den=quad(wt,-1,1,epsabs=1e-13,epsrel=1e-12)[0]
    good=quad(wt,-1/math.sqrt(2),1/math.sqrt(2),
              epsabs=1e-13,epsrel=1e-12)[0]/den
    for k in [1.,4.,8.]:
        def integrand(r):
            s2=1-r*r
            return wt(r)*(2*r*r-1)*(r*r-s2*langevin(k*s2))
        mean=quad(integrand,-1,1,epsabs=1e-13,epsrel=1e-12)[0]/den
        b=mean/2
        if sigma>=16 and k==8:
            assert good>.999 and b>1/3
        smooth_results.append({'sigma':sigma,'kappa':k,
            'P_x_negative':good,'mean_Re_word':mean,'linear_terminal_bias':b})

print(json.dumps({
 'status':'PASS',
 'scope':'Finite algebra and continuous SU(2)/S2 quadrature; no lattice Gibbs sampling',
 'exact':{'rational_length_comparisons':exact_ratios,
          'sharpness_intervals':exact_sharpness,'exceptional_even_comparisons':513},
 'floating':{'angle_terminal_cases':len(angle_cases),
             'max_angle_normalization_error':normalization_error,
             'sphere_integral_cases':sphere_integral_cases,
             'max_sphere_integral_error':sphere_error,
             'fisher_terminal_cases':len(fisher_terminals),
             'quaternion_identities':1600,'max_quaternion_error':max_quaternion_error,
             'conditional_sphere_marginal_cases':40,
             'max_conditional_marginal_error':max_marginal_error,
             'smooth_Haar_law_cases':len(smooth_results)},
 'angle_terminal_results':angle_cases,
 'fisher_terminal_results':fisher_terminals,
 'smooth_Haar_law_results':smooth_results},indent=2))
