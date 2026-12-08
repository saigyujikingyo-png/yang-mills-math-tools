#!/usr/bin/env python3
"""Finite exact algebra and continuous Haar diagnostics for ANGLE-PAIRING.md.

No Wilson lattice sampling, intervals, representation cutoff certificate,
or formal verifier is claimed. All randomness below has a fixed seed and
is used only for quaternion identities at frozen inputs.
"""
from fractions import Fraction as F
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_chebyu, ive, roots_jacobi, roots_legendre


def padd(a, b):
    out = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] += x
    while len(out) > 1 and not out[-1]: out.pop()
    return out


def pscale(a, x): return [x * c for c in a]


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i+j] += x*y
    return out


def ppow(a, n):
    out = [F(1)]
    for _ in range(n): out = pmul(out, a)
    return out


def cheb_poly(n, x):
    if n == 0: return [F(1)]
    u0, u1 = [F(1)], pscale(x, 2)
    for _ in range(1, n):
        u0, u1 = u1, padd(pscale(pmul(x, u1), 2), pscale(u0, -1))
    return u1


def haar_moment(n):
    if n % 2: return F(0)
    k = n//2
    return F(math.comb(2*k, k), (k+1)*4**k)


def haar_poly(poly):
    return sum((c*haar_moment(i) for i,c in enumerate(poly)), F(0))


def qmul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qinv(a): return a*np.array([1., -1., -1., -1.])


def comm(a,b): return qmul(qmul(qmul(a,b),qinv(a)),qinv(b))


def word(p,q,r): return qmul(comm(p,q),comm(p,r))


zpoly = [F(0), F(1)]
xpoly = [F(-1), F(0), F(2)]
exact_moments = 0
exact_identities = 0
for m in range(1, 13):
    n = 2*m
    chi = cheb_poly(n-1, zpoly)
    chi_square = pmul(chi, chi)
    rhs = pscale(pmul(padd([F(1)],xpoly),
                     ppow(cheb_poly(m-1,xpoly),2)),2)
    assert chi_square == rhs
    exact_identities += 1
    word_poly = pmul(chi_square,cheb_poly(n-1,xpoly))
    for k in range(5):
        a = ppow(xpoly,2*k)
        assert haar_poly(pmul(a,word_poly)) == 0
        exact_moments += 1
direction_constant = F(4,3)*(haar_moment(4)-haar_moment(6))
assert direction_constant == F(1,16)
assert haar_poly(ppow(xpoly,2)) == F(1,2)

# Positive 2D orbital quadrature, independent of the character expansion.
an, aw = roots_legendre(512)
alpha = (an+1)*math.pi/2
aw = aw*math.pi/2 * (2/math.pi)*np.sin(alpha)**2
x = np.cos(2*alpha)
sn, sw = roots_legendre(96)
zz = (1+x[:,None])/2 + (1-x[:,None])*sn[None,:]/2
span = np.sqrt(np.maximum(0,1-x*x))[:,None]*np.sqrt(np.maximum(0,1-zz*zz))


def sinhc(v):
    out = np.ones_like(v)
    nonzero = np.abs(v)>1e-8
    out[nonzero] = np.sinh(v[nonzero])/v[nonzero]
    out[~nonzero] = 1+v[~nonzero]**2/6
    return out


def terminal_mass(K, kappa, t):
    wt = aw*np.exp(K*x*x+kappa*x-max(K,0)-abs(kappa))
    conditional = np.exp(t*x[:,None]*zz-abs(t))*sinhc(t*span)
    return float(wt @ (conditional@(sw/2))/wt.sum())


reflection_results=[]
max_reflection_residual=0.
for K in [-12., 0., 2., 16., 64.]:
    for kappa in [-1., -.2, 0., .2, 1.]:
        for t in [1.,4.,16.]:
            zp, zm = terminal_mass(K,kappa,t),terminal_mass(K,kappa,-t)
            bias=(zp-zm)/(zp+zm)
            assert abs(bias)<=math.tanh(abs(kappa))+2e-11
            if kappa==0:
                max_reflection_residual=max(max_reflection_residual,abs(bias))
                assert abs(bias)<2e-11
            reflection_results.append({'K':K,'kappa':kappa,'t':t,'bias':bias})

# Full conditional character moments with strongly non-Haar reflection weights.
max_odd_moment=0.
char_count=0
for K in [-12.,0.,2.,16.,64.]:
    wt=aw*np.exp(K*x*x-max(K,0)); wt/=wt.sum()
    for n in range(2,34,2):
        value=float(wt @ (eval_chebyu(n-1,np.cos(alpha))**2
                          *eval_chebyu(n-1,x)/n**2))
        max_odd_moment=max(max_odd_moment,abs(value)); char_count+=1
        assert abs(value)<2e-10


def conditional_density(c,xx):
    theta=math.acos(xx); phi=math.acos(max(-1.,min(1.,c)))
    ell=max(0.,min(theta,2*math.pi-theta-phi)-abs(theta-phi))
    return ell/(2*(1-xx)*math.sqrt(1-xx*xx))


density_cases=0
max_density_error=0.
for xx in [-.97,-.8,-.4,0.,.2,.6,.9,.97]:
    knots=sorted(set([-1.,xx,2*xx*xx-1,1.]))
    def integrate(fun):
        return sum(quad(lambda c:fun(c)*conditional_density(c,xx),
                        a,b,epsabs=2e-12,epsrel=2e-12)[0]
                   for a,b in zip(knots,knots[1:]))
    err=max(abs(integrate(lambda c:1)-1),
            abs(integrate(lambda c:c)-xx*(1+xx)/2))
    max_density_error=max(max_density_error,err);density_cases+=1
    assert err<2e-10
    for t in [1.,4.]:
        zlocal=(1+xx)/2+(1-xx)*sn/2
        dlocal=math.sqrt(1-xx*xx)*np.sqrt(1-zlocal*zlocal)
        orbital=float((sw/2) @ (np.exp(t*xx*zlocal-t)*sinhc(t*dlocal)))
        density=integrate(lambda c:math.exp(t*(c-1)))
        err=abs(orbital-density); max_density_error=max(max_density_error,err)
        density_cases+=1; assert err<2e-10

# Positive finite-eta coupling: exact first-moment formula plus quadrature.
eta_results=[]; max_eta_error=0.
for eta in [0.,.1,1.,4.,16.,64.,256.]:
    ewt=aw*np.exp(eta*(np.cos(alpha)-1));ewt/=ewt.sum()
    adj=float(ewt @ ((4*np.cos(alpha)**2-1)/3))
    exact=0. if eta==0 else float(ive(3,eta)/ive(1,eta))
    coupled=float(aw @ (adj*x*x+(1-adj)*x*(1+x)/2))
    err=max(abs(adj-exact),abs(coupled-exact/2))
    max_eta_error=max(max_eta_error,err); assert err<2e-11
    eta_results.append({'eta':eta,'fundamental_mean':coupled,'bessel_mean':exact/2})

correlated_results=[];max_corr_error=0.
for t in [0.,.1,1.,4.,16.,64.,256.]:
    zp=quad(lambda th:math.exp(t*(math.cos(th)-1))*(1+math.cos(th))/math.pi,
            0,math.pi,epsabs=2e-13,epsrel=2e-13)[0]
    zm=quad(lambda th:math.exp(-t*(math.cos(th)+1))*(1+math.cos(th))/math.pi,
            0,math.pi,epsabs=2e-13,epsrel=2e-13)[0]
    bp=(zp-zm)/(zp+zm)
    exact=float(ive(1,t)/ive(0,t))
    err=max(abs(zp-(ive(0,t)+ive(1,t))),abs(zm-(ive(0,t)-ive(1,t))),abs(bp-exact))
    max_corr_error=max(max_corr_error,err);assert err<2e-11
    correlated_results.append({'t':t,'bias':bp,'bessel_bias':exact})

# Source-direction effect: polynomial-exact quadrature nodes (evaluated in float).
cn,cw=roots_jacobi(24,.5,.5);cw*=2/math.pi
axes=np.r_[np.eye(3),-np.eye(3)]
N=np.array([1.,2.,-3.]);N/=np.linalg.norm(N)
source_count=0;max_source_error=0.
for kap in [-.9,-.4,0.,.4,.9]:
    for lam in [-.9,-.4,0.,.4,.9]:
        zp=zm=norm=0.
        for c,wc in zip(cn,cw):
            for axis in axes:
                p=np.r_[c,math.sqrt(1-c*c)*axis]
                p2=qmul(p,p);meanword=c*c*p2
                density=1+kap*(p2[1:]@N)
                norm+=wc*density/6
                zp+=wc*density*(1+lam*(meanword[1:]@N))/6
                zm+=wc*density*(1-lam*(meanword[1:]@N))/6
        bias=(zp-zm)/(zp+zm)
        err=max(abs(norm-1),abs(bias-kap*lam/16))
        max_source_error=max(max_source_error,err);source_count+=1
        assert err<2e-12

# Independent frozen quaternion checks of the correlated trace and orbital mean.
rng=np.random.default_rng(2026120830)
max_quaternion_error=0.
for _ in range(1200):
    p=rng.normal(size=4);p/=np.linalg.norm(p)
    q=rng.normal(size=4);q/=np.linalg.norm(q)
    lhs=word(p,q,qmul(p,q))[0]
    p2=qmul(p,p)
    rhs=comm(p2,q)[0]
    max_quaternion_error=max(max_quaternion_error,abs(lhs-rhs))
assert max_quaternion_error<5e-14

result={
 'status':'PASS',
 'scope':'Exact rational polynomial identities and floating continuous-group controls; no actual Wilson Gibbs or interval/Lean certificate.',
 'exact':{'chebyshev_identities':exact_identities,'reflection_odd_moments':exact_moments,'direction_constant':str(direction_constant)},
 'floating':{'reflection_terminal_cases':len(reflection_results),'max_zero_bias_residual':max_reflection_residual,
  'reflection_character_cases':char_count,'max_odd_character_residual':max_odd_moment,
  'conditional_density_checks':density_cases,'max_density_error':max_density_error,
  'positive_coupling_moment_cases':len(eta_results),'max_coupling_error':max_eta_error,
  'correlated_terminal_cases':len(correlated_results),'max_correlated_terminal_error':max_corr_error,
  'directional_source_cases':source_count,'max_source_error':max_source_error,
  'frozen_quaternion_checks':1200,'max_quaternion_error':max_quaternion_error},
 'nonhaar_reference_examples':[x for x in reflection_results if x['K'] in [0.,64.] and x['t']==4.],
 'positive_coupling_examples':eta_results,'correlated_terminal_examples':correlated_results}
print(json.dumps(result,indent=2))
