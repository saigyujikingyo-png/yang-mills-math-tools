#!/usr/bin/env python3
"""Independent OP review helper for SK7; no new ETD event or Wilson Gibbs run."""
import json
import math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parent
A=[[F(3,8),F(3,16)],[F(3,16),F(21,32)]]
o=[F(1),F(2)]
lam=F(3,4)
assert all(sum(A[i][j]*o[j] for j in range(2))==lam*o[i] for i in range(2))
exact=0
for a in range(-3,4):
    for b in range(-3,4):
        w=[F(a),F(b)]
        g=[w[j]*o[j] for j in range(2)]
        loss=sum(x*x for x in g)-sum(g[i]*A[i][j]*g[j] for i in range(2) for j in range(2))
        rhs=(1-lam)*sum(x*x for x in g)+sum(A[i][j]*o[i]*o[j]*(w[i]-w[j])**2 for i in range(2) for j in range(2))/2
        assert loss==rhs
        exact+=1
for a in range(-3,4):
    for b in range(-3,4):
        w=[F(2)**a,F(2)**b]
        g=[w[j]*o[j] for j in range(2)]
        flux=sum(A[i][j]*o[i]*o[j]*(w[i]-w[j])**2 for i in range(2) for j in range(2))/2
        cosh=sum(A[i][j]*g[i]*g[j]*((w[i]/w[j]+w[j]/w[i])/2-1) for i in range(2) for j in range(2))
        assert flux==cosh
        exact+=1

moments=[]
for beta in [1.,4.,16.,64.,256.]:
    z=quad(lambda u:math.exp(-u)*math.sqrt(u)*math.sqrt(max(0.,2-u/beta)),0,2*beta,epsabs=1e-13,epsrel=1e-12)[0]
    for s in [.25,.5]:
        for power in [0,1]:
            val=quad(lambda u:math.exp(-(1-s)*u)*u**(power+.5)*math.sqrt(max(0.,2-u/beta)),0,2*beta,epsabs=1e-13,epsrel=1e-12)[0]/z
            bound=(1-s)**(-1.5) if power==0 else 1.5*(1-s)**(-2.5)
            assert val<=bound*(1+1e-11)
            moments.append({"beta":beta,"s":s,"power":power,"actual_radial_integral":val,"Gamma_bound":bound})

def qm(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def qexp(v):
    r=np.linalg.norm(v)
    return np.r_[math.cos(r),math.sin(r)*v/r] if r else np.array([1.,0.,0.,0.])
rng=np.random.default_rng(2026120907)
r0=math.pi/16
max_radius=0.
for _ in range(1000):
    radii=rng.dirichlet(np.ones(3))*rng.uniform(0,.25)
    axes=rng.normal(size=(3,3)); axes/=np.linalg.norm(axes,axis=1,keepdims=True)
    signs=rng.choice([-1.,1.],size=3)
    Z=np.array([signs[i]*qexp(math.asin(radii[i])*axes[i]) for i in range(3)])
    steps=[]
    for j in range(2):
        v=rng.normal(size=(3,3)); v*=rng.uniform(0,r0)/np.linalg.norm(v)
        steps.append(v)
    U=np.array([qm(Z[i],qexp(steps[0][i])) for i in range(3)])
    V=np.array([qm(U[i],qexp(steps[1][i])) for i in range(3)])
    assert np.array_equal(np.clip(math.sqrt(2)*U[:,0],-1,1),signs)
    assert np.array_equal(np.clip(math.sqrt(2)*V[:,0],-1,1),signs)
    radius=float(np.linalg.norm(np.arccos(np.clip(signs*V[:,0],-1,1))))
    max_radius=max(max_radius,radius)
    assert radius<math.pi/4

C0=9*math.sqrt(2)+6
b0=3*math.sqrt(2)/C0
Cm=9*math.pi**2/8*math.exp(.5)*(4/3)**5.5
v=.25/C0
alpha=min(1/math.pi,math.sqrt(v/(4*Cm)))
c=alpha*math.pi/8
Cstar=math.pi**2/8*96*(96/95)**6+6
thresholds=[64.,(8*Cstar/v)**3,8*b0/v,(math.log(4)/c)**2]
beta0=max(thresholds)
assert Cstar*beta0**(-1/3)<=v/8*(1+1e-14)
assert b0/beta0<=v/8 and Cm*alpha*alpha<=v/4*(1+1e-14)
log_a=math.log(54*math.pi**2)-math.log(beta0)-c*math.sqrt(beta0)
log_b=7.5*math.log(2)-beta0/256
log_bound=max(log_a,log_b)+math.log1p(math.exp(-abs(log_a-log_b)))

result={"review_only":True,"new_ETD_events":0,"exact_Fraction_identity_checks":exact,
        "radial_moment_comparisons":moments,"center_geometry_cases":1000,
        "max_constructed_center_radius":max_radius,
        "constants":{"C0":C0,"b0":b0,"Cm":Cm,"v":v,"alpha":alpha,"c":c,
                     "Cstar":Cstar,"beta0_terms":thresholds,"beta0":beta0,
                     "log_upper_bound_at_beta0":log_bound},
        "scope":"finite algebra and actual one-link radial quadrature/constructed SU2 geometry, not full Perron integration or Gibbs sampling",
        "status":"PASS"}
(ROOT/"REVIEW-SK7-OP-CHECKS.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps({"status":"PASS","exact_identities":exact,"radial_comparisons":len(moments),"geometry_cases":1000,"beta0":beta0,"c":c}))
