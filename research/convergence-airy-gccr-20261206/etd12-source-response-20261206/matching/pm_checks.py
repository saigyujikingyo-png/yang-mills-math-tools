#!/usr/bin/env python3
"""Deterministic ETD12 PM1--PM3 checks; analytic proofs are separate.

Exact Fraction tests concern finite combinatorics, centering and series sums.
mpmath tests are high-precision diagnostics, not interval certificates.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60
OUT = {}
def m(x):
    return mp.mpf(x.numerator)/x.denominator if isinstance(x,F) else mp.mpf(x)

# PM1: rational unnormalized weights make the common-function counterexample exact.
z00,z10,z01,z11 = F(2),F(3,2),F(3,2),F(5,4)
assert z11*z00/(z10*z01) == F(10,9)
OUT['PM1_exact_common_function_ratio'] = '10/9'

# Independently compare a mixed derivative with a finite partition rectangle.
S=[m(F(1,5)),m(F(-1,3)),m(F(2,7))]
A=[m(F(3,4)),m(F(-2,5)),m(F(1,3))]
B=[m(F(2,9)),m(F(1,2)),m(F(-1,4))]
D=[m(F(1,7)),m(F(-1,8)),m(F(2,11))]
H=[mp.mpf(2),mp.mpf(7),mp.mpf(1)]
def logz(s,t):
    return mp.log(mp.fsum(H[i]*mp.exp(-S[i]-s*A[i]-t*B[i]-s*t*D[i]) for i in range(3)))
def connected(s,t):
    w=[H[i]*mp.exp(-S[i]-s*A[i]-t*B[i]-s*t*D[i]) for i in range(3)]
    den=mp.fsum(w); w=[x/den for x in w]
    x=[A[i]+t*D[i] for i in range(3)]
    y=[B[i]+s*D[i] for i in range(3)]
    return (mp.fsum(w[i]*x[i]*y[i] for i in range(3))-
            mp.fsum(w[i]*x[i] for i in range(3))*mp.fsum(w[i]*y[i] for i in range(3))-
            mp.fsum(w[i]*D[i] for i in range(3)))
rect=logz(1,1)-logz(1,0)-logz(0,1)+logz(0,0)
integ=mp.quadgl(lambda s: mp.quadgl(lambda t: connected(s,t),[0,1]),[0,1])
assert abs(rect-integ)<mp.mpf('1e-45')
OUT['PM1_rectangle_error'] = mp.nstr(abs(rect-integ),8)

# PM2: dependent adapted coin trees, exact conditional centering.
tree_checks=[]
for sector in range(2):
  for Q in range(3):
    states=[(F(1),F(0),0)]
    variances=F(0)
    for j in range(1,9):
      a=F(1,j+2)
      new=[]
      for probability,total,parity in states:
        p=F(1+((Q+sector+parity+j)%3),4)
        vals=[(-a*p,1-p),(a*(1-p),p)]
        assert sum(x*pr for x,pr in vals)==0
        assert sum(x*x*pr for x,pr in vals)==a*a*p*(1-p)
        for b,(x,pr) in enumerate(vals):
          assert abs(x)<=a
          new.append((probability*pr,total+x,parity^b))
      states=new
      variances+=a*a/4
    assert sum(p for p,x,b in states)==1
    assert sum(p*x for p,x,b in states)==0
    mgf=mp.fsum(m(p)*mp.exp(m(x)) for p,x,b in states)
    c=mp.mpf(1)/3
    budget=(mp.exp(c)-1-c)/c**2*m(variances)
    assert 0<=mp.log(mgf)<=budget
    tree_checks.append({'sector':sector,'Q':Q,'leaves':len(states),
      'log_mgf':mp.nstr(mp.log(mgf),15),'bound':mp.nstr(budget,15)})
OUT['PM2_dependent_trees']=tree_checks
OUT['PM2_correlated_sum_first_doob_increment']=8

# PM3: Bessel formula independently checked against S3 polar Haar quadrature.
def f(r):
    return mp.log(2*mp.besseli(1,r)/r) if r else mp.mpf(0)
def moments(r):
    z=mp.quad(lambda theta:mp.exp(r*mp.cos(theta))*mp.sin(theta)**2,[0,mp.pi])/ (mp.pi/2)
    ex=mp.quad(lambda theta:mp.cos(theta)*mp.exp(r*mp.cos(theta))*mp.sin(theta)**2,[0,mp.pi])/(mp.pi*z/2)
    ex2=mp.quad(lambda theta:mp.cos(theta)**2*mp.exp(r*mp.cos(theta))*mp.sin(theta)**2,[0,mp.pi])/(mp.pi*z/2)
    return mp.log(z),ex,ex2-ex*ex,(1-ex2)/3
max_quad=mp.mpf(0); max_cov_excess=mp.mpf(0); max_cubic_ratio=mp.mpf(0)
star_cases=0
for rv in ['0','0.00000001','0.2','1','4','16','64']:
    r=mp.mpf(rv)
    fq,mean,parallel,transverse=moments(r)
    max_quad=max(max_quad,abs(fq-f(r)))
    if r:
        ar=mp.besseli(2,r)/mp.besseli(1,r)
        ca=1-ar*ar-3*ar/r
        ct=ar/r
        assert abs(mean-ar)<mp.mpf('1e-44')
        assert abs(parallel-ca)<mp.mpf('1e-43')
        assert abs(transverse-ct)<mp.mpf('1e-44')
    assert parallel>=-mp.mpf('1e-50')
    assert parallel<=transverse+mp.mpf('1e-45')
    assert transverse<=mp.mpf(1)/4+mp.mpf('1e-45')
    for d0,d1 in [(F(1,100),F(0)),(F(-1,2),F(1,3)),(F(0),F(3,4)),(F(-1),F(0)),(F(2),F(3))]:
        d0,d1=m(d0),m(d1); norm=mp.sqrt(d0*d0+d1*d1)
        target=f(mp.sqrt((r+d0)**2+d1*d1))
        model=fq+mean*d0+(parallel*d0*d0+transverse*d1*d1)/2
        error=abs(target-model)
        budget=norm**3/12
        assert error<=budget+mp.mpf('1e-43')
        max_cubic_ratio=max(max_cubic_ratio,error/budget)
        # Exact line minimum in this radial coordinate system.
        tstar=max(mp.mpf(0),min(mp.mpf(1),-r*d0/(norm*norm)))
        rstar=mp.sqrt((r+tstar*d0)**2+(tstar*d1)**2)
        if rstar:
            assert error<=min(mp.mpf(1)/12,1/(3*rstar))*norm**3+mp.mpf('1e-43')
        star_cases+=1
OUT['PM3_quadrature_logZ_max_error']=mp.nstr(max_quad,8)
OUT['PM3_star_cases']=star_cases
OUT['PM3_max_fraction_of_cubic_budget']=mp.nstr(max_cubic_ratio,15)

# Exact geometric moments: r d/dr applied to 1/(1-r), r=1/4.
r=F(1,4)
assert 1/(1-r)==F(4,3)
assert r/(1-r)**2==F(4,9)
assert r*(1+r)/(1-r)**3==F(20,27)
assert r*(1+4*r+r*r)/(1-r)**4==F(44,27)
OUT['PM3_exact_geometric_moments']=['4/3','4/9','20/27','44/27']

# Finite arbitrary common weights and endpoint sources: normalization transfer.
def affinity(z0,z1):
    return 2*mp.fsum(mp.sqrt(a*b) for a,b in zip(z0,z1))/(mp.fsum(z0)+mp.fsum(z1))
retained=[(mp.mpf(1)/7,mp.mpf(40),mp.mpf(1)/3),
          (mp.mpf(9),mp.mpf(1)/11,mp.mpf(60)),
          (mp.mpf(2)/5,mp.mpf(5),mp.mpf(2))]
weights=[[],[]];model=[[],[]];eps=mp.mpf(0)
for Q,(common,h0,h1) in enumerate(retained):
    for s,source in enumerate([h0,h1]):
        radius=mp.mpf(Q+1);delta=mp.mpf(2*s-1)/10*(Q+1)
        ar=mp.besseli(2,radius)/mp.besseli(1,radius)
        cov=1-ar*ar-3*ar/radius
        q2=f(radius)+ar*delta+cov*delta**2/2
        weights[s].append(common*source*mp.exp(f(abs(radius+delta))))
        model[s].append(common*source*mp.exp(q2))
        eps=max(eps,abs(delta)**3/12)
assert affinity(*weights)>=mp.exp(-2*eps)*affinity(*model)
ratio_error=abs(mp.log(mp.fsum(weights[1])/mp.fsum(weights[0]))-
                mp.log(mp.fsum(model[1])/mp.fsum(model[0])))
assert ratio_error<=2*eps
OUT['PM3_common_weight_affinity']={'actual':mp.nstr(affinity(*weights),15),
   'model':mp.nstr(affinity(*model),15),'log_ratio_error':mp.nstr(ratio_error,15),
   'error_bound':mp.nstr(2*eps,15)}
OUT['status']='PASS; exact finite algebra plus 60-digit diagnostics, not interval/Lean certificate'
target=Path(__file__).with_name('PM-CHECKS.json')
target.write_text(json.dumps(OUT,indent=2)+'\n')
print(json.dumps(OUT,indent=2))
