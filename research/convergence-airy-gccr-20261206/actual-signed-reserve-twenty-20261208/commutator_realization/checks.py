#!/usr/bin/env python3
"""Finite geometry / exact rational identities / continuous Haar diagnostics.
No interacting Wilson Gibbs sampling, no interval or Lean certification.
"""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json, math
import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss

rng=np.random.default_rng(20261208)
counts={}

def qm(a,b):
 return (a[0]*b[0]-sum(a[j]*b[j] for j in range(1,4)),
         a[0]*b[1]+b[0]*a[1]+a[2]*b[3]-a[3]*b[2],
         a[0]*b[2]+b[0]*a[2]+a[3]*b[1]-a[1]*b[3],
         a[0]*b[3]+b[0]*a[3]+a[1]*b[2]-a[2]*b[1])
def qi(a):return (a[0],-a[1],-a[2],-a[3])
def qc(a,b):return qm(qm(qm(a,b),qi(a)),qi(b))
def quat():
 t=[F(int(rng.integers(-3,4)),int(rng.integers(1,5))) for _ in range(3)]
 d=1+sum(x*x for x in t)
 return ((1-sum(x*x for x in t))/d,*(2*x/d for x in t))
I=(F(1),F(0),F(0),F(0))
def qprod(xs):
 y=I
 for x in xs:y=qm(y,x)
 return y

def geometry():
 totalfaces=0; totalstars=0; loopvisits=0; twistfaces=0
 for ell in [4,8,12]:
  dims=(ell+2,8,4,4)
  def step(x,mu,sgn=1):
   y=list(x);y[mu]=(y[mu]+sgn)%dims[mu];return tuple(y)
  private={( (x0,x1,0,0),0) for x0 in range(ell) for x1 in [0,2,4,6]}
  incidence={e:[] for e in private}
  faces=[]
  for x in product(*(range(n) for n in dims)):
   for mu,nu in combinations(range(4),2):
    es=[(x,mu),(step(x,mu),nu),(step(x,nu),mu),(x,nu)]
    marked=[e for e in es if e in private]
    assert len(marked)<=1
    face=(x,mu,nu);faces.append(face)
    for e in marked:incidence[e].append(face)
    if (mu,nu)==(2,3) and x[2]==dims[2]-1 and x[3]==dims[3]-1:
     assert not marked;twistfaces+=1
  assert all(len(x)==6 for x in incidence.values())
  # All witnesses for distinct stars must be distinct faces.
  allincident=[x for fs in incidence.values() for x in fs]
  assert len(set(allincident))==len(allincident)
  for x1 in [0,2,4,6]:
   x=(0,x1,0,0);loop=[]
   for mu,sgn,nsteps in [(0,1,ell),(2,1,2),(0,-1,ell),(2,-1,2)]:
    for _ in range(nsteps):
     if sgn==1:e=(x,mu);x=step(x,mu)
     else:x=step(x,mu,-1);e=(x,mu)
     loop.append(e)
   assert x==(0,x1,0,0)
   marked=[e for e in loop if e in private]
   assert len(marked)==ell and len(set(marked))==ell
   loopvisits+=len(marked)
  totalfaces+=len(faces);totalstars+=len(private)
 counts.update(geometry_plaquettes=totalfaces,geometry_private_stars=totalstars,
               geometry_loop_private_occurrences=loopvisits,geometry_retained_twist_faces=twistfaces)
 print('GEOMETRY PASS', totalfaces,'plaquettes;',totalstars,'six-face private stars;',loopvisits,'loop occurrences')

def exact_algebra():
 for _ in range(240):
  p,q,g=quat(),quat(),quat()
  c=qc(p,q)
  pv,qv=p[1:],q[1:]
  cross=(pv[1]*qv[2]-pv[2]*qv[1],pv[2]*qv[0]-pv[0]*qv[2],pv[0]*qv[1]-pv[1]*qv[0])
  assert 1-c[0]==2*sum(x*x for x in cross)
  pp=qm(qm(g,p),qi(g));qq=qm(qm(g,q),qi(g))
  assert qc(pp,qq)==qm(qm(g,c),qi(g))
 # Reordering alternating frozen factors and independent residuals.
 for ell in [1,2,4,7]:
  for _ in range(60):
   rs=[quat() for _ in range(ell)];vs=[quat() for _ in range(ell)]
   # product R1 V1 R2 V2... = product Ad(V1...Vj-1)Rj * V1...Vl
   lhs=qprod([q for rv in zip(rs,vs) for q in rv])
   w=I;new=[]
   for r,v in zip(rs,vs):
    new.append(qm(qm(w,r),qi(w)));w=qm(w,v)
   rhs=qm(qprod(new),w)
   assert lhs==rhs
 # Exact commutator-probe odds envelope after arbitrary common positive mixtures.
 for j in range(300):
  delta=F(int(rng.integers(1,6)),32)
  lo=(1-delta)**4;hi=(1+delta)**4
  zz=[F(0),F(0)]
  for _ in range(7):
   x=F(int(rng.integers(0,33)),32)
   w=F(int(rng.integers(1,30)),int(rng.integers(1,20)))
   residual=[lo+(hi-lo)*F(int(rng.integers(0,33)),32) for _ in range(2)]
   zz[0]+=w*(2-x)*residual[0];zz[1]+=w*(1+x)*residual[1]
  k=hi/lo;bound=(2*k-1)/(2*k+1)
  assert abs((zz[0]-zz[1])/(zz[0]+zz[1]))<=bound
 # beta=log(2): exact all-I retained target-stack class odds, independent of word length.
 for area in range(1,41):
  odds=F(2)**(2*area);bias=(odds-1)/(odds+1)
  delta=F(1,32);k=((1+delta)/(1-delta))**4;q=(2*k-1)/(2*k+1)
  assert bias>q
 counts.update(exact_quaternion_commutators=240,exact_word_reorderings=240,
               exact_probe_mixture_inequalities=300,exact_scalar_counterexamples=40)
 print('EXACT ALGEBRA PASS: 240 commutator/gauge identities, 240 word reorderings, 300 odds mixtures, 40 scalar counterexamples')

def coeff(n,h):
 if h==0:return 1. if n==1 else 0.
 return float(ive(n,h)/ive(1,h))
def A(h):return coeff(2,h)

def haar_diagnostics():
 x,w=leggauss(320);theta=(x+1)*math.pi/2;w=w*math.pi/2
 base=w*(2/math.pi)*np.sin(theta)**2
 hs=[0.,1e-3,.01,.1,.5,1.,2.,4.,6.,12.,24.,60.,120.,600.]
 maxerr=0.;ratioerr=0.
 for h in hs:
  ww=base*np.exp(h*(np.cos(theta)-1));ww/=ww.sum()
  am=float(np.dot(ww,np.cos(theta)))
  adj=float(np.dot(ww,(4*np.cos(theta)**2-1)/3))
  maxerr=max(maxerr,abs(am-A(h)),abs(adj-coeff(3,h)))
  if h:
   ratioerr=max(ratioerr,abs(coeff(3,h)-(1-4*A(h)/h)))
  assert abs(am-A(h))<5e-12 and abs(adj-coeff(3,h))<5e-12
 # Direct continuous radial integrals with angular spherical 2-design exact for this polynomial.
 axes=np.vstack([np.eye(3),-np.eye(3)])
 pairs=[(0.,0.),(.1,1.),(1.,1.),(2.,6.),(6.,6.),(12.,4.),(24.,24.),(60.,60.),(120.,60.),(600.,600.)]
 commerr=0.
 for h,k in pairs:
  wp=base*np.exp(h*(np.cos(theta)-1));wp/=wp.sum()
  wq=base*np.exp(k*(np.cos(theta)-1));wq/=wq.sum()
  # quaternion commutator deficit averaged over all 36 axis pairs.
  axis_mean=np.mean([2*(1-float(np.dot(a,b))**2) for a in axes for b in axes])
  direct=axis_mean*np.dot(wp,np.sin(theta)**2)*np.dot(wq,np.sin(theta)**2)
  exact=.75*(1-coeff(3,h))*(1-coeff(3,k))
  commerr=max(commerr,abs(direct-exact));assert abs(direct-exact)<5e-12
 # Continuous random star witness; h weak forces a large original corrected-face deficit.
 for _ in range(1200):
  v=rng.normal(size=(6,4));v/=np.linalg.norm(v,axis=1)[:,None]
  u=rng.normal(size=4);u/=np.linalg.norm(u)
  h=np.linalg.norm(v.sum(axis=0));deficit=1-v@u
  assert h+1e-13>=6-deficit.sum()
  if h<=3:assert deficit.max()>=.5-1e-13
 counts.update(haar_single_link_quadratures=len(hs),haar_commutator_quadratures=len(pairs),
               floating_star_witnesses=1200)
 print('CONTINUOUS HAAR DIAGNOSTICS PASS:',len(hs),'single-link;',len(pairs),'commutator integrals;',1200,'star witnesses')
 print('Max absolute single-link error',format(maxerr,'.4g'),'recurrence',format(ratioerr,'.4g'),'commutator error',format(commerr,'.4g'))
 return dict(single_link_max_abs_error=maxerr,commutator_max_abs_error=commerr)

def mixing_diagnostics():
 ratio_tests=0
 for nu in range(1,31):
  for h in np.geomspace(.001,600.,80):
   r=ive(nu+1,h)/ive(nu,h)
   assert r<h/(h+nu+.5)+1e-13;ratio_tests+=1
 th=np.linspace(0,math.pi,513);cases=[]
 max_density_dev=0.;max_tail=0.
 for beta in [.2,1.,5.,20.]:
  for delta in [.25,.1,1/32]:
   ell=math.ceil(math.log(8/delta)/math.log1p(1/(4*beta)))
   t=4*beta/(4*beta+1);z=t**ell;envelope=(1+z)/(1-z)**3-1
   assert envelope<=delta+1e-13
   # Extreme h=6 beta gives a concrete exact conditional law; 120 modes + analytic majorant tail.
   p=np.ones(len(th));N=120
   for n in range(2,N+1):
    c=coeff(n,6*beta)**ell
    ch=np.empty(len(th));ch[1:-1]=np.sin(n*th[1:-1])/np.sin(th[1:-1]);ch[0]=n;ch[-1]=(-1)**(n-1)*n
    p+=n*c*ch
   # sum_{n>N} n^2 z^(n-1), closed differentiated geometric tail
   tail=z**N*((N+1)**2/(1-z)+2*(N+1)*z/(1-z)**2+z*(1+z)/(1-z)**3)
   dev=np.max(np.abs(p-1));max_density_dev=max(max_density_dev,float(dev));max_tail=max(max_tail,tail)
   assert dev+tail<=envelope+1e-12
   q=math.tanh(math.atanh(1/3)+4*math.atanh(delta))
   cases.append(dict(beta=beta,delta=delta,length=ell,density_envelope=envelope,observed_grid_deviation=float(dev),truncation_majorant=tail,probe_bound=q))
 counts.update(bessel_ratio_tests=ratio_tests,full_density_grid_cases=len(cases),density_grid_points=513)
 print('ALL-REPRESENTATION DIAGNOSTICS PASS:',ratio_tests,'ratio checks;',len(cases),'conditional density grids')
 print('Max analytic tail majorant of numerical grid',format(max_tail,'.4g'))
 print('delta=1/32 probe bound',format(math.tanh(math.atanh(1/3)+4*math.atanh(1/32)),'.12f'))
 return cases

if __name__=='__main__':
 geometry();exact_algebra();err=haar_diagnostics();cases=mixing_diagnostics()
 data=dict(status='PASS',evidence_scope='exact finite geometry and Fraction algebra; floating continuous Haar quadrature and Fourier diagnostics; no full Wilson Gibbs sampling',counts=counts,errors=err,mixing_cases=cases)
 Path(__file__).with_name('CHECKS.json').write_text(json.dumps(data,indent=2)+'\n')
 print('ALL CHECKS PASS')
