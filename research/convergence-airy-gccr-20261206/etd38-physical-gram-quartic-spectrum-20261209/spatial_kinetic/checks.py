#!/usr/bin/env python3
"""Scoped rational identities and continuous diagnostics; not a 4D spectral certificate."""
import json, math, itertools
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.special import ive, roots_hermitenorm, roots_jacobi, eval_hermite, factorial
from scipy.integrate import quad
out={"scope":"SK1-SK5 algebra, exact finite identities and floating diagnostics; no target4D spectrum or Gibbs","seed":274361}
rng=np.random.default_rng(out['seed'])
def assert_close(a,b,tol=1e-11):
    assert np.max(np.abs(np.array(a)-np.array(b)))<tol,(a,b)
def rise(x,k):
    if k>=0:
        z=F(1)
        for i in range(k):z*=x+i
        return z
    z=F(1)
    for i in range(-k):z/=x-i-1
    return z
def mom(k,l=0):return rise(F(3,2),k)*rise(F(5),l)/rise(F(13,2),k+l)
mu=F(3,13)
E00=3*16*mom(1,-2)
E01=3*(-8*mom(1,-1)+16*(mom(2,-2)-mu*mom(1,-2)))
E11=3*(4*mom(1)-16*(mom(2,-1)-mu*mom(1,-1))+16*(mom(3,-2)-2*mu*mom(2,-2)+(mu*mu+F(8,169))*mom(1,-2)))
G=[[F(1),F(0)],[F(0),F(12,169)]]
E=[[E00,E01],[E01,E11]]
assert E00==33
assert E00*E11-E01*E01>0
CD=(F(96,95)**6)*(E00+E11/F(12,169))
Cstar=math.pi**2/8*float(CD)+6
out['exact_trial_gram']={'G':[[str(x) for x in row] for row in G],'E':[[str(x) for x in row] for row in E],'CD':str(CD),'Cstar_floating':Cstar}
# Exact 2D face incidence, no shared edge deletion.
def rect(m,n):
    edges=[(i,j,0) for i in range(m) for j in range(n+1)]+[(i,j,1) for i in range(m+1) for j in range(n)]
    ix={e:k for k,e in enumerate(edges)};B=np.zeros((m*n,len(edges)),dtype=np.int64)
    for i in range(m):
      for j in range(n):
        for e,s in [((i,j,0),1),((i+1,j,1),1),((i,j+1,0),-1),((i,j,1),-1)]:B[i*n+j,ix[e]]=s
    return B
def r(mu):return 1/(1+mu/2+np.sqrt(mu+mu*mu/4))
rect_cases=[]
for m,n in [(1,1),(1,2),(1,5),(2,2),(2,3),(3,4),(4,4),(5,3),(6,6),(8,5)]:
 B=rect(m,n);D=B@B.T;L=lambda k:2*np.eye(k,dtype=np.int64)-np.eye(k,k,1,dtype=np.int64)-np.eye(k,k,-1,dtype=np.int64)
 assert np.array_equal(D,np.kron(L(m),np.eye(n,dtype=np.int64))+np.kron(np.eye(m,dtype=np.int64),L(n)))
 exact_eigs=np.sort([4*math.sin(j*math.pi/(2*(m+1)))**2+4*math.sin(k*math.pi/(2*(n+1)))**2 for j in range(1,m+1) for k in range(1,n+1)])
 assert_close(np.linalg.eigvalsh(D),exact_eigs)
 rect_cases.append({'m':m,'n':n,'mu_min':float(exact_eigs[0]),'physical_cold_ratio':float(r(exact_eigs[0])**2)})
out['rectangular_incidence_cases']=rect_cases
qtheta=(23-5*math.sqrt(21))/2
assert_close(qtheta,r(3)**2)
out['theta_cold_limit']={'SU2':qtheta,'U1':float(r(3)),'next_scalar_ratio':float(r(3)*r(5))}
# Independent deterministic Gaussian integral check of complete 1D oscillator formula.
osc=[]
for mu0 in [0.01,0.2,1.,3.,5.,16.]:
 omega=math.sqrt(mu0*mu0+4*mu0)/(2*mu0)
 # y integration via Gauss-Hermite, after absorbing y-only Gaussian.
 aa=.25+.5/mu0+omega/2
 z,w=roots_hermitenorm(100); yy=z/math.sqrt(2*aa); ww=w/math.sqrt(2*aa)
 l0=1/math.sqrt(2*mu0*aa)
 for deg in range(7):
  for x in [-1.3,-.4,.0,.6,1.1]:
   lhs=math.exp(-(.25+.5/mu0)*x*x)/math.sqrt(2*math.pi*mu0)*np.dot(ww,np.exp(x*yy/mu0)*eval_hermite(deg,np.sqrt(omega)*yy))
   rhs=l0*r(mu0)**deg*math.exp(-omega*x*x/2)*eval_hermite(deg,math.sqrt(omega)*x)
   assert abs(lhs-rhs)<2e-8*(1+abs(rhs)),(mu0,deg,x,lhs,rhs)
 osc.append({'mu':mu0,'l0':l0,'ratio':float(r(mu0))})
out['Gaussian_eigenfunction_checks']={'cases':len(osc)*7*5,'parameters':osc}
# Actual normalized SU2 single-link radial identities and scaled density diagnostics.
rad=[]
for beta in [1,2,4,16,64,256,1024]:
 A=ive(2,beta)/ive(1,beta);Et=1-A
 assert Et<=1.5/beta*(1+1e-12)
 den=quad(lambda u:math.exp(-u)*math.sqrt(u)*math.sqrt(2-u/beta),0,min(2*beta,100),epsabs=1e-12)[0]
 et2=quad(lambda u:math.exp(-u)*math.sqrt(u)*math.sqrt(2-u/beta)*math.acos(max(-1.,1-u/beta))**2,0,min(2*beta,100),epsabs=1e-12)[0]/den
 assert et2<=3*math.pi**2/(4*beta)*(1+1e-11)
 rad.append({'beta':beta,'E_defect':Et,'beta_E_angle2':beta*et2})
out['actual_radial_bounds']=rad
# Quaternion exact commutator, gauge and center identities.
def mul(a,b):return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def conj(a):return a*np.array([1.,-1.,-1.,-1.])
def expq(x):
 d=np.linalg.norm(x)
 return np.r_[math.cos(d),x*np.sinc(d/math.pi)]
def randq():
 q=rng.normal(size=4);return q/np.linalg.norm(q)
def V(U):return 2*sum(np.linalg.norm(np.cross(U[i,1:],U[j,1:]))**2 for i in range(3) for j in range(i+1,3))
maxerr=0
for case in range(320):
 U=np.array([randq() for _ in range(3)])
 vv=sum(1-mul(mul(mul(U[i],U[j]),conj(U[i])),conj(U[j]))[0] for i in range(3) for j in range(i+1,3))
 maxerr=max(maxerr,abs(vv-V(U)));assert_close(vv,V(U))
 z=randq(); Ug=np.array([mul(mul(z,u),conj(z)) for u in U]);assert_close(V(Ug),V(U))
 for signs in itertools.product([-1,1],repeat=3):assert_close(V(U*np.array(signs)[:,None]),V(U))
out['commutator_checks']={'random_configurations':320,'center_translates_each':8,'max_abs_error':maxerr}
# Actual magnetic potential tangent, deterministic fixed probes, no Gibbs claim.
local=[]
for case in range(12):
 x=rng.normal(size=(3,3))*.3;Q=2*sum(np.linalg.norm(np.cross(x[i],x[j]))**2 for i in range(3) for j in range(i+1,3))
 errs=[]
 for beta in [64,512,4096,32768]:
  h=beta**(-1/3);val=V(np.array([expq(h*t) for t in x]))/(h**4);errs.append(abs(val-Q))
 assert errs[-1]<errs[0]
 local.append({'Q':Q,'absolute_errors':errs})
out['quartic_tangent_diagnostics']=local
# Exact compact-S3 square completion on polynomial q tests. q is uniform[0,1].
# Matrix identity T+(4t²+8t)Q−4tG = squared-gradient-form+4t² Q2.
def ip_pow(k):return F(1,k+1)
sq=[]
for t in [F(1,4),F(1),F(3),F(8)]:
 for deg in [2,4,7]:
  for i in range(deg+1):
   for j in range(deg+1):
    Gij=ip_pow(i+j);Qij=ip_pow(i+j+1);Q2ij=ip_pow(i+j+2)
    Tij=4*i*j*(ip_pow(i+j-1)-ip_pow(i+j)) if i*j else F(0)
    lhs=Tij+(4*t*t+8*t)*Qij-4*t*Gij
    # integral4q(1−q)(f'+tf)(g'+tg)+4t²q²fg
    rhs=Tij+4*t*(i+j)*(ip_pow(i+j)-ip_pow(i+j+1))+4*t*t*(ip_pow(i+j+1)-ip_pow(i+j+2))+4*t*t*Q2ij
    assert lhs==rhs
  sq.append({'t':str(t),'degree':deg,'entries':(deg+1)**2})
out['exact_S3_square_completion']=sq
# Coercive quartic oscillator fiber: exact polynomial coefficient ledger.
assert F(1,4)+F(1,4)==F(1,2)
assert 2*math.sqrt(F(1,4)*2)==math.sqrt(2)
out['quartic_coercivity_coefficients']={'kinetic_retained':'1/4','fiber_kinetic':'1/4','fiber_potential':2,'two_transverse_ground':'sqrt(2) |x_next|'}
# Soft collective spatial scaling and massive control.
soft=[]
for L in [2,4,8,16,32,64,128,512,2048]:
 mu0=8*math.sin(math.pi/(2*(L+1)))**2;q0=float(r(mu0)**2)
 soft.append({'L':L,'q':q0,'scaled_log_loss':-(L+1)*math.log(q0),'mass1_q':float(r(mu0+1)**2)})
assert abs(soft[-1]['scaled_log_loss']-2*math.sqrt(2)*math.pi)<1e-5
out['spatial_soft_mode']=soft
# Incoming Bessel differential return: actual resolvent/kinetic-energy bound.
kr=[]
for beta in [0.2,0.7,1.,2.,4.,16.,64.,256.]:
 for n in range(1,81):
  c=ive(n+1,beta)/ive(1,beta)
  assert n*(n+2)*c<=2*beta*(1-c)+1e-11
 kr.append({'beta':beta,'orders':80})
out['actual_Bessel_resolvent_checks']=kr
for coeff in itertools.product([F(1,7),F(2,5),F(3,4),F(1)],repeat=3):
 p=math.prod(coeff);one=sum((1-coeff[i])*math.prod(coeff[j] for j in range(3) if j!=i) for i in range(3))
 assert one<=1-p
out['exact_product_kinetic_checks']=64
ge=0.
for _ in range(500):
 U=np.array([randq() for i in range(3)]);grad=[]
 for i in range(3):
  v=4*sum((np.cross(U[j,1:],np.cross(U[i,1:],U[j,1:])) for j in range(3) if j!=i),start=np.zeros(3))
  v4=np.r_[0,v];v4-=np.dot(v4,U[i])*U[i];grad.append(v4)
 vv=V(U);gg=float(np.sum(np.array(grad)**2));assert gg<=32*vv+1e-11
 if vv:ge=max(ge,gg/vv)
out['global_magnetic_gradient_diagnostics']={'cases':500,'max_ratio':ge,'proved_upper':32}
out['status']='PASS'
Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
