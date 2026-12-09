#!/usr/bin/env python3
"""Original incidence, joint Haar convolution and cyclic-lock diagnostics.
No Wilson Gibbs sampling; exact finite incidence and floating diagnostics are separate.
"""
from pathlib import Path
from itertools import product, combinations
from collections import Counter
from fractions import Fraction
import json, math, platform, time
import numpy as np
import scipy
from scipy.special import ive, logsumexp
from numpy.polynomial.legendre import leggauss
import mpmath as mp
import sympy as sp

rng=np.random.default_rng(2026120821)
I=np.array([1.,0,0,0]); basis=np.eye(4)
def mul(a,b):
 return np.r_[a[0]*b[0]-np.dot(a[1:],b[1:]),a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def inv(a):return a*np.array([1.,-1,-1,-1])
def prodq(seq):
 q=I.copy()
 for a in seq:q=mul(q,a)
 return q
def unit():
 a=rng.normal(size=4);return a/np.linalg.norm(a)
def rot(t):return np.array([math.cos(t),math.sin(t),0.,0.])
def small(scale):
 v=rng.normal(size=3)*scale;t=np.linalg.norm(v)
 return np.r_[math.cos(t),v*np.sinc(t/np.pi)]
def shift(x,d,N,k=1):
 z=list(x);z[d]=(z[d]+k)%N[d];return tuple(z)
def face_edges(x,mu,nu,N):
 return [(x,mu,1),(shift(x,mu,N),nu,1),(shift(x,nu,N),mu,-1),(x,nu,-1)]
def key(e):return e[0],e[1]
def val(U,e):return U[key(e)] if e[2]>0 else inv(U[key(e)])
def hol(U,edges):return prodq(val(U,e) for e in edges)
def lattice(N):
 sites=list(product(*(range(n) for n in N)))
 faces=[(x,mu,nu,face_edges(x,mu,nu,N)) for x in sites for mu,nu in combinations(range(4),2)]
 return sites,faces
pairs=list(combinations(range(4),2))
def eta(face,bits,N):
 x,mu,nu,_=face
 return -1 if (bits>>pairs.index((mu,nu)))&1 and x[mu]==N[mu]-1 and x[nu]==N[nu]-1 else 1

def block_fields(U,faces,edges,bits,N):
 private={key(e):i for i,e in enumerate(edges)}
 incident=[f for f in faces if any(key(e) in private for e in f[3])]
 central=[f for f in incident if sum(key(e) in private for e in f[3])==4]
 assert len(central)==1 and len(incident)==21
 external=[f for f in incident if f is not central[0]]
 a=np.zeros((4,4));staples=[[] for _ in range(4)]
 for f in external:
  selected=[e for e in f[3] if key(e) in private];assert len(selected)==1
  idx=private[key(selected[0])];pe=edges[idx];old=U[key(pe)]
  w=[]
  for b in basis:
   U[key(pe)]=b if pe[2]>0 else inv(b)
   w.append(eta(f,bits,N)*hol(U,f[3])[0])
  U[key(pe)]=old;w=np.asarray(w);staples[idx].append(w);a[idx]+=w
 return a,staples,incident,central[0]

out={'status':'RUNNING','seed':2026120821,'scope':'Exact finite geometry plus floating/high-precision diagnostics; no interval proof or Gibbs run.'}
start=time.time(); totalfaces=0;packing=[];exact_cochains=0
for N in [(4,4,4,4),(4,6,4,6),(6,4,6,4)]:
 sites,faces=lattice(N);totalfaces+=len(faces);M=N[0]*N[1]
 blocks={y:face_edges((y[0],y[1],N[2]-1,N[3]-1),2,3,N) for y in product(range(N[0]),range(N[1]))}
 owners={key(e):y for y,ee in blocks.items() for e in ee}
 counts=Counter(); cross=Counter();affected=[]
 for f in faces:
  hit=[owners[key(e)] for e in f[3] if key(e) in owners]
  if hit:counts[len(hit)]+=1;affected.append(f)
  yy=set(hit)
  if len(yy)==2:cross[tuple(sorted(yy))]+=1
  assert len(yy)<=2
 assert counts=={4:M,2:8*M,1:4*M}
 for y in blocks:
  for d in (0,1):
   yy=list(y);yy[d]=(yy[d]+1)%N[d]
   assert cross[tuple(sorted((y,tuple(yy))))]==4
 selected={y for y in blocks if sum(y)%2==0};erased={key(e) for y in selected for e in blocks[y]}
 hits=0
 for f in faces:
  yy={owners[key(e)] for e in f[3] if key(e) in erased}
  assert len(yy)<=1
  if yy:hits+=1
 assert hits==21*M//2
 y=next(y for y in blocks if y not in selected)
 surface=[f for f in faces if f[1:3]==(2,3) and f[0][:2]==y]
 assert len(surface)==N[2]*N[3]
 assert not any(key(e) in erased for f in surface for e in f[3])
 edge_mult=Counter(key(e) for f in surface for e in f[3]);assert all(v==2 for v in edge_mult.values())
 assert sum(f[0][2]==N[2]-1 and f[0][3]==N[3]-1 for f in surface)==1
 for _ in range(32):
  cochain={e:int(rng.integers(2)) for e in edge_mult}
  assert sum(sum(cochain[key(e)] for e in f[3])%2 for f in surface)%2==0
  exact_cochains+=1
 packing.append({'periods':N,'target_faces':M,'all_stack_affected':len(affected),'mixed_faces':counts[2],'independent_blocks':len(selected),'independent_affected':hits})
# Exhaustive independent-set control on the4x4 transverse torus.
adj=[]
for x,y in product(range(4),repeat=2):
 for dx,dy in [(1,0),(0,1)]:adj.append((4*x+y,4*((x+dx)%4)+(y+dy)%4))
maxsize=0;independent_count=0
for mask in range(1<<16):
 if all(not((mask>>a)&1 and (mask>>b)&1) for a,b in adj):
  independent_count+=1;maxsize=max(maxsize,mask.bit_count())
assert maxsize==8
out['geometry']={'original_faces':totalfaces,'packing':packing,'cochain_checks':exact_cochains,'exhaustive_masks':65536,'independent_sets':independent_count,'maximum_independent':maxsize}

# Full original conditional action in all64 genuine twist sectors.
N=(4,4,4,4);sites,faces=lattice(N)
U={(x,d):unit() for x in sites for d in range(4)}
edges=face_edges((0,0,3,3),2,3,N);err=0.;acount=0
for bits in range(64):
 a,ww,inc,cp=block_fields(U,faces,edges,bits,N)
 s=eta(cp,bits,N)
 for _ in range(3):
  us=[unit() for i in range(4)]
  for e,u in zip(edges,us):U[key(e)]=u if e[2]>0 else inv(u)
  direct=sum(eta(f,bits,N)*hol(U,f[3])[0] for f in inc)
  reduced=s*prodq(us)[0]+sum(np.dot(ai,u) for ai,u in zip(a,us))
  err=max(err,abs(direct-reduced));acount+=1
assert err<2e-13
out['original_action']={'twist_sectors':64,'checks':acount,'max_absolute_error':err}

# Explicit periodic zero-external-Gram family and independent site gauges.
N=(4,4,6,6);sites,faces=lattice(N);edges=face_edges((0,0,0,0),2,3,N)
realizations=[];gerr=0.;qcount=0
for theta in [0.,.2,math.pi/2,2.7,math.pi]:
 U={(x,d):I.copy() for x in sites for d in range(4)}
 for x in sites:
  if x[2]==0 and 1<=x[3]<=3:U[(x,2)]=rot(-theta)
 for gauged in [False,True]:
  if gauged:
   gg={x:unit() for x in sites}
   U={ (x,d):mul(mul(gg[x],u),inv(gg[shift(x,d,N)])) for (x,d),u in U.items()}
  a,ww,inc,cp=block_fields(U,faces,edges,0,N)
  h=np.linalg.norm(a,axis=1);G=prodq(ai/hi for ai,hi in zip(a,h))
  dg=max(abs(1-np.dot(w,z)) for row in ww for w,z in combinations(row,2))
  external=[f for f in inc if f is not cp]
  exterr=max(abs(1-hol(U,f[3])[0]) for f in external)
  ee=max(float(np.max(abs(h-5))),abs(G[0]-math.cos(theta)),dg,exterr)
  gerr=max(gerr,ee);qcount+=len(inc)
  assert ee<3e-13
  realizations.append({'theta':theta,'gauge_transformed':gauged,'G_real':float(G[0]),'max_error':ee})
out['gram_holonomy_realization']={'cases':realizations,'original_faces_evaluated':qcount,'max_error':gerr}

# Positive three-dimensional Haar convolution vs high-precision all-spin sum.
mp.mp.dps=160
cache={}
def bessel_ratios(h,N,group='SU2'):
 keyc=(float(h),N,group)
 if keyc in cache:return cache[keyc]
 h=mp.mpf(str(h)); base=1 if group=='SU2' else 0
 if h==0:r=[mp.mpf(1) if n==base else mp.mpf(0) for n in range(base,N+1)]
 else:
  den=mp.besseli(base,h);r=[mp.besseli(n,h)/den for n in range(base,N+1)]
 cache[keyc]=r;return r

def char(n,x):
 if abs(x-1)<mp.mpf('1e-150'):return mp.mpf(n)
 if abs(x+1)<mp.mpf('1e-150'):return mp.mpf(n)*(-1)**(n-1)
 theta=mp.acos(x);return mp.sin(n*theta)/mp.sin(theta)
def series_kernel(beta,hs,gcos):
 N=int(max([beta]+list(hs)))+35
 rr=[bessel_ratios(h,N) for h in [beta]+list(hs)]
 x=mp.mpf(str(gcos));coeff=[mp.fprod(r[n-1] for r in rr) for n in range(1,N+1)]
 K=mp.fsum(mp.mpf(n)*coeff[n-1]*char(n,x) for n in range(1,N+1))
 q=mp.mpf(N+1)**2/N**2*mp.mpf(str(beta))*mp.fprod(mp.mpf(str(h)) for h in hs)/(2*(N+1))**5
 tail=N*N*coeff[-1]*q/(1-q) if q else mp.mpf(0)
 assert K>0 and q<1
 return K,tail,N

def logF(h):
 h=np.asarray(h);hh=np.maximum(h,1e-300)
 val=hh+np.log(2*ive(1,hh)/hh)
 return np.where(h<1e-8,h*h/8,val)
def logsinhc(t):
 t=np.asarray(t);tt=np.maximum(abs(t),1e-100)
 with np.errstate(divide='ignore',invalid='ignore'):
  a=tt+np.log(-np.expm1(-2*tt))-np.log(2*tt)
 return np.where(tt<1e-4,t*t/6-t**4/180,a)
def positive_kernel(beta,hs,gcos,N=100,Nz=32):
 theta=np.arange(1,N+1)*math.pi/(N+1);x=np.cos(theta);w=2*np.sin(theta)**2/(N+1)
 k12=logF(np.sqrt(np.maximum(0,hs[0]**2+hs[1]**2+2*hs[0]*hs[1]*x)))-logF(hs[0])-logF(hs[1])
 k34=logF(np.sqrt(np.maximum(0,hs[2]**2+hs[3]**2+2*hs[2]*hs[3]*x)))-logF(hs[2])-logF(hs[3])
 if abs(gcos)==1:z,zweight=np.array([0.]),np.array([1.])
 else:z,zweight=leggauss(Nz);zweight=zweight/2
 terms=[]
 for zz,wz in zip(z,zweight):
  t=gcos*x-np.sqrt(max(0,1-gcos*gcos))*np.sqrt(1-x*x)*zz
  yy=x[None,:];tt=t[:,None]
  logint=k12[:,None]+k34[None,:]+beta*tt*yy+logsinhc(beta*np.sqrt(np.maximum(0,1-tt*tt))*np.sqrt(1-yy*yy))-logF(beta)
  terms.append(logsumexp(logint+np.log(w[:,None])+np.log(w[None,:]))+math.log(wz))
 return float(np.exp(logsumexp(terms)))

quad=[]
for beta in [.4,1.,4.,16.]:
 for gc in [1.,0.,-1.]:
  hs=[5*beta]*4;ks,tail,n=series_kernel(beta,hs,gc)
  q1=positive_kernel(beta,hs,gc,90,32);q2=positive_kernel(beta,hs,gc,140,48)
  rel=abs(q2/float(ks)-1);ref=abs(q1/q2-1)
  assert rel<2e-10 and ref<2e-10 and tail<abs(ks)*mp.mpf('1e-70')
  quad.append({'beta':beta,'h':hs,'G_real':gc,'series':float(ks),'quadrature':q2,'relative_error':rel,'node_refinement':ref,'tail_relative_bound_decimal':mp.nstr(tail/ks,15),'spin_N':n})
for beta,hs,gc in [(1.7,[.4,1.3,3.1,2.2],.6),(3.,[8.,11.,9.,7.],-.3),(2.,[0.,2.,4.,6.],.4)]:
 ks,tail,n=series_kernel(beta,hs,gc);q1=positive_kernel(beta,hs,gc,90,32);q2=positive_kernel(beta,hs,gc,140,48)
 rel=abs(q2/float(ks)-1);ref=abs(q1/q2-1)
 assert rel<2e-10 and ref<2e-10
 quad.append({'beta':beta,'h':hs,'G_real':gc,'series':float(ks),'quadrature':q2,'relative_error':rel,'node_refinement':ref,'tail_relative_bound_decimal':mp.nstr(tail/ks,15),'spin_N':n})
out['continuous_haar_convolution']={'cases':quad,'max_relative_error':max(z['relative_error'] for z in quad),'precision_digits':mp.mp.dps,'not_interval_certified':True}

# Exact Hessian determinants, positive all-beta bound and full SU2/U1 limits.
Hplus=5*sp.eye(4)+sp.ones(4);Hminus=5*sp.eye(4)-sp.ones(4)
assert Hplus.det()==1125 and Hminus.det()==125
out['flat_hessian']={'plus_eigenvalues':{str(k):v for k,v in Hplus.eigenvals().items()},'minus_eigenvalues':{str(k):v for k,v in Hminus.eigenvals().items()},'determinant_ratio':9,'su2_prefactor':27,'u1_prefactor':3}
asym=[]
for beta in [4.,8.,16.,32.,64.,128.]:
 kp,tp,n=series_kernel(beta,[5*beta]*4,1.);km,tm,_=series_kernel(beta,[5*beta]*4,-1.)
 ratio=km/kp;scaled=ratio*mp.exp(2*beta)
 assert ratio<=mp.mpf(9)**6*mp.exp(-2*beta)
 assert tm<km*mp.mpf('1e-25')
 # Original U1 circle loop control via its exact Fourier series.
 rb=bessel_ratios(beta,n,'U1');rh=bessel_ratios(5*beta,n,'U1')
 coeff=[rb[j]*rh[j]**4 for j in range(n+1)]
 up=coeff[0]+2*mp.fsum(coeff[1:]);um=coeff[0]+2*mp.fsum((-1)**j*coeff[j] for j in range(1,n+1))
 assert um>0
 asym.append({'beta':beta,'SU2_ratio':float(ratio),'SU2_exp2beta_ratio':float(scaled),'U1_exp2beta_ratio':float(um/up*mp.exp(2*beta)),'negative_relative_tail_decimal':mp.nstr(tm/km,15)})
assert abs(asym[-1]['SU2_exp2beta_ratio']/27-1)<.2
assert abs(asym[-1]['U1_exp2beta_ratio']/3-1)<.1
out['flat_center_asymptotics']=asym

# Deterministic comparison for arbitrary frozen unit staples; not ensemble samples.
max_violation=0.;good=0;comparisons=0
for it in range(1600):
 sigma=(-1)**it;scale=[.0001,.001,.01,.03][it%4]
 u0=[small(scale) for i in range(4)];u0[0]=u0[0]*sigma
 wp=[[mul(u0[i],small(scale)) for j in range(5)] for i in range(4)]
 a=np.array([sum(row) for row in wp]);P0=prodq(u0)
 delta0=1-sigma*P0[0];D=delta0+sum(1-np.dot(u0[i],w) for i,row in enumerate(wp) for w in row)
 D=max(0,D);good+=D<=1/168
 test=[unit() for i in range(4)];P=prodq(test)
 for t in [-1,1]:
  actual=t*P[0]+sum(np.dot(ai,ui) for ai,ui in zip(a,test))
  flat=t*sigma*mul(inv(P0),P)[0]+5*sum(np.dot(v,u) for v,u in zip(u0,test))
  violation=abs(actual-flat)-math.sqrt(42*D)
  max_violation=max(max_violation,violation);comparisons+=1
  assert violation<1e-12
assert Fraction(1,32)*Fraction(1,21)*Fraction(1,168)==Fraction(1,112896)
assert Fraction(42,168)==Fraction(1,4)
out['near_locking_comparison']={'pointwise_comparisons':comparisons,'sampled_parameter_sets_admitting_Dstar':int(good),'max_positive_violation':max_violation,'exact_exponential_coefficient':'1/112896','not_gibbs_samples':True}
out['status']='PASS';out['runtime_seconds']=time.time()-start
out['versions']={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'mpmath':mp.__version__,'sympy':sp.__version__}
Path(__file__).with_name('CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
