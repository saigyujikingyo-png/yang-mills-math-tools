#!/usr/bin/env python3
"""Rational certificates for NC1; NC2/NC3 assertions are added below.
No representation truncation without the explicit infinite tail.
"""
from fractions import Fraction as F
import json, math
checks=[]
def ck(name, v):
    assert v, name
    checks.append(name)
def exp_neg_upper(x,n=100):
    x=F(x); term=F(1); total=term
    for k in range(1,n+1):
        term*=x/k; total+=term
    return 1/total
q=F(1,2980)
ck('exp(-8) < 1/2980 by reciprocal positive Taylor sum', exp_neg_upper(8,60)<q)
ratio=F(49,25)*q**3
eps2=9*q+25*q**3/(1-ratio)
ck('E(1)^2 < (11/200)^2 including integer-spin tail',eps2<F(11,200)**2)
rho=F(111,200)**2
Hpart=sum(F(d*d)*exp_neg_upper(F(d*d-1,32),120) for d in range(1,25))
rt=F(26,25)**2*exp_neg_upper(F(51,32),60)
Htail=625*exp_neg_upper(F(624,32),120)/(1-rt)
Hub=Hpart+Htail
ck('H_(1/16)(I) < 83 with complete spin tail',Hub<83)
A=83*rho**13
bound=A/(1-A)
ck('thirteen noncentral heat handles beat 1/40000',bound<F(1,40000))
# For a clear minimal-threshold comparison within THIS coarse bound only.
ck('coarse twelve-handle bound does not certify target',83*rho**12/(1-83*rho**12)>F(1,40000))

# Exact degree-4-per-arm Haar cubature on S^3: the 24-cell.
import itertools, random
nodes=[]
for i in range(4):
 for sign in (-1,1):
  u=[F(0)]*4;u[i]=F(sign);nodes.append(tuple(u))
for signs in itertools.product((-1,1),repeat=4):nodes.append(tuple(F(a,2) for a in signs))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def qconj(a):return (a[0],-a[1],-a[2],-a[3])
def qmul(a,b):
 w,x,y,z=a;v,X,Y,Z=b
 return (w*v-x*X-y*Y-z*Z,w*X+x*v+y*Z-z*Y,w*Y+y*v+z*X-x*Z,w*Z+z*v+x*Y-y*X)
def comm(a,b):return qmul(qmul(qmul(a,b),qconj(a)),qconj(b))
for i in range(4):
 ck('24cell second moment '+str(i),sum(a[i]**2 for a in nodes)/24==F(1,4))
 ck('24cell fourth moment '+str(i),sum(a[i]**4 for a in nodes)/24==F(1,8))
for i in range(4):
 for j in range(i):ck('24cell mixed fourth '+str((i,j)),sum(a[i]**2*a[j]**2 for a in nodes)/24==F(1,24))
e0=(F(1),F(0),F(0),F(0));e1=(F(0),F(1),F(0),F(0));e3=(F(0),F(0),F(0),F(1));u=(F(3,5),F(0),F(4,5),F(0))
def dens(a,c,u,v):return 1+c*(dot(a,u)**2-dot(a,v)**2)
matrices=[]
for ca,cb in ((F(0),F(1,2)),(F(1,2),F(1,2)),(F(-1,2),F(1,2)),(F(1,2),F(-1,2))):
 pa=[dens(a,ca,e0,e1) for a in nodes];pb=[dens(b,cb,u,e3) for b in nodes]
 ck('positive polynomial arm densities '+str((ca,cb)),min(pa)>=0 and min(pb)>=0 and sum(pa)==24 and sum(pb)==24)
 M=[F(0)]*4
 for a,wa in zip(nodes,pa):
  for b,wb in zip(nodes,pb):
   C=comm(a,b)
   for k in range(4):M[k]+=wa*wb*C[k]/576
 ea=F(0) if ca==0 else F(1,4);eb=F(0) if cb==0 else F(1,4)
 bound=(ea+eb)/2+ea*eb
 residual=(M[0]-F(1,4),)+tuple(M[1:])
 ck('NC1 full matrix residual cubature '+str((ca,cb)),dot(residual,residual)<=bound**2)
 matrices.append({'ca':str(ca),'cb':str(cb),'M_quaternion':[str(z) for z in M]})
ck('genuinely nonscalar fundamental matrix',matrices[0]['M_quaternion']==['53/200','0','-1/50','0'])

# NC2's reset identity checked on exact rational quaternion trajectories.
rng=random.Random(20261207)
seeds=[e0,e1,e3,u,(F(3,5),F(4,5),F(0),F(0))]
for path in range(30):
 P=e0
 for k in range(12):
  Z=seeds[rng.randrange(len(seeds))]
  C=qmul(qconj(P),Z);P=qmul(P,C)
  ck('NC2 exact reset '+str((path,k)),P==Z)

# NC3 cycle support-covering transfer identity and domination.
def mmul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def mpow(a,n):
 out=[[F(1),F(0)],[F(0),F(1)]]
 while n:
  if n&1:out=mmul(out,a)
  a=mmul(a,a);n//=2
 return out
def cover_trace(g,rho,p):
 q=1-p;T=[[q*rho,p],[q,p]];P=mpow(T,g)
 return P[0][0]+P[1][1]
def cover_enum(g,rho,p):
 out=F(0)
 for x in itertools.product((0,1),repeat=g):
  free=sum(x[i-1]==x[i]==0 for i in range(g));occ=sum(x)
  out+=p**occ*(1-p)**(g-occ)*rho**free
 return out
for g in range(3,9):
 for prob in (F(1,3),F(1,2),F(3,4)):
  ck('NC3 transfer equals exhaustive cover sum '+str((g,prob)),cover_trace(g,rho,prob)==cover_enum(g,rho,prob))
 ck('U1 rho=1 gives no contraction '+str(g),cover_trace(g,F(1),F(1,2))==1)
# Exact finite original-law augmentation check; no independent-bond replacement.
g=4;Zdirect=F(0);Zaug=F(0);weightedcover=F(0)
for x in itertools.product((0,1),repeat=g):
 prior=F(1,3)**sum(x)*F(2,3)**(g-sum(x))
 w=[1+F(1,2)*int(x[i]==x[(i+1)%g]) for i in range(g)]
 total=prior
 for wi in w:total*=wi
 Zdirect+=total
 for n in itertools.product((0,1),repeat=g):
  wt=prior
  for ni,wi in zip(n,w):wt*=wi-1 if ni else 1
  free=sum(n[i-1]==n[i]==0 for i in range(g))
  Zaug+=wt;weightedcover+=wt*rho**free
ck('NC3 exact original side normalizer retained',Zdirect==Zaug)
ck('NC3 source-weighted coverage dominated by independent envelope',weightedcover/Zaug<=cover_trace(g,rho,F(1,3)))
C100=cover_trace(100,rho,F(1,2));A100=83*C100
b100=A100/(1-A100)
ck('NC3 hundred-handle local-side certificate',b100<F(1,40000))
result={'evidence':'EXACT-FINITE-CERTIFICATE for rational inequalities, cubature and finite sums; general theorems require written proofs', 'checks':checks,'number_of_assertions':len(checks),'integer_heat_L2_sq_upper':str(eps2),'integer_heat_L2_upper_for_use':'11/200','rho':str(rho),'heat_trace_upper_decimal_for_display':float(Hub),'heat_trace_tail_upper_decimal_for_display':float(Htail),'thirteen_handle_bound':str(A/(1-A)),'thirteen_handle_bound_decimal_for_display':float(A/(1-A)),'noncentral_exact_fundamental_matrices':matrices,'cycle100_cover_rational':str(C100),'cycle100_bias_rational':str(b100),'cycle100_bias_decimal_for_display':float(b100),'original_toy_prior_normalizer':str(Zdirect),'actual_weighted_toy_coverage':str(weightedcover/Zaug),'dominating_toy_coverage':str(cover_trace(g,rho,F(1,3)))}
print(json.dumps(result,indent=2))
