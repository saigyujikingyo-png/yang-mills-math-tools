#!/usr/bin/env python3
"""Finite exact information identities; high precision diagnostics separately labeled."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json, random
import mpmath as mp
mp.mp.dps=70

def fmp(x):return mp.mpf(x.numerator)/x.denominator

def moments(p,vals):
 m=sum(w*v for w,v in zip(p,vals));return m,sum(w*(v-m)**2 for w,v in zip(p,vals))

def group_info(p,S,Y):
 m,v=moments(p,S);g={}
 for w,x,y in zip(p,S,Y):
  a,b,c=g.get(y,(F(0),F(0),F(0)));g[y]=(a+w,b+w*x,c+w*x*x)
 obs=sum(a*(b/a-m)**2 for a,b,c in g.values())
 missing=sum(c-b*b/a for a,b,c in g.values())
 assert v==obs+missing
 return v,obs,missing,g

checks=0
for n in range(1,5):
 states=list(product((-1,1),repeat=2*n));S=list(map(sum,states))
 Y=[tuple(st[2*j]*st[2*j+1] for j in range(n)) for st in states]
 for q in [F(1,3),F(1,2),F(1),F(2),F(3)]:
  raw=[q**ss for ss in S];Z=sum(raw);p=[w/Z for w in raw]
  full,obs,missing,g=group_info(p,S,Y)
  tb=(q*q-1)/(q*q+1)
  expected=4*n*tb*tb*(1-tb*tb)/(1+tb*tb)
  assert obs==expected
  qinv=[q**(-ss) for ss in S];zi=sum(qinv);pi=[w/zi for w in qinv]
  gi=group_info(pi,S,Y)[3]
  assert all(g[k][0]==gi[k][0] for k in g)
  if q==1:assert obs==0 and full==2*n
  checks+=1

rng=random.Random(130710)
maxerr=mp.mpf(0);generic=0
for rep in range(80):
 N=12;weights=[F(rng.randrange(1,10)) for _ in range(N)];z=sum(weights);base=[w/z for w in weights]
 S=[rng.randrange(-3,4) for _ in range(N)];Y=[rng.randrange(4) for _ in range(N)];q=F(rng.choice([2,3,4]),rng.choice([1,2,3]))
 rawp=[w*q**x for w,x in zip(base,S)];rawm=[w*q**(-x) for w,x in zip(base,S)];zp=sum(rawp);zm=sum(rawm)
 p=[w/zp for w in rawp];pm=[w/zm for w in rawm];full,obs,missing,gp=group_info(p,S,Y)
 gm=group_info(pm,S,Y)[3]
 H=sum(mp.sqrt(fmp(gp[y][0]*gm[y][0])) for y in gp)
 by={}
 for w,x,y in zip(base,S,Y):
  a,b,c=by.get(y,(F(0),F(0),F(0)));by[y]=(a+w,b+w*q**x,c+w*q**(-x))
 compensation=sum(mp.sqrt(fmp(b*c)) for a,b,c in by.values())
 for a,b,c in by.values():assert b*c>=a*a
 H2=compensation/mp.sqrt(fmp(zp*zm));maxerr=max(maxerr,abs(H-H2));assert abs(H-H2)<mp.mpf('1e-65')
 A=2*compensation/fmp(zp+zm)
 assert abs(A-2*mp.sqrt(fmp(zp*zm))/fmp(zp+zm)*H)<mp.mpf('1e-65')
 pip,pim=F(rep+1,3),F(rep+2,5)
 Api=2*mp.sqrt(fmp(pip*pim))*compensation/fmp(pip*zp+pim*zm)
 Aprior=2*mp.sqrt(fmp(pip*pim*zp*zm))/fmp(pip*zp+pim*zm)*H
 assert abs(Api-Aprior)<mp.mpf('1e-65')
 generic+=1

cube=0
for q in [F(1),F(2),F(3),F(10)]:
 states=list(product((-1,1),repeat=5));raw=[q**sum(s) for s in states];Z=sum(raw);p=[w/Z for w in raw]
 vals=[__import__('math').prod(st) for st in states];m,v=moments(p,vals);tb=(q*q-1)/(q*q+1)
 assert m==tb**5 and v==1-tb**10;cube+=1

length=[]
for n,beta in [(1,mp.mpf('.2')),(4,mp.mpf('2')),(16,mp.mpf('4'))]:
 def integrand(s):
  v=mp.tanh(s)**2;dv=2*mp.tanh(s)/(mp.cosh(s)**2)
  return mp.sqrt(n)*dv/mp.sqrt(1-v*v)
 numerical=mp.quad(integrand,[0,beta]);exact=mp.sqrt(n)*mp.asin(mp.tanh(beta)**2)
 assert abs(numerical-exact)<mp.mpf('1e-60')
 length.append({'n_pairs':n,'beta':str(beta),'length':mp.nstr(exact,25),'endpoint_normalized_affinity':'1','midpoint_observed_fisher':'0','midpoint_full_fisher':mp.nstr(8*beta*beta*n,25)})
out={'status':'PASS','pair_exact_cases':checks,'generic_projection_exact_cases':generic,'generic_affinity_diagnostics':generic,'external_prior_affinity_diagnostics':generic,'max_affinity_error_70_digits':mp.nstr(maxerr,6),'deleted_cube_exact_cases':cube,'length_diagnostics':length,'physical_Wilson_MC':False,'new_Lean':False}
Path('R10-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
