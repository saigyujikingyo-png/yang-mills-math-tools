#!/usr/bin/env python3
"""Independent scoped cold controls for ETD18 R9–R10; not author ZIP replay."""
from itertools import product,combinations
from fractions import Fraction as F
from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parent
repo=next(p for p in root.parents if (p/'RESEARCH-STATE.json').is_file())
file=repo/'research/convergence-airy-gccr-20261206/ETD18-CORRELATED-HEAT-TOPOLOGY.md'
ncheck=0

def ck(x,s):
 global ncheck
 if not x:raise AssertionError(s)
 ncheck+=1

tori=[]
for N in [(2,2,3,3),(2,3,2,3),(3,2,3,2)]:
 vertices=list(product(*(range(n) for n in N)))
 links=[(x,mu) for x in vertices for mu in range(4)]
 lid={x:i for i,x in enumerate(links)}
 faces=[(x,mu,nu) for x in vertices for mu,nu in combinations(range(4),2)]
 def step(x,mu):
  y=list(x);y[mu]=(y[mu]+1)%N[mu];return tuple(y)
 def bdy(face):
  x,mu,nu=face
  return (1<<lid[x,mu])^(1<<lid[step(x,mu),nu])^(1<<lid[step(x,nu),mu])^(1<<lid[x,nu])
 b=[bdy(f) for f in faces]
 def coboundary(mask):return sum(((edge&mask).bit_count()%2)<<i for i,edge in enumerate(b))
 def stack(a,c):return sum(1<<i for i,(x,mu,nu) in enumerate(faces) if (mu,nu)==(2,3) and x[2]==a and x[3]==c)
 for a in range(N[2]):
  for c in range(N[3]):
   lam=sum(1<<lid[x,3] for x in vertices if x[2]==(a+1)%N[2] and x[3]==c)
   ck(coboundary(lam)==stack(a,c)^stack((a+1)%N[2],c),'R9 stack x2 move')
   lam=sum(1<<lid[x,2] for x in vertices if x[2]==a and x[3]==(c+1)%N[3])
   ck(coboundary(lam)==stack(a,c)^stack(a,(c+1)%N[3]),'R9 stack x3 move')
 witness=sum(1<<i for i,(x,mu,nu) in enumerate(faces) if (mu,nu)==(2,3) and x[0]==x[1]==0)
 wb=0
 for i in range(len(faces)):
  if witness>>i&1:wb^=b[i]
 ck(wb==0,'R9 closed 23 plane')
 ck(witness.bit_count()==N[2]*N[3],'R9 sharp minimal area witness')
 for a in range(N[2]):
  for c in range(N[3]):ck((witness&stack(a,c)).bit_count()%2==1,'R9 odd in every disjoint stack')
 for nu in [1,2,3]:
  temporal=sum(1<<i for i,(x,mu,v) in enumerate(faces) if (mu,v)==(0,nu) and x[0]==x[nu]==0)
  ck((witness&temporal).bit_count()%2==0,'R9 temporal neutrality')
 tori.append({'periods':N,'faces':len(faces),'K':N[2]*N[3]})

parity=[]
for K in range(1,8):
 states=list(product([0,1],repeat=K));ev=[x for x in states if sum(x)%2==0]
 A=F(7);B=F(2)
 def heat(x,y):
  z=F(1)
  for a,b in zip(x,y):z*=A if a==b else B
  return z
 zero=(0,)*K;one=(1,)+(0,)*(K-1)
 z0=sum(heat(zero,x) for x in ev)/len(ev)
 z1=sum(heat(one,x) for x in ev)/len(ev)
 ck((z0-z1)/(z0+z1)==((A-B)/(A+B))**K,'R10 exact adverse parity scalar')
 # The evaluation-side collision formula is group convolution at 2u.
 coll=sum(heat(x,y) for x in states for y in states)/len(states)**2
 ck(coll==((A+B)/2)**K,'R10 collision norm central orbit sum')
 parity.append({'K':K,'bias':str((z0-z1)/(z0+z1))})

# Missing pair-flip source symmetry invalidates the raw two-sector/projected equality.
K=2;states=list(product([0,1],repeat=K));weights={(0,0):F(4),(0,1):F(1),(1,0):F(1),(1,1):F(1)}
def h(x,y):return (F(7) if x[0]==y[0] else F(2))*(F(7) if x[1]==y[1] else F(2))
values={a:sum(weights[x]*h(a,x) for x in states) for a in states}
raw=(values[(0,0)]-values[(1,0)])/(values[(0,0)]+values[(1,0)])
proj=sum((-1)**sum(a)*values[a] for a in states)/sum(values.values())
ck(raw==F(35,117) and proj==F(25,189) and raw!=proj,'selective source symmetry guard is essential')

out={'artifact':str(file),'sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'integration_head':'346b0158220f15e48ed8246cf59df50ad5aeee96','scope':'R9-R10 displayed formulas, independent finite GF2 and central sign sums','author_ZIP_accessed':False,'author_ZIP_replayed':False,'new_ETD_cycles':0,'assertions_passed':ncheck,'tori':tori,'parity_controls':parity,'source_guard_countercontrol':{'raw_bias':str(raw),'projected_bias':str(proj)},'not_claimed':['actual HW/Wilson sampling','interval verification of Poisson asymptotics','physical mass gap']}
(root/'REVIEW-ETD18-R9-R10-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
