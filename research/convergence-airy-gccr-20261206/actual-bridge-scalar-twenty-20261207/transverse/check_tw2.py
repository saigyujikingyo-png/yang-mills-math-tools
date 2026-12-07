from common import *
import json,random
rng=random.Random(2026120722);count=0

def ck(t):
 global count
 assert t;count+=1
L=7;coords=[(0,0,0,0),(0,1,0,0),(0,1,0,1),(0,0,0,1)]
private,fs=incident(coords,L);shared=[p for p in fs if sum(k in private for k,_ in p)==2]
singles={x:[p for p in fs if sum(k in private for k,_ in p)==1 and (x,2) in [k for k,_ in p]] for x in coords}
ck(len(fs)==20);ck(len(shared)==4);ck(all(len(singles[x])==4 for x in coords))
links={key for p in fs for key,_ in p};U={key:I for key in links}
for x in coords:
 for mu in (1,3):
  for s in (-1,1):
   y=shift(x,mu,s,L)
   if (y,2) not in private:U[(y,2)]=tuple(-z for z in I)
for x in coords:
 vals=[]
 for q in BASIS:U[(x,2)]=q;vals.append(sum(value(p,U) for p in singles[x]))
 U[(x,2)]=I;ck(vals==[0]*4)
# Closed nontrivial sheet plus coboundary of one retained link.
eta=((0,0,0,1),1)
def twist(p):
 x,mu=p[0][0];nu=p[1][0][1]
 base=(mu==1 and nu==2 and x[1]==0 and x[2]==0)
 return (int(base)+int(eta in [k for k,_ in p]))%2
ck(sum(twist(p) for p in shared)==1)
ck(all(twist(p)==0 for x in coords for p in singles[x]))
# Check every elementary 3-cube, and all seven representative 12 two-tori.
from itertools import combinations
for x in product(range(L),repeat=4):
 for dirs in combinations(range(4),3):
  bd=[]
  for mu,nu in combinations(dirs,2):
   lam=next(d for d in dirs if d not in (mu,nu))
   bd.extend((face(x,mu,nu,L),face(shift(x,lam,L=L),mu,nu,L)))
  ck(sum(twist(p) for p in bd)%2==0)
for k in range(L):ck(sum(twist(face((k,a,b,0),1,2,L)) for a in range(L) for b in range(L))%2==1)
for _ in range(200):
 us=[rng.choice(QS) for _ in coords]
 for x,u in zip(coords,us):U[(x,2)]=u
 for m in (0,1):
  actual=sum(value(p,U)*(-1)**(m*twist(p)) for p in fs)
  reduced=(-1)**m*dot(us[0],us[1])+dot(us[1],us[2])+dot(us[2],us[3])+dot(us[3],us[0])
  ck(actual==reduced)
vals={}
for beta in (F(1,2),F(1),F(2)):
 b,e=spectral_bias(beta,4)
 ck(0<b[0]<b[1]<1)
 vals[str(beta)]={'closed_cycle_full_spin_bias':fmt(b),'tail_upper':fmt((e,e))[1]}
print(json.dumps({'cycle':'TW2','geometry':'four parallel U2 links, 20 faces','closed_global_twist':'nontrivial12sheet + exact1cochain coboundary','one_private_mark':'yes; compensating outside cap factors retained','exact_assertions':count,'results':vals},indent=2))
