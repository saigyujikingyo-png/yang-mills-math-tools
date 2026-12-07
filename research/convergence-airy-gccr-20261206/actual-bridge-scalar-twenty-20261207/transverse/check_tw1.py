from common import *
import json,random
rng=random.Random(2026120721); count=0

def ck(t):
 global count
 assert t;count+=1
coords=[(0,j,0,0) for j in (0,1,2)]; private,fs=incident(coords)
singles={x:[p for p in fs if sum(key in private for key,_ in p)==1 and (x,2) in [key for key,_ in p]] for x in coords}
shared=[p for p in fs if sum(key in private for key,_ in p)==2]
ck(len(fs)==16);ck(len(shared)==2);ck([len(singles[x]) for x in coords]==[5,4,5])
links={key for p in fs for key,_ in p}
# A real conditional exterior: center +/-direction-3 U2 neighbors negative.
U={key:I for key in links}
for n in (-1,1):U[(shift(coords[1],3,n),2)]=tuple(-z for z in I)
staples=[]
for x in coords:
 a=[]
 for q in BASIS:U[(x,2)]=q;a.append(sum(value(p,U) for p in singles[x]))
 U[(x,2)]=I;staples.append(a)
ck(staples==[[F(5),0,0,0],[0,0,0,0],[F(5),0,0,0]])
for _ in range(150):
 us=[rng.choice(QS) for _ in coords]
 for x,u in zip(coords,us):U[(x,2)]=u
 for m in (0,1):
  # Choose actual first internal face by the two private endpoints.
  f01=next(p for p in shared if (coords[0],2) in [k for k,_ in p])
  actual=sum(value(p,U)*((-1)**m if p==f01 else 1) for p in fs)
  reduced=5*(us[0][0]+us[2][0])+(-1)**m*dot(us[0],us[1])+dot(us[1],us[2])
  ck(actual==reduced)
vals={}
for beta in (F(1,2),F(1),F(2)):
 b,e=spectral_bias(beta,2,5*beta)
 ck(0<b[0]<b[1]<1)
 vals[str(beta)]={'full_spin_bias_interval':fmt(b),'tail_upper':fmt((e,e))[1]}
print(json.dumps({'cycle':'TW1','geometry':'three parallel U2 links; 16 incident plaquettes','center_staple':'exactly zero in specified actual exterior','assertions_exact':count,'source':'unweighted conditional control only; general source remains in conditional expectation','results':vals},indent=2))
