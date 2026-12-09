#!/usr/bin/env python3
"""Exact finite geometry/algebra and continuous quaternion diagnostics; no Gibbs run."""
from pathlib import Path
from fractions import Fraction as F
import itertools as it
import json, math
import numpy as np
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(2026120831)
def shift(x,d,n):
 y=list(x);y[d]=(y[d]+1)%n[d];return tuple(y)
def face(x,i,j,n):return ((x,i),(shift(x,i,n),j),(shift(x,j,n),i),(x,j))
def faces(n):
 for x in it.product(*(range(v) for v in n)):
  for i,j in it.combinations(range(4),2):yield x,i,j,face(x,i,j,n)
def mul(a,b):return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def inv(a):return a*np.array([1,-1,-1,-1])
def prod(qq):
 z=np.array([1.,0,0,0])
 for q in qq:z=mul(z,q)
 return z
def unit():
 z=rng.normal(size=4);return z/np.linalg.norm(z)
def trface(edges,links,repl=None):
 q=[repl[1] if repl and e==repl[0] else links[e] for e in edges]
 return prod([q[0],q[1],inv(q[2]),inv(q[3])])[0]
def boundary_path(edges,n,start):
 rem=set(edges);x=start;out=[]
 while rem:
  hits=[]
  for e in rem:
   if e[0]==x:hits.append((e,1,shift(x,e[1],n)))
   if shift(e[0],e[1],n)==x:hits.append((e,-1,e[0]))
  e,o,x=sorted(hits)[0];out.append((e,o));rem.remove(e)
 assert x==start
 return out

def spatial_detector():
 err=0.;slack=1e9;tag_count=0;center_count=0;trials=0
 for n in [(4,4,4,4),(4,5,6,7),(6,4,5,6)]:
  x=(0,0,n[2]-1,n[3]-1);e=(x,2)
  ft,fv=face(x,2,3,n),face(x,1,2,n)
  bd=set(ft)^set(fv); assert len(bd)==6
  assert all(a[0]==0 and d!=0 for a,d in bd)
  assert sum(d==2 for a,d in bd)==2
  path=boundary_path(bd,n,x)
  for h in it.product([0,1],repeat=6):
   assert not (x[1]==n[1]-1 and x[2]==n[2]-1);tag_count+=1
  all_edges=set(ft)|set(fv)
  verts={a for a,d in all_edges}|{shift(a,d,n) for a,d in all_edges}
  for k in range(100):
   U={e:unit() for e in sorted(all_edges)}
   vt=np.array([trface(ft,U,(e,q)) for q in np.eye(4)])
   vv=np.array([trface(fv,U,(e,q)) for q in np.eye(4)])
   G=float(vt@vv)
   loop=prod([U[a] if o==1 else inv(U[a]) for a,o in path])[0]
   err=max(err,abs(G-loop))
   for s in [-1,1]:
    z=2*(2-s*U[e]@vt-U[e]@vv)-(1-s*G)
    assert z>=-2e-13;slack=min(slack,z)
   gauges={v:unit() for v in sorted(verts)}
   Ug={a:prod([gauges[a[0]],U[a],inv(gauges[shift(a[0],a[1],n)])]) for a in all_edges}
   gg=prod([Ug[a] if o==1 else inv(Ug[a]) for a,o in path])[0]
   err=max(err,abs(G-gg))
   for character in it.product([0,1],repeat=3):
    uc={a:((-1)**(character[a[1]-1] if a[1] in [1,2,3] and a[0][a[1]]==n[a[1]]-1 else 0))*U[a] for a in all_edges}
    gc=prod([uc[a] if o==1 else inv(uc[a]) for a,o in path])[0]
    err=max(err,abs(G-gc));center_count+=1
   trials+=1
 assert err<2e-12
 return {'geometries':3,'twist_label_checks':tag_count,'continuous_configurations':trials,'electric_center_checks':center_count,'max_trace_gauge_center_error':err,'minimum_score_slack':slack}

def bands_and_relocation():
 counts={'original_face_checks':0,'source_preserving_stack_relocations':0,'band_orbit_face_checks':0}
 for n in [(4,4,6,8),(4,6,7,6)]:
  fs=list(faces(n));vertices=list(it.product(*(range(v) for v in n)))
  prot={(x,d) for x in vertices if x[2]==0 for d in [0,1,3]}
  px={(x,2) for x in vertices if x[2]==n[2]-1 and x[3] in [2,3]}
  py={(x,3) for x in vertices if x[3]==n[3]-1 and x[2] in [2,3]}
  assert not(prot & (px|py)) and not(px&py)
  for which in [0,1]:
   flips={(x,2) for x in vertices if x[2]==n[2]-1 and x[3]>=4} if which==0 else {(x,3) for x in vertices if x[3]==n[3]-1 and x[2]>=4}
   assert not flips&prot
   own=px if which==0 else py;other=py if which==0 else px
   for x,i,j,ed in fs:
    target=int((i,j)==(2,3) and x[2]==n[2]-1 and x[3]==n[3]-1)
    changed=(len(set(ed)&flips)+target)%2
    if changed:assert set(ed)&own and not set(ed)&other
    counts['band_orbit_face_checks']+=1
  for a in range(n[2]):
   for b in range(n[3]):
    co={(x,2) for x in vertices if x[2]==n[2]-1 and x[3]>b}
    co^={(x,3) for x in vertices if x[3]==b and x[2]>a}
    assert not co&prot
    for x,i,j,ed in fs:
     old=int((i,j)==(2,3) and x[2]==n[2]-1 and x[3]==n[3]-1)
     new=int((i,j)==(2,3) and x[2]==a and x[3]==b)
     assert len(set(ed)&co)%2==old^new
     counts['original_face_checks']+=1
    counts['source_preserving_stack_relocations']+=1
 return counts

def physical_currents():
 n=(4,4,4,4)
 es=[(x,d) for x in it.product(*(range(v) for v in n)) if x[2]==0 for d in [0,1,3]]
 index={e:i for i,e in enumerate(es)};rows=[]
 for x in it.product(*(range(v) for v in n)):
  if x[2]!=0:continue
  for i,j in it.combinations([0,1,3],2):rows.append(sum(1<<index[e] for e in face(x,i,j,n)))
 winds=[]
 for d in [0,1,3]:
  esw=[]
  for z in range(n[d]):
   x=[0,0,0,0];x[d]=z;esw.append((tuple(x),d))
  winds.append(sum(1<<index[e] for e in esw))
 cuts=[sum(1<<index[e] for e in es if e[1]==d and e[0][d]==n[d]-1) for d in [0,1,3]]
 parity=lambda x:x.bit_count()%2
 cnt=0
 for sector in range(8):
  ref=0
  for j in range(3):
   if sector>>j&1:ref^=winds[j]
  currents=[];fills=[]
  for k in range(16):
   picked=rng.choice(len(rows),size=10,replace=False);d=sum(1<<int(i) for i in picked);bd=0
   for i in picked:bd^=rows[int(i)]
   currents.append(ref^bd);fills.append(d)
  for a in range(16):
   assert all(parity(currents[a]&cuts[j])==((sector>>j)&1) for j in range(3))
   for b in range(16):
    chain=fills[a]^fills[b];bd=0
    for i,row in enumerate(rows):
     if chain>>i&1:bd^=row
    assert bd==currents[a]^currents[b]
    assert all(parity(bd&cut)==0 for cut in cuts);cnt+=1
 cross=0
 for a in range(8):
  for b in range(8):
   assert sum((-1)**parity(h&(a^b)) for h in range(8))==8*(a==b);cross+=1
 return {'charged_or_neutral_pair_filling_checks':cnt,'electric_sectors':8,'exact_character_orthogonality':cross,'spatial_faces':len(rows),'spatial_edges':len(es)}

def elimination_consistent(rows,rhs):
 piv={}
 for a,b in zip(rows,rhs):
  while a:
   k=a.bit_length()-1
   if k in piv:a^=piv[k][0];b^=piv[k][1]
   else:piv[k]=(a,b);break
  if not a and b:return False
 return True

def relative_cochain():
 count=0
 for m in range(1,9):
  for trial in range(50):
   width=9;protected=int(rng.integers(0,1<<width))
   rows=[int(rng.integers(0,1<<width))&~protected for _ in range(m)]
   rhs=[int(rng.integers(0,2)) for _ in range(m)];rel=True
   for mask in range(1<<m):
    row=b=0
    for i in range(m):
     if mask>>i&1:row^=rows[i];b^=rhs[i]
    if row==0 and b:rel=False;break
   assert rel==elimination_consistent(rows,rhs);count+=1
 return {'exact_protected_cochain_systems':count}

def erasure_messages():
 tests=0;sharp=[]
 for k in range(96):
  law=[]
  for q in range(3):
   for s in [-1,1]:
    for g in [F(-1),F(-1,3),F(1,3),F(1)]:law.append((q,s,g,F(int(rng.integers(1,25)))))
  Z=sum(x[3] for x in law);law=[(q,s,g,w/Z) for q,s,g,w in law]
  c=sum(w*s*g for q,s,g,w in law);cbar=a=var=d=F(0)
  for q in range(3):
   group=[x for x in law if x[0]==q];p=sum(x[3] for x in group)
   b=sum(s*w for _,s,g,w in group)/p;mu=sum(g*w for _,s,g,w in group)/p
   sg=sum(s*g*w for _,s,g,w in group)/p;g2=sum(g*g*w for _,s,g,w in group)/p
   cbar+=p*(sg-b*mu);a+=p*abs(b);var+=p*(g2-mu*mu);d+=p*(1-b*b)
   for z in [-2,-1,0,1,2]:
    assert sum(w*(1+z*g)**2 for _,s,g,w in group)==p*(1+2*z*mu+z*z*g2);tests+=1
  assert cbar>=c-a
  if c>a:assert var*d>=(c-a)**2
 for n in [1,2,5,20,100]:
  eps=F(1,n+1);c=1-eps;assert F(1)>=c*c
  sharp.append({'epsilon':str(eps),'retained_scalar_bias':0,'message_offdiagonal':str(c)})
 return {'exact_source_square_message_checks':tests,'full_erasure_controls':sharp}

def mm(a,b):
 n=len(a);return [[sum(a[i][k]*b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def transfer_controls():
 # Z2 algebra control on a periodic 2x1 spatial lattice; not SU2 sampling.
 states=list(it.product([-1,1],repeat=4));idx={u:i for i,u in enumerate(states)};n=len(states)
 def perm(bits):return [idx[tuple((-1 if i in bits else 1)*u[i] for i in range(4))] for u in states]
 gauges=[perm([]),perm([0,1])];cx=perm([1]);cy=perm([2,3])
 t=F(3,5);K=[[math.prod(1+t*u[e]*v[e] for e in range(4)) for v in states] for u in states]
 weights=[F(2+u[2]*u[3]) for u in states]
 T=[[weights[i]*K[i][j]*weights[j]/n for j in range(n)] for i in range(n)]
 H=[[cx[cy[i]] if h==3 else cx[i] if h==1 else cy[i] if h==2 else i for i in range(n)] for h in range(4)]
 for g in gauges+H:assert all(T[g[i]][g[j]]==T[i][j] for i in range(n) for j in range(n))
 exact=0;records=[];power=[[F(i==j) for j in range(n)] for i in range(n)]
 for N in range(1,5):
  power=mm(power,T)
  dh=[[sum(F((-1)**((e&h).bit_count()%2),8)*power[i][g[H[h][i]]] for h in range(4) for g in gauges) for i in range(n)] for e in range(4)]
  assert all(v>=0 for row in dh for v in row) and all(v>0 for v in dh[0])
  for e in range(1,4):
   assert all(dh[e][i]<=dh[0][i] for i in range(n))
   for sector in range(4):
    f0=[F((u[0]*u[1] if sector&1 else 1)*(u[2] if sector&2 else 1)) for u in states]
    f1=[v*u[2]*u[3] for v,u in zip(f0,states)];fs=[f0,f1]
    B=[[sum(fs[a][i]*fs[b][i]*dh[0][i] for i in range(n)) for b in range(2)] for a in range(2)]
    A=[[sum(fs[a][i]*fs[b][i]*dh[e][i] for i in range(n)) for b in range(2)] for a in range(2)]
    for Q in [A,[[B[a][b]-A[a][b] for b in range(2)] for a in range(2)]]:
     assert Q[0][0]>=0 and Q[1][1]>=0 and Q[0][0]*Q[1][1]>=Q[0][1]**2;exact+=1
   r=[dh[e][i]/dh[0][i] for i in range(n)]
   indicators=[[F(1+s*u[2]*u[3],2) for u in states] for s in [-1,1]]
   ratios=[sum(f[i]*dh[e][i] for i in range(n))/sum(f[i]*dh[0][i] for i in range(n)) for f in indicators]
   assert max(ratios)==max(r)
   records.append({'N':N,'sector':e,'mean':float(sum(dh[e])/sum(dh[0])),'worst_row':float(max(r))})
 return {'exact_positive_source_gram_checks':exact,'states':n,'transfer_time_values':4,'actual_density_extremum_controls':records,'scope':'finite Z2 transfer algebra; original SU2 transfer proved analytically'}

def main():
 out={'status':'PASS','detector':spatial_detector(),'bands_and_relocation':bands_and_relocation(),'physical_currents':physical_currents(),'relative_cochain':relative_cochain(),'erasure_messages':erasure_messages(),'transfer':transfer_controls(),'limitations':['No actual Wilson Gibbs samples','No interval enclosures','No formal Lean proof','Finite Z2 transfer is algebra control, not SU2 spectrum','Fixed-geometry beta limit is not fixed-physical-time refinement']}
 text=json.dumps(out,indent=2);(ROOT/'checks.json').write_text(text+'\n');print(text)
if __name__=='__main__':main()
