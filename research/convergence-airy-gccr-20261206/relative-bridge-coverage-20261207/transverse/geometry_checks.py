"""Exact rational test of the actual eleven-face four-dimensional conditional law."""
from fractions import Fraction as F
from itertools import product,permutations
import random,json
seed=2026120703;rng=random.Random(seed)
COUNT=0
def ck(t):
 global COUNT
 assert t
 COUNT+=1

def mul(a,b):
 s,x,y,z=a;t,u,v,w=b
 return (s*t-x*u-y*v-z*w,s*u+x*t+y*w-z*v,s*v+y*t+z*u-x*w,s*w+z*t+x*v-y*u)
def inv(a):return (a[0],-a[1],-a[2],-a[3])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
I=(F(1),F(0),F(0),F(0));basis=[tuple(F(i==j) for i in range(4)) for j in range(4)]
qs=[tuple(sign*e for e in v) for v in basis for sign in [-1,1]]+[tuple(F(i,2) for i in signs) for signs in product([-1,1],repeat=4)]
L=4
verts=list(product(range(L),repeat=4))
def shift(x,mu):
 y=list(x);y[mu]=(y[mu]+1)%L;return tuple(y)
def face(x,mu,nu):
 return [((x,mu),1),((shift(x,mu),nu),1),((shift(x,nu),mu),-1),((x,nu),-1)]
x=(0,0,0,0);e=(x,2);f=(shift(x,1),2)
allfaces=[face(v,mu,nu) for v in verts for mu in range(4) for nu in range(mu+1,4)]
faces=[p for p in allfaces if e in [x[0] for x in p] or f in [x[0] for x in p]]
singlee=[p for p in faces if e in [x[0] for x in p] and f not in [x[0] for x in p]]
singlef=[p for p in faces if f in [x[0] for x in p] and e not in [x[0] for x in p]]
shared=[p for p in faces if e in [x[0] for x in p] and f in [x[0] for x in p]]
ck(len(faces)==11);ck(len(singlee)==len(singlef)==5);ck(len(shared)==1)
links=set(key for p in faces for key,sgn in p)

def val(p,U):
 q=I
 for key,sgn in p:q=mul(q,U[key] if sgn==1 else inv(U[key]))
 return q[0]
def determinant(A):
 s=F(0)
 for p in permutations(range(4)):
  term=F((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4)))
  for i in range(4):term*=A[i][p[i]]
  s+=term
 return s

for trial in range(24):
 U={key:rng.choice(qs) for key in links}
 U[e]=U[f]=I
 a=[];b=[]
 for B in basis:
  U[e]=B; a.append(sum(val(p,U) for p in singlee))
  U[e]=I;U[f]=B;b.append(sum(val(p,U) for p in singlef));U[f]=I
 O=[]
 for B in basis:
  U[e]=B;row=[]
  for C in basis:U[f]=C;row.append(val(shared[0],U))
  O.append(row)
 for i in range(4):
  for j in range(4):ck(sum(O[k][i]*O[k][j] for k in range(4))==F(i==j))
 ck(determinant(O)==1)
 ck(dot(a,a)<=25 and dot(b,b)<=25)
 for z in range(16):
  u=rng.choice(qs);v=rng.choice(qs);U[e]=u;U[f]=v
  for mark in [1,-1]:
   action=sum(val(p,U) for p in singlee+singlef)+mark*val(shared[0],U)
   reduced=dot(a,u)+dot(b,v)+mark*sum(u[i]*O[i][j]*v[j] for i in range(4) for j in range(4))
   ck(action==reduced)
print(json.dumps({'seed':seed,'lattice':[L]*4,'incident_faces':len(faces),'private_links':2,'exact_rational_exterior_cases':24,'pair_cases_per_exterior':16,'both_marks':True,'exact_assertions':COUNT},indent=2))
