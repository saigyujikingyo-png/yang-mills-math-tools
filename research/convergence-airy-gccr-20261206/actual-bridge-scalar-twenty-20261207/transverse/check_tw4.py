from common import *
from graph_common import *
import json
count=0

def ck(t):
 global count
 assert t;count+=1
coords,edges,Q,h=graph(product(range(4),repeat=3));n=len(coords)
marks=[(i,j) for i,j in edges if coords[i][0]==1 and coords[j][0]==2]
B=incidence(n,marks);Qm=Q-2*B*B.T
ck(n==64);ck(len(edges)==144);ck(len(marks)==16);ck(6*n-len(edges)==240)
g=[1,3,3,1];f=[1,2,2,1]
v=s.Matrix([(1 if x<2 else -1)*g[x]*f[y]*f[z] for x,y,z in coords])
ck((v.T*v)[0]==2000);ck((v.T*Qm*v)[0]==-1000)
# Rational point on the genuine SU(2) manifold.
t=F(1,100);us=[]
for a in v:
 z=t*int(a);us.append(((1-z*z)/(1+z*z),2*z/(1+z*z),F(0),F(0)))
for u in us:ck(dot(u,u)==1)
base=len(edges)-2*len(marks)+sum(h)
Fmark=sum((-1 if e in marks else 1)*dot(us[e[0]],us[e[1]]) for e in edges)+sum(int(h[i])*us[i][0] for i in range(n))
gain=Fmark-int(base);ck(gain>F(1,10))
q=[s.Matrix([us[i][a]-I[a] for i in range(n)]) for a in range(4)]
ck(sum((a.T*Qm*a)[0] for a in q)/2==-gain)
# Match all 240 original Wilson faces, not only the reduced graph.
xyz4=[(y,x,0,z) for x,y,z in coords];private,faces=incident(xyz4,L=7)
ck(len(faces)==240)
U={k:I for p in faces for k,_ in p}
for x,u in zip(xyz4,us):U[(x,2)]=u
def tau(p):
 x,mu=p[0][0];nu=p[1][0][1]
 return int(mu==1 and nu==2 and x[1]==1 and x[2]==0)
ck(sum(tau(p) for p in faces)==16)
ck(sum((-1)**tau(p)*value(p,U) for p in faces)==Fmark)
# Cross-capacity direction from the variational witness; no eigenvalue rounding needed.
x=B.T*v
# Rayleigh quotient of Q0^-1/2 update is >1/2 via direct generalized form.
ck(2*(x.T*x)[0]>(v.T*Q*v)[0])
print(json.dumps({'cycle':'TW4','exact_assertions':count,'private_links':64,'incident_faces':240,'sheet_private_faces':16,'trial_norm_squared':str((v.T*v)[0]),'trial_QM_energy':str((v.T*Qm*v)[0]),'trial_rayleigh_exact':'-1/2','unit_SU2_path_parameter':'1/100','marked_action_gain_exact':str(gain),'marked_action_gain_outward':fmt((gain,gain)),'conclusion':'coherent saddle is unstable for a real planar sheet; all off-block factors remain outside','nonabelian_control':'the rational trial uses one U(1) subgroup; no non-Abelian confinement conclusion'},indent=2))
