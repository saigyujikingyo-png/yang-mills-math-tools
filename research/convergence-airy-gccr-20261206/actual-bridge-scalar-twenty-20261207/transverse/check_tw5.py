from common import *
from graph_common import *
import json
count=0

def ck(t):
 global count
 assert t;count+=1
coords,edges,Q,h=graph(product(range(2),range(2),range(1)));n=4
B=incidence(n,edges);Qc=Q-2*B*B.T
ck(Q.eigenvals()=={s.Integer(4):1,s.Integer(6):2,s.Integer(8):1})
ck(Qc.eigenvals()=={s.Integer(0):1,s.Integer(2):2,s.Integer(4):1})
ck(Q.det()==1152);ck(Qc.rank()==3)
v=s.Matrix([(-1)**(x+y) for x,y,z in coords]);ck(Qc*v==s.zeros(4,1));ck((v.T*v)[0]==4)
ck(s.trace(Q.inv())==s.Rational(17,24))
# Exact stereographic soft path, retaining all boundary fields4.
t=s.symbols('t',real=True)
u0=(1-t*t)/(1+t*t);us=[s.Matrix([u0,si*2*t/(1+t*t),0,0]) for si in v]
loss=12-(sum(-(us[i].T*us[j])[0] for i,j in edges)+sum(4*u[0] for u in us))
ck(s.factor(loss)==32*t**4/(t*t+1)**2)
W=sum(4*(1-u[0]) for u in us)
ck(s.factor(W)==32*t*t/(t*t+1))
# Soft coordinate z=s^T x/2; r^2=|z|^2, leading loss r^4/8 and source2r^2.
z=s.symbols('z');a=s.sqrt(1-z*z/4)-1
ck(s.limit(8*a*a/z**4,z,0)==s.Rational(1,8))
ck(s.limit(-16*a/z**2,z,0)==2)
# Gaussian moment of actual source and exact exponent bookkeeping.
ck(2*3*s.trace(Q.inv())==s.Rational(17,4))
ck(s.Rational(12,2)-(s.Rational(9,2)+s.Rational(3,4))==s.Rational(3,4))
ck(s.Rational(3,4)+1-s.Rational(1,2)==s.Rational(5,4))
# Verify actual twenty-face action and source for rational soft paths.
xyz4=[(0,x,0,y) for x,y,z in coords];private,faces=incident(xyz4)
shared=[p for p in faces if sum(k in private for k,_ in p)==2]
singles=[p for p in faces if sum(k in private for k,_ in p)==1]
ck(len(faces)==20 and len(shared)==4 and len(singles)==16)
eta={((0,0,0,0),3),((0,1,0,0),3)}
def tau(p):
 x,mu=p[0][0];nu=p[1][0][1]
 base=int(mu==1 and nu==2 and x[1]==0 and x[2]==0)
 return (base+sum(key in eta for key,_ in p))%2
ck(all(tau(p)==1 for p in shared));ck(all(tau(p)==0 for p in singles))
for k in range(7):ck(sum(tau(face((k,a,b,0),1,2)) for a in range(7) for b in range(7))%2==1)
for T in [F(1,10),F(1,20),F(1,100),F(1,1000)]:
 U={k:I for p in faces for k,_ in p}
 for xx,si in zip(xyz4,v):U[(xx,2)]=((1-T*T)/(1+T*T),int(si)*2*T/(1+T*T),F(0),F(0))
 raw=sum((-1 if p in shared else 1)*value(p,U) for p in faces)
 source=sum(1-value(p,U) for p in singles)
 ck(12-raw==32*T**4/(1+T*T)**2);ck(source==32*T*T/(1+T*T))
print(json.dumps({'cycle':'TW5','exact_assertions':count,'detQ0':1152,'nonzero_detQc':16,'zero_modes':3,'soft_loss_leading':'|z|^4/8','actual_internal_source':'sum of sixteen one-private plaquette energies','source_soft_leading':'2|z|^2','source_unmarked_expectation_leading':'17/(4beta)','unweighted_ratio':'216*2^(9/4)*Gamma(3/4)/sqrt(pi) * beta^(3/4)*exp(-8beta)*(1+o(1))','source_weighted_ratio':'216*2^(27/4)*Gamma(5/4)/(17sqrt(pi)) * beta^(5/4)*exp(-8beta)*(1+o(1))','scope':'critical conditional block; global class mass still retains C_m(R)'},indent=2))
