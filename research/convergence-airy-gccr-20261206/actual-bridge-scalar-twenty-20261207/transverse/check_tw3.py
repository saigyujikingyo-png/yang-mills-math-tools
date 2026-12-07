from common import *
from graph_common import *
import random,json
rng=random.Random(2026120723);count=0

def ck(t):
 global count
 assert t;count+=1
sets={'pair':[(0,0,0),(1,0,0)],'trimer':[(i,0,0) for i in range(3)],'square':list(product(range(2),range(2),range(1))),'cube2':list(product(range(2),repeat=3)),'cube3':list(product(range(3),repeat=3))}
out={}
for name,points in sets.items():
 coords,edges,Q,h=graph(points);n=len(coords);b=incidence(n,[edges[0]]);Qm=Q-2*b*b.T
 r=(b.T*Q.inv(method='DM')*b)[0]
 d0=Q.det(method='domain-ge');d1=Qm.det(method='domain-ge')
 ck(0<r<=s.Rational(1,3));ck(d1==d0*(1-2*r))
 ck(1-2*r>=s.Rational(1,3))
 if name=='trimer':ck(d0==204);ck(d1==86)
 if name=='pair':ck(d0==35);ck(d1==15)
 # Full nonlinear S3 identity, not a tangent approximation.
 for trial in range(20):
  u=[rng.choice(QS) for _ in coords]
  raw=sum((-1 if e==edges[0] else 1)*dot(u[e[0]],u[e[1]]) for e in edges)+sum(int(h[i])*u[i][0] for i in range(n))
  top=len(edges)-2+sum(h);q=[s.Matrix([u[i][a]-I[a] for i in range(n)]) for a in range(4)]
  loss=sum((v.T*Qm*v)[0] for v in q)/2
  ck(top-raw==loss);ck(loss>=0)
 out[name]={'vertices':n,'incident_plaquettes':6*n-len(edges),'grounded_edge_resistance_exact':str(r),'det_unmarked':str(d0),'det_marked':str(d1),'prefactor_squared_exact':str((1-2*r)**(-3))}
print(json.dumps({'cycle':'TW3','exact_assertions':count,'results':out,'unbounded_graph_claim':'proved by Fourier Cauchy-Schwarz, not extrapolated from examples','asymptotic_scope':'fixed finite graph beta to infinity; no uniform block-size remainder'},indent=2))
