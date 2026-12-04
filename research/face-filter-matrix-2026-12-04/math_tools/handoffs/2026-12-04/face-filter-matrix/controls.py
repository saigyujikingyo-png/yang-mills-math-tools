"""Exact propagation controls and an independent integration of the single-link Wilson law."""
from fractions import Fraction as F
from itertools import product
from math import exp,sqrt
import numpy as np
from scipy.integrate import quad

def exact():
    spins=list(product([-1,1],repeat=4))
    s,u,j,o=map(F,[.25,.75,.5,.25])
    def p(x):return x/256-11*x*x/64+x**3
    a,b=p(s),p(u)
    m=[F(x[0]+x[1]) for x in spins]
    trans=[[np.prod([(1+r*x*y)/2 for r,x,y in zip((s,u,j,o),xx,yy)]) for yy in spins] for xx in spins]
    assert all(val>0 for row in trans for val in row) and all(sum(row)==1 for row in trans)
    mat=lambda vec:[sum(t*v for t,v in zip(row,vec)) for row in trans]
    x=mat(m);xx=mat(x);xxx=mat(xx)
    f=[i/256-11*k/64+l for i,k,l in zip(x,xx,xxx)]
    x1=[b*y[0]-a*y[1]+F(y[3],2) for y in spins]
    x2=[(b*y[0]-a*y[1])/3+y[2]+F(y[3],4) for y in spins]
    def old(vec):return [sum(val for yy,val in zip(spins,vec) if yy[3]==y[3])/8 for y in spins]
    def sub(vec):return [v-o for v,o in zip(vec,old(vec))]
    def dot(v,w):return sum(k*l for k,l in zip(v,w))/16
    def gram(v,w):return [[dot(i,j) for j in w] for i in v]
    def det(g):return g[0][0]*g[1][1]-g[1][0]*g[0][1]
    ys=[sub(x1),sub(x2)]
    residual=gram([x,f],ys)
    assert residual[0][0]>0 and residual[1]==[0,0] and det(gram(ys,ys))>0 and det(gram([x,f],[x,f]))>0
    # Retaining a common hidden parent with any probability adds only a positive Gram.
    obs=[x,f,x1,x2]
    for h in (F(0),F(1,3),F(2,3),F(1)):
        vals=[[a+h*(b-a) for a,b in zip(old(v),v)] for v in obs]
        for c in product([-1,0,1],repeat=4):
            combine=lambda cols:[sum(ci*a for ci,a in zip(c,row)) for row in zip(*cols)]
            v=combine(vals);w=combine(list(map(old,obs)))
            assert dot(v,v)>=dot(w,w)
    return {"rank_one_contact":[[str(x) for x in row] for row in residual],"same_source_Gram_det":str(det(gram([x,f],[x,f]))),
            "two_reader_cost_det":str(det(gram(ys,ys))),"old_fork_directions":324}

def radial():
    # S^3 Haar in the field direction has weight sqrt(1-u²); the other three coordinates are isotropic.
    n=0
    for r in (0.,.001,.009,.01,.4,2.,6.,13.795128):
        avg=lambda h:quad(lambda x:exp(r*(x-1))*sqrt(max(0,1-x*x))*h(x),-1,1,epsabs=4e-13,epsrel=4e-13)[0]
        norm=avg(lambda x:1.)
        den=82
        for k in range(40,1,-1):den=2*k+r*r/den
        m=1/den
        for dot in (-1.,-.3,0.,.7,1.):
            v=avg(lambda x:dot*x)/norm
            v2=avg(lambda x:dot**2*x*x+(1-dot**2)*(1-x*x)/3)/norm
            np.testing.assert_allclose([v,v2],[r*m*dot,m+(1-4*m)*dot**2],atol=5e-13,rtol=0)
            n+=1
    return n
