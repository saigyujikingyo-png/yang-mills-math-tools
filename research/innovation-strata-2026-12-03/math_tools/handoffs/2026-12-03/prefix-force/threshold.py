"""Row compiler for nested thresholds. The caller supplies a legal stratum and a frozen direction."""
from math import isfinite, erfc, sqrt
from fractions import Fraction as Q
import json

def nested(left,right,levels,arm,c,source_pair,eta):
    """left/right are mean shifts along the SAME unit vector. source_pair estimates W on the same draw."""
    k=len(levels)
    if not k or k!=len(c) or any(not isfinite(v) for v in [left,right,arm,source_pair,eta,*c,*levels]):
        raise ValueError("dimension or finite value")
    a,b=([erfc((l-m)/sqrt(2))/2 for l in levels] for m in (left,right))
    resp=[arm*(x-y) for x,y in zip(a,b)]
    cost=[[(min(a[i],a[j])+min(b[i],b[j])-a[i]*b[j]-a[j]*b[i])/2
           for j in range(k)] for i in range(k)]
    gain=2*sum(t*r for t,r in zip(c,resp))-sum(c[i]*c[j]*cost[i][j] for i in range(k) for j in range(k))
    return resp,cost,gain-eta*source_pair

def frozen(cells,cs):
    # The score Gram/cross terms must be unnormalised by stratum mass.
    val=Q(0)
    if len(cells)!=len(cs):raise ValueError("one frozen vector per stratum")
    for (b,g),c in zip(cells,cs):
        if not (len(c)==len(b)==len(g) and all(len(r)==len(c) for r in g)):
            raise ValueError("incompatible Gram")
        val+=sum(2*x*u for x,u in zip(b,c))-sum(z*u*v for u,row in zip(c,g) for z,v in zip(row,c))
    return val

def proof():
    # Three dependent words, two legal endpoint strata. The mass of the rare stratum is 1/10.
    a=[Q(1),Q(2),Q(-1)]
    c=[Q(0),Q(1,2),Q(0)]
    cells=[]
    for w,m in [(Q(9,10),1),(Q(1,10),-1)]:
        cells.append(([w*m*t for t in a],[[w*x*y for y in a] for x in a]))
    u=[Q(4,5)*x for x in c]
    d=[-x for x in c]
    old=frozen(cells,[u,u])
    new=frozen(cells,[c,d])
    assert (old,new)==(Q(16,25),1)
    assert new-old==sum(w*(m-Q(4,5))**2 for w,m in [(Q(9,10),1),(Q(1,10),-1)])
    # Read the whole row on a small three-slice sample. Both reflected orientations are included.
    from math import atanh
    beta=atanh(.5)
    levels=[-1.,0.,1.]
    weights=[.35,.13,.35]
    total=0.
    for y in [-1,1]:
        for x in [-1,1]:
            for z in [-1,1]:
                p=(.5+.25*x*y)*(.5+.25*z*y)/2
                m,n=sqrt(beta)*(x+y),sqrt(beta)*(z+y)
                a,b,t=nested(m,n,levels,x,weights,1.,.125)
                u,v,s=nested(n,m,levels,-x,weights,1.,.125)
                assert a==u and abs(s-t)<1e-14 and max(abs(v[i][j]-b[i][j]) for i in range(3) for j in range(3))<1e-14
                total+=p*t
    assert 0<total<.125
    return dict(fixed=str(old),grouped=str(new),gain=str(new-old),triple_minus_eighth=round(total,12))
if __name__=='__main__':print(json.dumps(proof(),indent=2))
