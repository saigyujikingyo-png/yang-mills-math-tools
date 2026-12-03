"""Finite exact stress test of the entropy seam and conditional inversion.
Three spins per layer, ordinary circle, two observed spins. Not a gauge ensemble."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import log
import json

def run(rate,spatial):
    X=list(product((-1,1),repeat=3))
    s=lambda x:X[x][0]
    # W(a,b) is the unnormalised weight of one three-spin layer and the next three bonds.
    d=[spatial**((a==b)+(b==c)) for a,b,c in X]
    W=[[d[a]*rate**sum(i==j for i,j in zip(X[a],X[b])) for b in range(8)] for a in range(8)]
    W2=[[sum(W[a][i]*W[i][b] for i in range(8)) for b in range(8)] for a in range(8)]
    def marginal(hidden):
        tab=Counter()
        for x in product(range(8),repeat=5):
            k=W2[x[4]][x[0]]
            for a,b in zip(x,x[1:]):k*=W[a][b]
            z=tuple(X[i][:2] for i in x) if hidden else tuple(X[i] for i in x)
            tab[z]+=k
        total=sum(tab.values())
        return {k:F(v,total) for k,v in tab.items()}
    rho=marginal(True)
    left,right,mid=Counter(),Counter(),Counter()
    for v,a in rho.items():
        left[v[:3]]+=a
        right[v[2:]]+=a
        mid[v[2]]+=a
    nu={v:left[v[:3]]*right[v[2:]]/mid[v[2]] for v in rho}
    assert sum(nu.values())==1
    assert all(left[v]==right[v] for v in left)
    errors=[]
    for j in (1,2):
        val=lambda v:v[2-j][0]*v[2+j][0]
        raw=sum(q*val(v) for v,q in rho.items())
        stitched=sum(q*val(v) for v,q in nu.items())
        fit=sum(sum(q*v[2+j][0] for v,q in rho.items() if v[2]==c)**2/mid[c] for c in mid)
        assert raw>stitched==fit
        errors.append(raw-fit)
    a,b=Counter(),Counter()
    for v,p in rho.items():
        k=(v[1][0],v[2][1],v[3][0])
        a[k,v[2][0]]+=p
        b[k,v[2][0]]+=nu[v]
    kl=0
    correction=F(0)
    jump=F(0)
    for r,u in product((-1,1),repeat=2):
        l={x:spatial**(x==u)*rate**(x==r) for x in (-1,1)}
        Z={y:sum(l[x]*rate**(x==y) for x in (-1,1)) for y in (-1,1)}
        t={x:F(x*(rate*Z[x]+Z[-x]),(rate**2-1)*l[x]) for x in (-1,1)}
        for y in (-1,1):
            k=(r,u,y)
            assert sum(l[x]*rate**(x==y)*t[x] for x in (-1,1))==y*Z[y]
            ma=sum(a[k,x] for x in (-1,1))
            mb=sum(b[k,x] for x in (-1,1))
            for x in (-1,1):
                ref=F(l[x]*rate**(x==y),Z[y])
                assert a[k,x]==ma*ref
                kl+=float(b[k,x])*log(float(b[k,x]/mb/ref))
                correction+=b[k,x]*r*(t[x]-y)
                jump+=abs(b[k,x]-mb*ref)
    assert correction==errors[0] and float(jump**2)<=2*kl
    # The two endpoint laws agree. The entropy deficit is localised to the middle after splicing.
    assert sum(nu[v]*v[1][0]*v[2][0] for v in rho)==sum(rho[v]*v[1][0]*v[2][0] for v in rho)
    return dict(time_weight=rate,spatial_weight=spatial,errors=[str(r) for r in errors],
                total_l1=str(jump),seam_kl=round(kl,13),one_step_inverse=str(correction))

if __name__=='__main__':
    print(json.dumps([run(*r) for r in [(2,2),(2,4),(4,3)]],indent=2))
