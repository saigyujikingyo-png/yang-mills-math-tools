"""Rational enclosures for SWAP.md, including a finite empirical experiment.

Only the finite checks are automated. The continuous envelope proof is in SWAP.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
import json

from capacity import logbox
from ticket import sqrtbox

G=10**18


def out(x,upper):
    return F(-((-x*G)//1) if upper else (x*G)//1,G)


@lru_cache(None)
def entropy(p):
    assert 0<=p<=1
    if p in (0,1):
        return F(0),F(0)
    return tuple(out(-p*logbox(p)[1-i]-(1-p)*logbox(1-p)[1-i],i)
                 for i in range(2))


def z(p):
    return sqrtbox(4*p*(1-p))


@lru_cache(None)
def lam(u):
    a,b=logbox(1+u*u)
    return out(u/b,0),out(u/a,1)


@lru_cache(None)
def g(u,r):
    p=min(r,1-r)
    a=u*u/(1+u*u)
    if p>=a:
        return z(p)
    y=p/a
    # h(p)-y*h(a) is nonnegative. At u=1 this is h/log(2).
    res=[]
    for i in range(2):
        d=max(F(0),entropy(p)[i]-y*entropy(a)[1-i])
        res.append(out(y*z(a)[i]+lam(u)[i]*d,i))
    return tuple(res)


def cell(u,p):
    gas=g(u,p)
    # g - lambda h, with both quantities bounded separately.
    return gas,tuple(gas[i]-lam(u)[1-i]*entropy(p)[1-i] for i in range(2))


def intervals():
    n=0
    assert 31>F(16,3)**2
    assert 2*logbox(2)[1]<1+sqrtbox(F(15))[0]/8
    for u in (F(1),F(4,5),F(1,2),F(1,4),F(1,8),F(1,32)):
        a=u*u/(1+u*u)
        knots=sorted({F(i,128) for i in range(129)}|{a,1-a})
        for p in knots:
            lo,hi=g(u,p)
            assert lo>=0 and hi<=1+F(1,10**15)
            assert hi<=z(p)[0]+F(1,10**14)
            assert z(p)[1]-lo<=1/(4*lam(u)[1]*logbox(2)[1])+F(1,10**14)
            if u==1:
                assert lo<=entropy(p)[1]/logbox(2)[0]
                assert hi>=entropy(p)[0]/logbox(2)[1]
            if p<a:
                # Extremal posterior {0,a} pays exactly h(p)-(p/a)h(a).
                left=cell(u,p)[1]
                right=cell(u,a)[1]
                assert left[0]<=p/a*right[1] and p/a*right[0]<=left[1]
            assert g(u,1-p)==g(u,p)
        for x,y,w in zip(knots,knots[1:],knots[2:]):
            t=(y-x)/(w-x)
            X,Y,W=cell(u,x),cell(u,y),cell(u,w)
            # At linear pieces use exact formula for F, elsewhere check curvature.
            assert Y[0][0]>=(1-t)*X[0][1]+t*W[0][1]
            if w>a and x<1-a and a<F(1,2):
                assert Y[1][1]<=(1-t)*X[1][0]+t*W[1][0]
            else:
                assert Y[1][0]<=(1-t)*X[1][1]+t*W[1][1]
                assert Y[1][1]>=(1-t)*X[1][0]+t*W[1][0]
            n+=1
    return n


def report(u,pr):
    # sigma swaps coordinates in each consecutive pair.
    assert sum(pr)==1
    return tuple(sum(x*g(u,x/(x+pr[i^1]))[side] for i,x in enumerate(pr))
                 for side in (0,1))


def empirical():
    parents=[(13,2,4,1),(2,7,1,10)]
    truth=[F(x+y,40) for x,y in zip(*parents)]
    report_risk=[]
    Atrue=F(0)
    # Endpoints store report and a noisy independent observation of the label.
    # The equivariant decoder draws its pooled law for that observation.
    for c,p in enumerate(truth):
        q=truth[c^1]
        v=F(3,5)
        r=p/(p+q)
        w=r*v+(1-r)*(1-v)
        report_risk.append(p*(entropy(w)[1]-entropy(v)[0]))
        Atrue+=sqrtbox(p*q)[0]*z(v)[0]
    d=sum(report_risk)
    checks=0
    table=[]
    for u in (F(1),F(1,2),F(1,4)):
        prev=F(-1)
        up=report(u,truth)[0]
        row=[]
        for n in range(1,9):
            val=[F(0),F(0)]
            for k in range(n+1):
                pr=[F(k*x+(n-k)*y,20*n) for x,y in zip(*parents)]
                s=report(u,pr)
                for i in (0,1):
                    val[i]+=F(comb(n,k),2**n)*s[i]
            assert prev<val[0]<=val[1]<up
            assert val[1]-lam(u)[0]*d<Atrue
            prev=val[1]
            row.append(val[0]*10**12//1)
            checks+=1
        table.append(dict(u=str(u),scores_floor_1e12=row))
    assert 0<d<1
    assert sum(sqrtbox(p*truth[i^1])[1] for i,p in enumerate(truth))-sqrtbox(d/logbox(2)[1])[0]<Atrue
    return dict(checks=checks,rows=table,
                joint_affinity_lower_1e12=Atrue*10**12//1,
                pooled_kl_upper_1e12=-((-d*10**12)//1))


def stress():
    erasures=0
    for j in range(65):
        e=F(j,64)
        risk=tuple(e*x for x in logbox(2))
        assert 1-risk[1]/logbox(2)[0]<=1-e<=1-risk[0]/logbox(2)[1]
        assert (1-(1-e))**2<=risk[1]/logbox(2)[0]
        erasures+=1
    cusp=[]
    for i in (4,8,16,32,64):
        r=F(1,2**i)
        cusp.append(z(r)[0]//entropy(r)[1])
    assert all(a<b for a,b in zip(cusp,cusp[1:]))
    # Exact conditional likelihood ratios at each atom of two uniform examples.
    def ratios(rows,pinned):
        ans=[]
        for a,b,c in rows:
            sample=[(u,v) for u,v,w in rows if not pinned or w==c]
            ans.append(F(len(sample)*sample.count((a,b)),
                         sum(u==a for u,v in sample)*sum(v==b for u,v in sample)))
        return set(ans)
    S=[(u,v,u^v) for u,v in product(range(2),repeat=2)]
    assert ratios(S,False)=={1} and ratios(S,True)=={2}
    thermal=[(j,j,j) for j in (0,1)]
    assert ratios(thermal,True)=={1} and ratios(thermal,False)=={2}
    return dict(erasure_checks=erasures,cusp_ratio_floor=cusp,xor_pairs=len(S))


def main():
    return dict(envelope_triples=intervals(),empirical=empirical(),stress=stress())


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
