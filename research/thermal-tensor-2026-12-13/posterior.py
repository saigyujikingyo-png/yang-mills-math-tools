"""Joint score lower estimates for SWAP (W2)-(W6), using exact rational inputs.

For each independent outer sample, supply all paired conditional density
values f_i(W) and f_i(sigma W), using the SAME scale in both columns and
across i. Counts must aggregate independent samples; they are not powers
to assign to a single observation. See SWAP.md for the sampling contract.
"""
from fractions import Fraction as F
from pathlib import Path
from json import loads, dumps
import sys
from capacity import logbox
from ticket import rat, sqrtbox
from swap import lam, z, g

UNIT=10**12


def bernoulli_lower(x,y):
    if y==0:
        raise ValueError("positive candidate mean required")
    if x==y or x<y:
        return F(0)
    if x==1:
        return -logbox(y)[1]
    return x*logbox(x/y)[0]+(1-x)*logbox((1-x)/(1-y))[0]


def lcb(s,n,alpha):
    # Round the bounded observation mean down before inversion.
    x=F(s*UNIT//n,UNIT)
    a,b=0,int(UNIT*x)+1
    risk_hi=-logbox(alpha)[0]
    while a+1<b:
        mid=(a+b)//2
        if n*bernoulli_lower(x,F(mid,UNIT))>=risk_hi:
            a=mid
        else:
            b=mid
    return F(a,UNIT)


def certificate(record):
    d=rat(record["kl_upper"])
    alpha=rat(record["alpha"])
    us=[rat(u) for u in record["preassigned_u"]]
    if d<0 or not 0<alpha<1 or not us or not all(0<u<=1 for u in us):
        raise ValueError("invalid KL, risk or price list")
    samples=[]
    size=None
    for row in record["independent_counts"]:
        n=row["count"]
        vals=row["density_pairs"]
        if type(n) is not int or n<1 or not vals:
            raise ValueError("invalid count or missing pairs")
        if size is None:
            size=len(vals)
        if len(vals)!=size:
            raise ValueError("use the same parent count for every row")
        a=b=F(0)
        for v,w in vals:
            v,w=rat(v),rat(w)
            if v<0 or w<0:
                raise ValueError("density must be nonnegative")
            a+=v
            b+=w
        if a<=0:
            raise ValueError("observed sample must have positive original density")
        samples.append((n,a/(a+b)))
    if not samples:
        raise ValueError("no observations")
    n=sum(w for w,_ in samples)
    per=alpha/(len(us)+1)
    reports=[]
    best=F(0)
    for u in [None]+us:
        if u is None:
            s=sum(w*z(p)[0] for w,p in samples)
            cost=F(0) if d==0 else sqrtbox(d/logbox(2)[0])[1]
        else:
            s=sum(w*g(u,p)[0] for w,p in samples)
            cost=lam(u)[1]*d
        s=max(F(0),s)
        x=lcb(s,n,per)
        if x:
            assert n*bernoulli_lower(F(s*UNIT//n,UNIT),x)>=-logbox(per)[0]
        best=max(best,x-cost)
        reports.append(dict(u=str(u) if u is not None else "z",
                            observed_lower=s*UNIT//n,population_lower=int(x*UNIT),
                            cost_upper=-((-cost)*UNIT//1),
                            net_lower=max(0,(x-cost)*UNIT//1)))
    return dict(grid=UNIT,observations=n,parents_per_observation=size,
                kl_upper=str(d),risk_if_iid=str(alpha),risk_per_row=str(per),
                rows=reports,affinity_lower=best*UNIT//1,
                heat_trace_upper_if_applicable=(
                    str(F(UNIT,best*UNIT//1)) if best*UNIT>=1 else None))


def smoke():
    assert lcb(F(0),32,F(1,10))==0
    p=lcb(F(32),32,F(1,10))
    assert p**32<=F(1,10) and (p+F(1,UNIT))**32>F(1,10)
    base=dict(kl_upper=0,alpha="1/5",preassigned_u=[1],
              independent_counts=[dict(count=7,density_pairs=[["1/2",1],[1,2]])])
    scaled=dict(base,independent_counts=[dict(count=7,density_pairs=[[2,4],[4,8]])])
    assert certificate(base)==certificate(scaled)
    assert certificate(base)["affinity_lower"]>0
    for bad in ([],[[0,0]],[[-3,6]]):
        obj=dict(base,independent_counts=[dict(count=5,density_pairs=bad)])
        try:
            certificate(obj)
        except ValueError:
            continue
        raise AssertionError("invalid observation passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    smoke()
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("posterior-input.json")
    print(dumps(certificate(loads(path.read_text())),indent=2))
