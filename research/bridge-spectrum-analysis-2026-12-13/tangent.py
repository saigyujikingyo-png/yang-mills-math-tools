"""A bounded two-band readout and a certified top thermal probability.

'mean_lower' is for score() under its stated mixture. All JSON inputs are
integers or quoted rational strings. The program checks arithmetic, not the
ownership of the data, independence or validity of an experimental bound.
"""
from fractions import Fraction as F
from math import isqrt
import json
from boundcore import log_pos, require
from capacity import expminus


def rational(x):
    require(type(x) in (int, str, F), "integer or rational string required")
    return F(x)


def score(p, r, m):
    """Draw from P with probability m/(m+1), else R, then evaluate BOTH."""
    p,r,m=map(rational,(p,r,m))
    require(m>=2 and min(p,r)>=0)
    if not p or not r:
        return F(0)
    return (m+1)**2*p*r/((m*p+r)*(p+m*r))


def batch(rows,m):
    """rows are the two conditional densities at the same observed point.

    The proposal first chooses the branch of score(). Then draw a uniform
    common index or two uniform ordered DISTINCT indices accordingly.
    """
    u=v=p=r=F(0)
    n=0
    for x,y in rows:
        x,y=map(rational,(x,y))
        require(min(x,y)>=0)
        r+=x*v+y*u
        u+=x
        v+=y
        p+=x*y
        n+=1
    require(n>=2)
    return score((n-1)*p,r,m)


def certificate(m,a,c,digits=32):
    """Return branch, B, x for the guaranteed inequality 1/K >= B exp(-x)."""
    m,a,c=map(rational,(m,a,c))
    require(m>=2 and 0<=a<=m/(m+1) and c>=0, "infeasible inputs")
    if not a:
        return "zero",F(0),F(0)
    if c*(1-a)<=2*a-1:
        return "single",a/((1-a)*m),c
    u=1-a/m
    kmax=m/a-1
    if c>=a*(kmax-1/kmax):
        return "moment",a/u,c*u/a
    # A rational tangent remains valid even away from the exact optimum.
    v=c/a
    scale=10**digits
    k=(v+F(isqrt((v*v+4)*scale**2//1),scale))/2
    require(k>=1)
    z=a*(k+1)**2/k-c
    require(z>0)
    return "tangent",k*z*z/(4*m),k-1


def upper_log(b,x):
    # log K <= x - log b. It remains meaningful for vanishing lower endpoints.
    return x+log_pos(1/b)[1] if b<=1 else x-log_pos(b)[0]


def lower(b,x):
    if x>120 or not b:
        return F(0)
    # Range reduction, followed by downward rounding at each square.
    count=0
    while x>1:
        x/=2
        count+=1
    v=expminus(x,False)
    for _ in range(count):
        v=F(v*v*10**48//1,10**48)
    return b*v


def solve(row):
    m,w,d=map(rational,(row["aspect"],row["mean_lower"],row["delta_upper"]))
    require(0<=w<=1)
    a=w*m/(m+1)
    branch,b,x=certificate(m,a,d)
    log_hi=upper_log(b,x) if b else None
    return dict(status="conditional arithmetic only",branch=branch,
                top_floor_e15=lower(b,x)*10**15//1,
                prefactor=str(b),exponent_cost=str(x),
                log_K_upper_e15=None if log_hi is None else -((-log_hi*10**15)//1),
                linear89_numerical_test=bool(b and log_hi<=log_pos(m)[0]-22*log_pos(2)[1]))


def verify():
    from itertools import product
    out={}
    branches={}
    for m in (2,3,7,100):
        for i in range(1,21):
            a=F(i*m,20*(m+1))
            for c in map(F,("0","1/200","1/2","2","5","12","150")):
                mode,b,x=certificate(m,a,c)
                branches[mode]=branches.get(mode,0)+1
                v=lower(b,x)
                # Compare with all two-point laws supported at 0 and y.
                # Such a law has expected z=a and E x^2=a/(1-y)<=m.
                for h in [0,1,4,7,8]:
                    y=a+(1-a-a/m)*h/8
                    ref=a*a/(m*y*(1-y))
                    assert upper_log(b,x)+F(1,10**22)>=upper_log(ref,c*y/a)
                assert 0<=v<=1
                assert v+F(1,10**21)>=max(F(0),2*a-c/2)**2/m
    out['branches']=branches
    assert min(branches.values())>0 and len(branches)==3
    # Direct positive half-transfer sum with all kernels rational. No hidden KL.
    count=0
    for u,v,z in product(range(1,6),range(1,6),range(4)):
        if z*z>u*v:
            continue
        total=u*u+v*v+2*z*z
        p=[[F(u*u,total),F(z*z,total)],[F(z*z,total),F(v*v,total)]]
        for m in (2,5,23):
            a=0
            for i,j in product(range(2),repeat=2):
                w=p[i][j]
                r=sum(p[i])*sum(p[j])
                val=score(w,r,m)
                assert 0<=val<=1
                a+=val*(m*w+r)*m/(m+1)**2
            name,b,c=certificate(m,a,0)
            t=2*lower(b,c)*total-total
            assert t<=0 or t*t<=(u+v)**2*((u-v)**2+4*z*z)
            count+=1
    out['direct']=count
    # Disjoint empirical support despite independent reports and a true top of 1.
    assert batch([(1,1),(0,0),(0,0)],8)==0
    assert batch([(1,0),(0,1),(0,0)],8)==0
    assert score(1,1,8)==1
    # k diagonal copies saturate the score/eigenvalue law at aspect m=k.
    for k in (2,3,7,100,10**6):
        a=F(1,2)
        mode,b,x=certificate(k,a,0)
        assert lower(b,x)==F(1,k)
    out["example"]=solve(dict(aspect=4,mean_lower="5/16",delta_upper=1))
    # Independently evaluate the analytic minimizer y=(1+sqrt(5))/4
    # for a=1/4, c=1. Decimal comparison is a diagnostic only.
    from decimal import Decimal as D,localcontext
    with localcontext() as ctx:
        ctx.prec=70
        y=(D(1)+D(5).sqrt())/4
        truth=(-4*y).exp()/(64*y*(1-y))
        assert out['example']['top_floor_e15']==int(truth*10**15)
        assert D(".00397613")<truth<D(".00397614")
    for bad in [(1,1,1),(2,"9/10",1),(2,0.5,0),(2,"1/3",-1)]:
        try:
            certificate(*bad)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    return out


if __name__=="__main__":
    import sys
    if len(sys.argv)==2:
        with open(sys.argv[1],encoding="utf-8") as f:
            print(json.dumps(solve(json.load(f)),indent=2))
    else:
        print(json.dumps(verify(),indent=2))
