"""Outward rational bounds for COVER and CELLS. Never executes input text."""
import argparse
import json
from pathlib import Path
from fractions import Fraction as Q
from spectrum import require, rat, rows, prob, log_hi, outward, dot


def triangle(x,l,r):
    return max(0,min(x-l,r-x))


def compare(s,R,starts,weights=None,twosided=True):
    s,R=map(rat,(s,R))
    require(0<s<=R/2,"need 0<s<=R/2")
    a=list(map(rat,starts))
    require(len(a)==len(set(a))>0 and min(a)>0,"need distinct positive times")
    w=list(map(rat,weights)) if weights is not None else [Q(3)]*len(a)
    require(len(w)==len(a) and min(w)>=0,"one nonnegative weight per time")
    L=2*R-s
    # Both members are continuous piecewise affine, zero outside these knots.
    knots=sorted({s,R,L}|{t*i for t in a for i in (1,2,3)})
    upper=Q()
    lower=Q()
    necessary=[Q()]*len(a)
    for x in knots:
        z=triangle(x,s,L)
        b=[triangle(x,t,3*t) for t in a]
        v=sum(b)
        require(z<=dot(w,b),f"uncovered hinge at {x}")
        if v:
            upper=max(upper,z/v)
        if z:
            lower=max(lower,v/z)
        elif twosided:
            require(v==0,f"outside target support at {x}")
        if twosided:
            require(max(b)<=z and v<=2*z,"two-sided check")
        if z and sum(bool(q) for q in b)==1:
            i=next(i for i,vv in enumerate(b) if vv)
            necessary[i]=max(necessary[i],z/b[i])
    return dict(count=len(a),knots=len(knots),starts=a,weights=w,
                min_factor_J_over_sum=upper,
                min_factor_sum_over_J=lower if twosided else None,
                isolated_hinge_lower_weights=necessary)


def grid(s,R,*,dyadic=False):
    s,R=map(rat,(s,R))
    require(0<s<=R/2 and type(dyadic)==bool,"geometric inputs")
    A=(2*R-s)/3
    t=s
    ts=[]
    if dyadic:
        while t<R:
            ts.append(t)
            t*=2
        require(t==R,"R/s must be dyadic")
        m=len(ts)
        w=[3-Q(2,2**j) for j in range(m)]+[1-Q(2,2**m)]
        out=compare(s,R,ts+[R],w,False)
        require(w==out["isolated_hinge_lower_weights"],"coefficient optimality")
        return out
    while t<=A:
        ts.append(t)
        t*=2
    if ts[-1]!=A:
        ts.append(A)
    ans=compare(s,R,ts)
    if ts[-1]==t/2:
        require(ans["min_factor_sum_over_J"]<=1,"dyadic sum")
    return ans


def align(s_steps,R_steps):
    require(type(s_steps)==type(R_steps)==int and 0<s_steps<=R_steps//2,"integer lattice geometry")
    a=s_steps-((s_steps-2*R_steps)%6)
    require(a>0,"short length too small for the aligned selection")
    out=grid(a,R_steps)
    require(all(q.denominator==1 and q%2==0 for q in out["starts"]),"integer alignment")
    out.update(original_short=s_steps,adjusted_short=a)
    return out


def su2(beta,edges,diameter):
    beta,d=map(rat,(beta,diameter))
    require(type(edges)==int and edges>0 and beta>=0 and 0<=d<=2,"SU(2) inputs")
    return edges*(beta*d*min(12,4+12*d))**2/16


def chisquare(short_lower, middle_upper, *, log_cost=0):
    a=list(map(prob,short_lower))
    b=list(map(prob,middle_upper))
    B=rat(log_cost)
    require(a and len(a)==len(b) and min(a)>0 and sum(a)<=1<=sum(b) and B>=0,
            "simultaneous positive short lower, middle upper, nonnegative cost required")
    x=sum(y*y/z for z,y in zip(a,b))
    return dict(moment_upper=x,J_upper=log_hi(x)+B)


def combine(s,R,local,*,dyadic=False):
    g=grid(s,R,dyadic=dyadic)
    require(len(local)==g["count"],"need a bound at every indicated time")
    data={}
    for pair in local:
        a,u=map(rat,pair)
        require(a>0 and u>=0 and a not in data,"invalid or repeated scale")
        data[a]=u
    require(set(data)==set(g["starts"]),"wrong scales")
    byorder=[data[a] for a in g["starts"]]
    # Caution: a smaller uniform factor is valid only for a uniform combination.
    g["long_difference_upper"]=min(dot(byorder,g["weights"]),
                                    g["min_factor_J_over_sum"]*sum(byorder))
    return g


def bounds(spec):
    require(type(spec)==dict,"expect object")
    x=dict(spec)
    f={"grid":grid,"align":align,"su2":su2,"cell":chisquare,"sum":combine}[x.pop("rule")]
    return f(**x)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--exact",action="store_true")
    args=p.parse_args()
    src=json.loads(args.input.read_text())
    result=[bounds(i) for i in src] if isinstance(src,list) else bounds(src)
    print(json.dumps(result if args.exact else outward(result),default=str,indent=2))
