"""No floating decisions. Scalar Bernstein and correlated heat-trace certificates."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json

CASES={4:(8,F(".583473007"),F(".41986")),6:(6,F(".675653956"),F(".162313"))}
# lambda, alpha, d, e, b. These are feasible dual witnesses, not claimed optimal.
R={
 "4K":(".76735",".01972",".809826",".327609","1"),
 "6K":(".9188",".01446","1.588477","1.021263","1"),
 "4H":(".61904",".007535",".703264",".338806","1"),
 "6H":(".875",".010145","1.678937","1.155126","1"),
 "4halfH":(".875",".026244",".711849",".446531","1/2"),
 "4mixed":(".922",".03188",".757467",".471041","1/2"),
 "6mixed":(".875",".010145","1.411140","1.155126","1/2")
}


def bernstein(power):
    n=len(power)-1
    first=[sum(F(comb(i,k),comb(n,k))*power[k] for k in range(i+1)) for i in range(n+1)]
    todo=[(first,0)];ok=[]
    while todo:
        row,depth=todo.pop()
        if min(row)>0:ok.append(min(row));continue
        assert depth<36 and min(row[0],row[-1])>0
        left=[row[0]];right=[row[-1]]
        while len(row)>1:
            row=[(x+y)/2 for x,y in zip(row,row[1:])]
            left.append(row[0]);right.append(row[-1])
        todo.extend([(left,depth+1),(right[::-1],depth+1)])
    return dict(parts=len(ok),minimum=str(min(ok)))


def witness(s):
    l,a,d,e,b=map(F,R[s])
    assert 0<l<1 and 0<a and d>=e>0 and 0<b<=1 and d>=b*l
    def one(h,c):
        p=[4*a*h,-4*a*c,-4*a*h-l*l,4*a*c+2*l,-1]
        return bernstein([v*l**i for i,v in enumerate(p)])
    return [one(d,b),one(e,F(0))]


@lru_cache(None)
def root(x,n):
    if n==8:return x
    assert n==6
    lo,hi=0,2**50
    target=x**4*2**150
    while hi-lo>1:
        m=(lo+hi)//2
        if m**3<=target:lo=m
        else:hi=m
    assert lo**3<=target<hi**3
    return F(hi,2**50)


def trace(side):
    n,p,S=CASES[side]
    assert p>F(5,9) and 1/p-1<1
    def bad(s):return p*(1+s)**2>1+s*s
    l,r=F(0),F(1,2)
    assert bad(r)
    for j in range(56):
        q=(l+r)/2
        if bad(q):r=q
        else:l=q
    assert root(r,n)<S
    return str(S)


def mixed(side,rmax,K):
    n,p,_=CASES[side];l,a,d,e,b=map(F,R[str(side)+"mixed"])
    assert b==F(1,2) and 0<=rmax<=b
    def bad(x,r):return p*(1+2*x+r)**2>1+2*x*x+r*r
    todo=[(F(0),F(1,4),0)];good=[]
    while todo:
        lo,hi,depth=todo.pop()
        if bad(lo,0):continue
        start,end=F(0),F(1,2)
        assert bad(lo,end)
        for _ in range(42):
            u=(start+end)/2
            if bad(lo,u):end=u
            else:start=u
        t=root(hi,n);u=root(end,n)
        tau=t+rmax*max(F(0),u-t)
        gap=l-a*K-e*(2*t+u)-2*(d-e)*tau-F(1,2)
        if gap>0:good.append(gap)
        else:
            assert depth<32
            m=(lo+hi)/2
            todo.extend([(lo,m,depth+1),(m,hi,depth+1)])
    return dict(cap=str(K),alt_fraction=str(rmax),pieces=len(good),minimum=str(min(good)))


def run():
    results={"bernstein":{k:witness(k) for k in R},"boxes":{}}
    for side,k,h,half,km,kd in [(4,"5.63","49.36","15.63","4.96","4.96"),
                                (6,"11.13","108.71","108.71","16.43","18.48")]:
        S=F(trace(side))
        goal=F(".31622777") if side==4 else F(1,2)
        assert goal**2>=(F(1,10) if side==4 else F(1,4))
        def margin(name,cap,threshold,equal=False):
            l,a,d,e,b=map(F,R[name]);m=F(cap)
            gap=l-a-max(d,e+a*(m-1))*S-threshold if equal else l-a*m-d*S-threshold
            assert gap>0,(name,gap)
            return dict(cap=str(m),margin=str(gap),target_root_upper=str(threshold),ruler=name)
        r={"S":str(S),"general_delay":margin(str(side)+"K",k,goal),
           "orbit_equal":margin(str(side)+"H",h,goal,True),
           "half_or_less_equal":margin("4halfH" if side==4 else "6mixed",half,F(1,2),True),
           "quarter_or_less_delay":mixed(side,F(1,4),F(km)),
           "doublet_delay":mixed(side,F(0),F(kd)),
           "pure_original_equal":str(F(3,2)*F(half))}
        results["boxes"][str(side)]=r
    return results


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
