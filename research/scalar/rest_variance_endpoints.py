"""Independent endpoint centers for a single-copy static Wilson variance certificate."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import json

if __package__:
    from .uv_rest_anchor import difference_row
else:
    from uv_rest_anchor import difference_row


def endpoint_row(u,v,x,delta,gamma,p,alpha,beta):
    """Build one linear row in positive C readings, required to be nonpositive."""
    u,v,x,delta,gamma,p,alpha,beta = map(F,(u,v,x,delta,gamma,p,alpha,beta))
    if x not in (u,v) or not 0 < u < v or not 0 < delta < x or min(gamma,p,alpha,beta)<=0:
        raise ValueError("positive interval, endpoint, width, budget and rulers required")
    y,w = u+v-x,(u+v)/2
    K = gamma*y*y/w**4
    hscale = 1/(K*alpha**2*beta*delta**2)
    terms = defaultdict(F)
    for at,val in ((y,2*alpha),(x,beta-2*hscale),(x-delta,hscale*p),
                   (x+delta,hscale/p),(w,-4)):
        terms[at] += val
    return {t:c for t,c in sorted(terms.items()) if c}


def fit(u,v,x,delta,gamma,table):
    """Use joint rational lower/upper bounds. No square roots or rounding are needed."""
    u,v,x,delta,gamma = map(F,(u,v,x,delta,gamma))
    if x not in (u,v) or not 0 < u < v or not 0 < delta < x or gamma <= 0:
        raise ValueError("invalid interval or budget")
    y,w = u+v-x,(u+v)/2
    low,upper=table[x]
    center=table[w][0]
    far=table[y][1]
    minus,plus = table[x-delta][1],table[x+delta][1]
    if min(upper,center,far,minus,plus)<=0 or low<0:
        raise ValueError("positive upper bounds and a positive midpoint lower bound required")
    if minus*plus < low*low:
        raise ValueError("endpoint readings violate log convexity")
    K=gamma*y*y/w**4
    allowance=K*center**4/(far**2*upper)
    T=2*low+delta**2*allowance
    p=T/(2*minus)
    alpha,beta=center/far,center/upper
    row=endpoint_row(u,v,x,delta,gamma,p,alpha,beta)
    joint_upper=sum(c*table[t][int(c>0)] for t,c in row.items())
    return {"p":p,"alpha":alpha,"beta":beta,"product_test_passed":T*T>=4*minus*plus,
            "row_upper":joint_upper,"certified_from_table":joint_upper<=0,"row":row}


def expand_raw(row,n,b):
    result=defaultdict(F)
    for t,c in row.items():
        for at,weight in difference_row(n,b,t).items():
            result[at]+=c*weight
    return {k:v for k,v in sorted(result.items()) if v}


def checks():
    # A three-line positive measure, all propagation values exact. Freeze the
    # first difference and its buffer in both endpoints and the middle.
    xs,weights=(F(1,2),F(2,3),F(4,5)),(1,10,3)
    def W(t):
        return sum(a*q**int(t) for a,q in zip(weights,xs))
    def C(t):
        return W(t+1)-2*W(t+2)+W(t+3)
    u,v=F(4),F(8)
    table={F(i):(C(i),C(i)) for i in range(2,11)}
    cases=0
    for gamma in (F(1,1000), F(1), F(3,2), F(5), F(17,3)):
        for x,delta in ((u,F(1)),(v,F(2))):
            result=fit(u,v,x,delta,gamma,table)
            assert result["product_test_passed"] == result["certified_from_table"]
            row=result["row"]
            assert sum(c*W(k) for k,c in expand_raw(row,1,F(1)).items())==result["row_upper"]
            cases+=1
    widened={k:(a*F(9999,10000),b*F(10001,10000)) for k,(a,b) in table.items()}
    both=[fit(u,v,x,delta,5,widened) for x,delta in ((u,1),(v,2))]
    assert all(r["certified_from_table"] for r in both) and both[0]["p"]!=both[1]["p"]
    assert not fit(u,v,u,1,F(1,1000),table)["certified_from_table"]
    return {"exact_fixed_source_rows":cases,"widened_bounds_two_centers_pass":True,
            "two_centers":list(map(lambda r:str(r["p"]),both))}


def printable(value):
    if isinstance(value,dict):
        return {str(k):printable(v) for k,v in value.items()}
    return str(value) if isinstance(value,F) else value


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--interval",nargs=5,metavar=("U","V","DELTA_U","DELTA_V","GAMMA"))
    parser.add_argument("--readings",type=argparse.FileType("r"),
                        help='JSON of physical time to [lower,upper], with rational strings')
    parser.add_argument("--order",type=int,default=1)
    parser.add_argument("--buffer",type=F,default=F(1))
    args=parser.parse_args()
    if args.interval:
        if not args.readings:
            parser.error("supply --readings with the interval")
        u,v,d1,d2,g=map(F,args.interval)
        data=json.load(args.readings,parse_float=F)
        table={F(k):tuple(map(F,bounds)) for k,bounds in data.items()}
        if any(len(b)!=2 or not 0<=b[0]<=b[1] for b in table.values()):
            parser.error("each positive reading needs nonnegative ordered bounds")
        rows=[fit(u,v,x,d,g,table) for x,d in ((u,d1),(v,d2))]
        for result in rows:
            result["raw_W_coefficients"]=expand_raw(result["row"],args.order,args.buffer)
        print(json.dumps(printable({"require":"nonpositive","endpoints":rows}),indent=2))
    else:
        print(json.dumps(checks(),indent=2))
