"""Check a joint enclosure of four unnormalized log partitions (no statistical inference).

python3 -I -B certify.py input.json
Input strings use decimal or rational syntax. Run without arguments for self-checks.
"""
from fractions import Fraction as F
from math import log
from pathlib import Path
import json
import sys

def log_lower(x,n=48):
    # x>=1. log x=2 atanh((x-1)/(x+1)), all omitted summands >=0.
    if x < 1:
        raise ValueError("require x>=1")
    t=(x-1)/(x+1)
    return 2*sum((t**(2*k+1)/(2*k+1) for k in range(n)),F())

def check(data):
    if data.get("quantity")!="logZ" or not data.get("common_action_id"):
        raise ValueError("require logZ and a common action identifier")
    if data.get("joint_enclosure") is not True:
        raise ValueError("provide simultaneous enclosures, not independent point errors")
    j,h=data["j"],data["h"]
    if type(j)!=int or type(h)!=int or j<8 or not 1<=h<=j:
        raise ValueError("require integer j>=8, 1<=h<=j")
    r=j//2
    vals={}
    for size in {r,2*r,j,j+h}:
        a,b=data["logZ"][str(size)]
        if not (type(a) in (str,int) and type(b) in (str,int)):
            raise ValueError("endpoints must be strings or integers")
        a,b=F(a),F(b)
        if a>b:
            raise ValueError("inverted logZ interval")
        vals[size]=(a,b)
    # Check monotone pressure feasibility across all supplied sizes.
    sizes=sorted(vals)
    for i,u in enumerate(sizes):
        for v in sizes[i+1:]:
            if vals[u][1]*v**4 < vals[v][0]*u**4:
                raise ValueError("violates pressure monotonicity")
    def cost(u,v):
        q4=F(v,u)**4
        lo=q4*vals[u][0]-vals[v][1]
        hi=q4*vals[u][1]-vals[v][0]
        return max(lo,F()),hi
    lo,hi=cost(j,j+h)
    M=8**4*cost(r,2*r)[1]
    B=4*M*M+8*M+8
    d=(j//h).bit_length()-1
    error=F(h,4*j)*(140*M+(2+9*d)*B)
    divisor=F(j+h,j)**4-1
    lower=max(F(),lo/divisor-error)
    secant=F(r,j-r)*cost(r,j)[1]
    upper=min(hi/divisor+error,secant)
    if upper<lower:
        raise ValueError("incompatible entropy bounds")
    # Two largest normalized weights with second >=1/2 have entropy
    # >= log(3/2) + (1/3)*log(2). The comparison is conservative.
    H=log_lower(F(3,2))+log_lower(F(2))/3
    ok=upper<H
    return dict(action=data["common_action_id"],j=j,h=h,entropy_lo=str(lower),
                entropy_hi=str(upper),secant_hi=str(secant),EN3_error=str(error),
                exclude_second_root_at_half=ok,
                gap_lower_if_input_valid=str(log_lower(F(2))/j) if ok else None,
                units="lattice; conditional on supplied intervals and positive Wilson transfer")

def selfcheck():
    a=dict(j=16,h=1,quantity="logZ",common_action_id="synthetic",
           joint_enclosure=True,logZ={str(k):["0","0"] for k in (8,16,17)})
    answer=check(a)
    assert answer["exclude_second_root_at_half"]
    # Equal two-state vacuum factor: log 2 rounds outwards.
    b={**a,"logZ":{str(k):["0.69314718","0.69314719"] for k in (8,16,17)}}
    assert not check(b)["exclude_second_root_at_half"]
    # Add a huge extensive term, it cancels in exact arithmetic.
    for src in (a,b):
        c={**src,"logZ":{k:[str(F(x)-10**12*int(k)**4) for x in v]
                         for k,v in src["logZ"].items()}}
        assert check(src)==check(c)
    for bad in ({**a,"joint_enclosure":False},{**a,"j":4},
                {**a,"logZ":{**a["logZ"],"16":["2","3"]}},
                {**a,"logZ":{**a["logZ"],"17":["1","0"]}}):
        try:
            check(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    assert abs(float(log_lower(F(2)))-log(2))<1e-14
    print("interval checker: 2 spectral controls, 2 extensive translations, 4 rejections")

if __name__=="__main__":
    if len(sys.argv)==1:
        selfcheck()
    else:
        print(json.dumps(check(json.loads(Path(sys.argv[1]).read_text())),indent=2))
