"""Finite hard-edge constants. Uses only rational arithmetic with outward enclosure.
The sole inverse is for the known time grid in a reference power density.
"""
import argparse
import json
from functools import lru_cache
from math import isqrt, factorial
from fractions import Fraction as Q
from pathlib import Path
from spectrum import rat,require,outward
from muntz import inv

a=Q(19,4)

def fpow(y,bits,p=19):
    require(y>=0,"power")
    v=Q(y)**p
    b=2**bits
    x=isqrt(isqrt((v.numerator<<(4*bits))//v.denominator))
    lo=Q(x,b)
    return lo,lo if lo**4==v else lo+Q(1,b)

def term(t,p,n,scale):
    # Integral of the Taylor polynomial of exp(-tx) against p x^(p-1), x in [0,1].
    lo=hi=0
    r=Q(1)
    for k in range(n+1):
        y=r*p*scale/(k+p)
        lo+=y.__floor__()
        hi+=y.__ceil__()
        r*=Q(-t,k+1)
    require(n%2==0,"even order")
    lo+=(r*p*scale/(n+1+p)).__floor__()
    require(lo>0 and lo<=hi,"more terms required")
    return Q(lo,scale),Q(hi,scale)

@lru_cache(None)
def gamma():
    # t<=81.  Remaining integral of t^(-1/4) exp(-t) <= exp(-81)/3.
    scale=2**224
    l,h=term(81,Q(3,4),446,scale)
    e_upper=1/sum(Q(81**k,factorial(k)) for k in range(230))
    mult=Q(3*7*11*15*19,4**5)
    lo=36*l*mult
    hi=(36*h+e_upper/3)*mult
    require(78<lo<hi<79 and hi-lo<Q(1,10**33),"Gamma enclosure")
    return lo,hi

def slope():
    D=lambda x:32*x**4+144*x**3+72*x*x-540*x-405
    X=lambda x:(1+x)*(45+90*x+20*x*x)
    Y=lambda x:x*(45+30*x+4*x*x)
    l,r=Q(1),Q(2)
    for _ in range(132):
        m=(l+r)/2
        if D(m)<0:l=m
        else:r=m
    lo,hi=X(l)/Y(r),X(r)/Y(l)
    require(Q(37763141908208,10**13)<lo<=hi<Q(37763141908210,10**13),"slope")
    return dict(root=[l,r],slope=[lo,hi])

def midinverse(t,bits):
    n=len(t)
    cols=[[(fpow(1/(x+y),bits,19)[0]) for y in t] for x in t]
    M=inv(cols)
    norm=max(sum(abs(v) for v in col) for col in M)
    # SPD midpoint. Real SPD matrix differs by at most n 2^-bits in operator norm.
    d=norm*n/2**bits
    require(d<1,"precision insufficient")
    v=[sum(r) for r in M]
    e=sum(v)
    require(e>0,"positive evaluation")
    # Loewner relative enclosure using the inverse at the lower rounded entries.
    return e/(1+d),e/(1-d),d,[x/e for x in v]

def finite(times,b,l=None,direction_upper=None,bits=464,**kw):
    require(not set(kw)-{'steps','power'},"unknown input keys")
    t=list(map(rat,times))
    require(1<=len(t)<=24 and len(t)==len(set(t)) and 0<min(t)<=max(t)<=100,"nodes")
    l=min(t) if l is None else rat(l)
    b=rat(b)
    require(0<l<=min(t) and b>0 and 2*l*b<=8 and type(bits)==int and 120<=bits<=1800,"domain")
    A=2*sum(t)
    h,g=gamma()
    bl,bu=fpow(b,bits)
    al,au=fpow(A,bits)
    xl,xu=fpow(A*b,bits)
    il,iu=term(2*l*b,a,106,2**192)
    kl,ku,err,v=midinverse(t,bits)
    ku=min(ku,au)
    require(0<kl<=ku and bl>0 and al>0,"precision/upper bound")
    eta=ku*bu/h
    require(eta<=1,"not certified on this window, use the integer layer envelope")
    lo=kl*bl*il/g
    hi=ku*bu*iu/h
    require(lo>0 and hi>=lo,"enclosure")
    z=dict(n=len(t),l=l,b=b,exponent=a,Ab=A*b,eligible_upper=eta,
        hard_multiplier=[lo,hi],grid_free_upper=xu/h if xu<=h else None,
        gram_relative_error=err,asymptotic_ratio=[kl*h/au,ku*g/al])
    if direction_upper is not None:
        d=rat(direction_upper)
        require(d>=0,"square upper")
        z['weight_upper']=min(1,hi*d)
    return z

def audit():
    h,g=gamma()
    tab=[]
    for n in (1,2,3,4,6,8,12,16,20,24):
        t=[1+Q(i,n) for i in range(1,n+1)]
        b=1/(2*sum(t))
        v=finite(t,b,l=1)
        tab.append(v)
        require(0<v['hard_multiplier'][0]<=v['hard_multiplier'][1]<=v['grid_free_upper'],"grid")
        if n==1: require(v['asymptotic_ratio'][0]<=g and h<=v['asymptotic_ratio'][1],"unit")
    ex=finite([1,'3/2',2],'1/12',l=1,direction_upper='1/200')
    require(h*h>6206 and g*g<6207 and 6**19<h**8,"asymptotic range")
    must_fail=0
    for args in [([1,1],1),([1],2),([1],-1),([1,"1.00000000000000000000000000000000000000000000000000000001"],"1/16")]:
        try: finite(*args,bits=160)
        except ValueError:must_fail+=1
    require(must_fail==4,"negative controls")
    return dict(slope=slope(),gamma_a_plus_one=[h,g],square=[h*h,g*g],
                grid_example=ex,massless_reference=tab,failed_controls=must_fail,
                scope="Power density, no observed Wilson Gram was inverted.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=Path,help="same input as layer-example.json, fixed exponent 19/4")
    p.add_argument("--emit",action="store_true",help="also report a rational unit-sum reference vector")
    args=p.parse_args()
    if args.layer:
        data=json.loads(args.layer.read_text())
        z=outward(finite(**data))
        if args.emit:z['rational_reference']=[str(x) for x in midinverse(list(map(rat,data['times'])),data.get('bits',464))[3]]
    else:
        require(not args.emit,"--emit requires --layer")
        z=outward(audit())
    print(json.dumps(z,indent=2,sort_keys=True))
