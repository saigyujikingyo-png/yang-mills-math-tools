"""Exact sequential score reader. All observations must come from genuine roots.

Each batch of inner tickets starts from the same saved root with fresh independent
randomness. K counts mismatches between the first vote and the first return.
Truncation is allowed. The provided fixture has no statistical interpretation.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import json
from pathlib import Path
import sys

BASE=Path(__file__).resolve().parent
UNIT=10**15


def rational(x):
    if type(x) not in (int,str):
        raise ValueError("use an integer or a rational string")
    return F(x)


def atan(x,n=25):
    assert 0<x<1 and n%2==1
    high=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
    return high-x**(2*n+1)/(2*n+1),high


def constants():
    a,b=atan(F(1,5))
    c,d=atan(F(1,239))
    pi=(16*a-4*d,16*b-4*c)
    s=sum(F(2,(2*k+1)*3**(2*k+1)) for k in range(30))
    log2=(s,s+F(2,61*3**61)*F(9,8))
    assert F("3.14159")<pi[0]<pi[1]<F("3.14160")
    assert F(".69314")<log2[0]<log2[1]<F(".69315")
    return pi,log2


PI,LN2=constants()


def floor(x):
    return F(x*UNIT//1,UNIT)


def ceil(x):
    return -floor(-x)


def up_sqrt(q):
    if q<0:
        raise ValueError("negative squared effect")
    a=isqrt((q.numerator*UNIT*UNIT)//q.denominator)
    return F(a,UNIT) if F(a,UNIT)**2==q else F(a+1,UNIT)


@lru_cache(None)
def scores(k):
    if type(k)!=int or k<0:
        raise ValueError("invalid wait length")
    harmonic=radical=F(0)
    c=F(1)
    for i in range(1,k+1):
        harmonic+=F(1,i)
        radical+=c
        c*=F(2*i,2*i+1)
    return floor(harmonic),floor(4*radical/PI[1])


def read(row):
    w=row["votes"]
    if any(type(u)!=int or u not in (0,1) for u in w) or len(w)<2:
        raise ValueError("expected two or more binary votes")
    if any(x==w[0] for x in w[1:-1]):
        raise ValueError("sequence went past the first return")
    if w[-1]==w[0]:
        return len(w)-2,False
    if row.get("truncated") is not True:
        raise ValueError("an incomplete run needs an explicit truncation flag")
    return len(w)-1,True


def test(data):
    a=rational(data["affinity_null_upper"])
    d=rational(data["kl_upper"])
    alpha=rational(data["error"])
    stake=rational(data["fixed_stake"])
    if not 0<a<1 or d<0 or not 0<alpha<1 or not 0<stake<1 or not data["roots"]:
        raise ValueError("invalid design")
    bound=[ceil(a*LN2[1]+d),ceil(a+up_sqrt(d/LN2[0]))]
    capital=[F(1),F(1)]
    first=None
    peak=F(1)
    draws=truncated=0
    for i,row in enumerate(data["roots"],1):
        k,t=read(row)
        y=scores(k)
        truncated+=int(t)
        draws+=len(row["votes"])
        for j in (0,1):
            capital[j]=floor(capital[j]*(1-stake+stake*y[j]/bound[j]))
        wealth=sum(capital)/2
        peak=max(peak,wealth)
        if wealth*alpha>=1 and first is None:
            first=i
    return dict(roots=i,draws=draws,truncated=truncated,unit=UNIT,
                means_upper_grid=[int(z*UNIT) for z in bound],
                capital_lower_grid=[int(z*UNIT) for z in capital],
                max_average_lower_grid=int(peak*UNIT),
                first_crossing_if_sampling_contract_holds=first)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    src=Path(sys.argv[1]) if len(sys.argv)>1 else BASE/"votes-input.json"
    print(json.dumps(test(json.loads(src.read_text())),indent=2))
