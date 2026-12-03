"""Exact rational lower mask for the published SU(2) pin kernel, plus Haar mean intervals."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse
import json
import sys


HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[3]))
from scalar.shear_column_field import UNIT, haar, ratio_bounds

SLOPE=F(19,1000)
OFFSET=F(1,64)


def certify(beta):
    # q0_lo=1-2/(1+H0_lo). H0=Z(2 beta).
    h0l,h0u=haar(4*beta**2)
    c0u=F(UNIT,UNIT+h0l)
    q0l=1-2*c0u
    q0u=1-2*F(UNIT,UNIT+h0u)
    leaf_upper=ratio_bounds(6*beta)[1]
    base=4*(1-leaf_upper**2)
    count=0
    maxdepth=0
    # Below 1/8 the required mask is zero. q(r) is decreasing by the upstream theorem.
    for i in range(4,128):
        r=F(i,32);right=F(i+1,32)
        b=r*beta
        rhs=c0u+SLOPE*(right**2-OFFSET)/2
        stack=[(F(0),min(F(1),r/2),0)]
        while stack:
            l,u,depth=stack.pop()
            # |b-2 beta p| and the numerator radius decrease in the search range.
            nhi=haar(b*b+4*beta*beta-4*beta*b*l)[1]
            dlo=haar((b-2*beta*u)**2)[0]
            if F(dlo,dlo+nhi)>=rhs:
                count+=1;maxdepth=max(depth,maxdepth)
            else:
                if depth>=25:raise ValueError(f"mask fails at beta={beta}, r={r}, p={l}")
                m=(l+u)/2
                stack.extend(((l,m,depth+1),(m,u,depth+1)))
    def enclose(v):
        n=v*10**12
        lo=n.numerator//n.denominator;hi=-((-n.numerator)//n.denominator)
        return [lo/1e12,hi/1e12]
    return dict(radial_intervals=124,proved_p_rectangles=count,maximum_depth=maxdepth,
                baseline_q=[enclose(q0l)[0],enclose(q0u)[1]],m0_lower=enclose(base)[0],
                uniform_extra_lower=enclose(SLOPE*(base-OFFSET))[0],slope=str(SLOPE),offset=str(OFFSET))


def table():
    # Rational Bessel derivative/partition-function bounds. The observer uses padding bins.
    lines=[]
    for j in range(14*128+4):
        a,b=ratio_bounds(F(j,128)) if j else (F(0),F(0))
        lo=a*10**10;hi=b*10**10
        lines.append(f"{lo.numerator//lo.denominator} {-((-hi.numerator)//hi.denominator)}")
    return "\n".join(lines)+"\n"


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["certify","table"])
    a=p.parse_args()
    if a.mode=="table":print(table(),end="")
    else:print(json.dumps({str(float(b)):certify(b) for b in (F("2.299188"),F("2.510363"))},indent=2))
