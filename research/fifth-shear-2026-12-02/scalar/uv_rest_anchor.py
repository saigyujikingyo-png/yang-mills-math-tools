"""Rational short-distance anchor and finite-time variance objectives."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import comb
import json


def difference_row(n, b, start):
    if type(n) is not int or n < 1 or b <= 0:
        raise ValueError("positive difference order and width required")
    return {start+(i+1)*b: (-1)**i*comb(2*n,i) for i in range(2*n+1)}


def anchor_ratio(d, n, alpha):
    alpha = F(alpha)
    if type(d) is not int or d < 1:
        raise ValueError("positive integer scaling exponent required")
    def contraction(z):
        return sum(c/k**d for k,c in difference_row(n,alpha,z).items())
    return contraction(1)/contraction(2)


def starting_variance(d,n,alpha):
    kernel=difference_row(n,F(alpha),1)
    def moment(j):
        return sum(c/k**(d+j) for k,c in kernel.items())
    return d*(d+1)*moment(2)/moment(0)-(d*moment(1)/moment(0))**2


def interval(n,b,u,v,delta,p,g,z1,z2):
    b,u,v,delta,p,g,z1,z2 = map(F,(b,u,v,delta,p,g,z1,z2))
    if not 0 < delta < u < v or min(p,g,z1,z2,b) <= 0:
        raise ValueError("require 0 < delta < u < v and positive width, rate, budget root and scales")
    mid = (u+v)/2
    rows = []
    for near,far,z in ((u,v,z1),(v,u,z2)):
        scale = 1/(z*delta**2)
        terms = [(near-delta,scale*p),(near,-2*scale),(near+delta,scale/p),
                 (far,z),(mid,-2*g*far/mid**2)]
        weights = defaultdict(F)
        for start,w in terms:
            for t,c in difference_row(n,b,start).items():
                weights[t] += w*c
        rows.append({t:w for t,w in sorted(weights.items()) if w})
    return rows


def checks():
    a = F(1,32)
    point = anchor_ratio(8,1,a)*((1+a)/(2+a))**8
    rest = anchor_ratio(5,1,a)
    assert F(33727,10000) < point < F(33728,10000)
    assert F(10417,100) < rest < F(104171,1000)
    u,v,delta,b,p,g,z1,z2 = map(F,(2,6,1,1,"2/3",3,"5/4","7/3"))
    mean = (u+v)/2
    samples = 0
    for n in (1,2,4):
        for row,start,end,z in zip(interval(n,b,u,v,delta,p,g,z1,z2),(u,v),(v,u),(z1,z2)):
            assert sum(row.values()) == 0
            for x in (F(1,7),F(3,5),F(4,5)):
                C = lambda t: x**(int(t+b))*(1-x**int(b))**(2*n)
                actual = sum(w*x**int(t) for t,w in row.items())
                H = (p/x+x/p-2)*C(start)/delta**2
                assert H >= 0 and actual == z*C(end)+H/z-2*g*end*C(mean)/mean**2
                samples += 1
    rest_var=starting_variance(5,1,a)
    assert F(6222189,1000000)<rest_var<F(622219,100000)
    return {"point_adjusted_reference_b_over_t_1_32":float(point),
            "fixed_buffer_shear_starting_variance_b_over_t_1_32":float(rest_var),
            "rest_reference_b_over_t_1_32":float(rest),"exact_interval_checks":samples}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--anchor",nargs=2,metavar=("DIMENSION","B_OVER_T"))
    mode.add_argument("--interval",nargs=8,metavar=("B","U","V","DELTA","P","SQRT_GAMMA","Z1","Z2"))
    parser.add_argument("--order",type=int,default=1)
    args = parser.parse_args()
    if args.anchor:
        d,a = args.anchor
        r = anchor_ratio(int(d),args.order,a)
        print(json.dumps({"exact":str(r),"approximation":float(r)}))
    elif args.interval:
        rows = interval(args.order,*args.interval)
        print(json.dumps({"require":"nonpositive","raw_W_by_physical_time":
              [{str(k):str(v) for k,v in row.items()} for row in rows]},indent=2))
    else:
        print(json.dumps(checks(),indent=2))
