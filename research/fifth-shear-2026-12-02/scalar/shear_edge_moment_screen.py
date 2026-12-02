"""Screen a return bound with one physical source, including an exact high-degree control."""
import argparse
from fractions import Fraction as F
import json
from math import ceil, floor, prod
from pathlib import Path

import numpy as np

from .ir_fifth_chains import ARCHIVE, interval
from .midpoint_purity_joint import OBS
from .shear_two_window_inertia import check_orders


Q = F(4,5)
EXTRA = F(8003,10000)
LOW = tuple(F(8+i,1024) for i in range(49))
BOX = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-02/wilson-return-review/return-box.json"


def bare_pair():
    n = len(LOW)
    ordinary = F(1,50*n)
    lagrange = [prod((EXTRA-z)/(x-z) for z in LOW if z!=x) for x in LOW]
    extra_weight = ordinary/(100*max(map(abs,lagrange)))
    fast = [ordinary]*n+[F(0)]
    slow = [ordinary-extra_weight*l for l in lagrange]+[extra_weight]
    assert min(slow)>0
    points = (*LOW,EXTRA)
    for k in range(n):
        assert sum((b-a)*x**k for a,b,x in zip(fast,slow,points))==0
    return points,fast,slow


def vacuum_weights(points,g):
    a = [w*(1-x)**2 for x,w in zip(points,g)]
    return [w/sum(a) for w in a]


def full_circles(points,fast,slow):
    def partition(n):
        return 1+2*sum(x**n for x in (*points,F(1,5)))
    def common_excited_pairs(n,k):
        # The extra doublet is invisible from the vacuum. The two cross terms and
        # the within-doublet term enter both thermal sources with identical positive strengths.
        total = F(23658,10**8)*EXTRA**(n-2)
        for x,h in ((LOW[0],F(2398073,10**8)),(F(1,5),F(394769,10**8))):
            total += h*(EXTRA**(n-1-k)*x**(k-1)+x**(n-1-k)*EXTRA**(k-1))
        return total
    def circle(n,g):
        z = partition(n)
        return {k:(sum(w*(x**(k-1)+x**(n-1-k)) for x,w in zip(points,g))
                   +common_excited_pairs(n,k))/z for k in range(1,n)}
    def inside(value,chains,comparisons):
        lo,hi=interval(chains,comparisons)["interval"]
        assert F(ceil(lo*10**12),10**12) < value < F(floor(hi*10**12),10**12)
    checked = 0
    predictions = {}
    for n in (12,24,48):
        pairs = circle(n,fast)
        assert pairs==circle(n,slow)
        checked += len(pairs)
        if n==12:
            h6 = pairs[6]-F(184528125,111889600832)*pairs[1]
            assert h6 < -F("0.00000991") and pairs[6]<F("0.00002492063")
            with np.load(OBS,allow_pickle=False) as archive:
                series=archive["midpoint"].mean(axis=1)
                for k in range(1,7):
                    inside(pairs[k],series[:,0 if k==1 else 5+k],6)
            coefficients=(3,-30,83,-88,32)
            objective=sum(a*pairs[k] for k,a in enumerate(coefficients,2))/12
            with np.load(ARCHIVE,allow_pickle=False) as archive:
                series=archive["target"].mean(axis=1)
                inside(objective,series[:,7:12]@np.asarray(coefficients)/12,1)
        else:
            predictions[n] = [pairs[v+1]-2*pairs[v+2]+pairs[v+3] for v in (0,1,2,3,5,9)]
    with np.load(ARCHIVE,allow_pickle=False) as ar:
        for n,values in predictions.items():
            series = ar[f"circle{n}"].mean(axis=1)
            for i,value in enumerate(values):
                chains = series[:,6]-2*series[:,7]+series[:,8] if i==0 else series[:,16+i]
                inside(value,chains,10)
    u8,u24 = (partition(2*n)/partition(n)**2 for n in (8,24))
    assert F("0.59146")<u8<F("0.73570") and F(".95")<u24<1
    return {"equal_thermal_pairs":checked, "inside_measured_intervals":19,
            "u8":float(u8),"u24":float(u24),"H6":float(h6),"target_L":float(objective)}


def first_failure(points,weights):
    # Orthogonal polynomials on the 49 uniformly weighted low nodes, centered and rescaled.
    n = len(points)-1
    coords = [(x-F(1,32))*1024 for x in points]
    previous = [F(0)]*len(points)
    current = [F(1)]*len(points)
    kernel = [F(0)]*len(points)
    norm = F(1)
    orthogonal = []
    cost = n*(Q-max(LOW))*min(weights[:-1])
    for degree in range(n):
        assert sum(p*p for p in current[:-1])==n*norm
        assert all(sum(p*r for p,r in zip(current[:-1],row))==0 for row in orthogonal)
        orthogonal.append(current[:-1])
        kernel = [v+p*current[-1]/norm for v,p in zip(kernel,current)]
        ceiling = weights[-1]*(EXTRA-Q)*kernel[-1]/cost
        if degree==27:
            assert ceiling<F("0.093")
        if ceiling>=1:
            mean = sum(w*p for w,p in zip(weights,kernel))
            squares = [(p-mean)**2 for p in kernel]
            rayleigh = sum(w*x*v for w,x,v in zip(weights,points,squares))/sum(
                w*v for w,v in zip(weights,squares))
            assert degree==28 and rayleigh>Q
            return {"first_excluded_degree":degree,"degree_27_cost_ratio_upper":"93/1000",
                    "degree_28_rayleigh":float(rayleigh)}
        def coefficient(j):
            return F(j*j*(n*n-j*j),4*(4*j*j-1))
        previous,current = current,[x*p-coefficient(degree)*b for x,p,b in zip(coords,current,previous)]
        norm *= coefficient(degree+1)
    raise ArithmeticError("the proposed bound was never excluded")


def cap(q,moment):
    # Root of y^2 (y-q) = c3, rounded outwards on a decimal grid.
    grid = 10**9
    low,high = floor(q*grid),grid
    while high-low>1:
        mid = (low+high)//2
        y = F(mid,grid)
        if y*y*(y-q)<=moment:
            low=mid
        else:
            high=mid
    return str(F(high,grid))


def screen(candidate, moment_upper, edge_lower, edge_upper):
    if not (0 <= candidate < 1 and 0 <= moment_upper <= 1 and 0 <= edge_lower <= edge_upper <= 1):
        raise ValueError("q must be in [0,1), c3 upper in [0,1], and 0 <= edge lower <= edge upper <= 1")
    necessary = F(cap(candidate,moment_upper))
    if edge_lower**2*(edge_lower-candidate)>moment_upper:
        status = "excluded_by_edge_and_c3"
    elif edge_upper<=candidate:
        status = "sufficient_from_supplied_edge_upper"
    else:
        status = "unresolved"
    return {"candidate":str(candidate),"necessary_edge_upper_rounded_out":str(necessary),
            "edge_interval":list(map(str,(edge_lower,edge_upper))),"status_for_supplied_bounds":status}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q",type=F,nargs="+",help="screen one or more rational candidate rates")
    parser.add_argument("--c3-upper",type=F,help="upper bound on the matched source's normalized third moment")
    parser.add_argument("--edge-lower",type=F,default=F(0))
    parser.add_argument("--edge-upper",type=F,default=F(1))
    args=parser.parse_args()
    if args.q or args.c3_upper is not None or args.edge_lower!=0 or args.edge_upper!=1:
        if not args.q or args.c3_upper is None:
            parser.error("supply both --q and --c3-upper for a new box")
        try:
            rows=[screen(q,args.c3_upper,args.edge_lower,args.edge_upper) for q in args.q]
        except ValueError as err:
            parser.error(str(err))
        print(json.dumps(rows,indent=2))
        return
    raw=json.loads(BOX.read_text())
    intervals=[tuple(map(F,x["exact"])) for x in raw["moments"]]
    points,fast,slow=bare_pair()
    a,b=(vacuum_weights(points,row) for row in (fast,slow))
    moments = [sum(w*x**k for w,x in zip(a,points)) for k in range(47)]
    assert all(sum(w*x**k for w,x in zip(b,points))==m for k,m in enumerate(moments))
    assert all(lo < x < hi for (lo,hi),x in zip(intervals,moments[1:]))
    assert check_orders(moments[:8],Q)["positive_counts"]==[1]*4
    caps={str(q):cap(q,intervals[2][1]) for q in (F(3,4),Q,F(81,100))}
    decisions=[screen(q,intervals[2][1],F(0),F(raw["rho"])) for q in (F(3,4),Q,F(81,100))]
    assert [r["status_for_supplied_bounds"] for r in decisions]==["unresolved","unresolved","sufficient_from_supplied_edge_upper"]
    assert screen(Q,intervals[2][1],F(".802"),F(1))["status_for_supplied_bounds"]=="excluded_by_edge_and_c3"
    result={"same_vacuum_moments_through":46,"fast_spectral_ceiling":str(max(LOW)),
            "slow_high_weight_approx":float(b[-1]),"working_support_ceiling":raw["rho"],
            "necessary_edge_caps_from_c3":caps,"circle":full_circles(points,fast,slow),
            "within_box_candidates":decisions,
            "one_copy":first_failure(points,b)}
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
