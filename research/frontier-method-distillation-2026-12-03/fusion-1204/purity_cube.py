#!/usr/bin/env python3
"""Exact rational seed/cube certificates. No Wilson simulation or Lean."""
from fractions import Fraction as F
from math import log
import argparse, json

def f(u):
    if not 0 <= u < 1:
        raise ValueError("purity defect outside [0,1)")
    return u*u/(2*(1-u)**2)

def certificate(seeds, physical_time=None):
    # isotropic equal starting side, or caller certifies ALL 32 edges
    if len(seeds) not in (4,32):
        raise ValueError("need 4 permutation-symmetric path bounds or all 32 cube-edge bounds")
    seeds = [F(x) for x in seeds]
    if any(not 0 < x <= 1 for x in seeds):
        raise ValueError("purity lower bounds must lie in (0,1]")
    u=max(1-x for x in seeds)
    if u > F(1,64):
        return {"pass":False,"max_defect":str(u),"required_max":"1/64","note":"not evidence of gaplessness"}
    if physical_time is not None and F(physical_time)<=0:
        raise ValueError("physical time must be positive")
    r=42*u
    out={"pass":True,"max_defect":str(u),"r":str(r),"recursion":"u_j=r^(2^j)/42","gap_formula":"-log(r)/physical_time (r=0: all positive-spectrum weight is vacuum)","scope":"conditional on common positive trace moments and simultaneous valid seeds"}
    if physical_time is not None and r>0:
        # Display only; theorem uses exact r and physical_time.
        out["gap_display_approx"]=-log(float(r))/float(F(physical_time))
    return out

def self_test():
    n=0
    for k in range(1,1001):
        u=F(k,64000)
        for i in range(4):
            a=2**i*u
            assert 1-(1-a)**2*(1-f(a))==2*a-a*a/2
            assert 1-(1-a)**2*(1-f(a))<=2*a
            n+=1
        assert f(8*u)<=42*u*u
        assert 42*u<1
        n+=1
    assert F(15,42)/(1-15*F(1,64))<1
    assert certificate(["63/64"]*4)["pass"]
    assert not certificate(["63/64"]*3+["49/50"])["pass"]
    assert certificate(["1"]*4)["r"]=="0"
    assert certificate(["63/64"]*32)["pass"]
    # finite positive spectra: own squaring
    for x in range(1,12):
        for y in range(1,12):
            w=[F(1),F(x,12),F(y,12)]
            z=sum(w); p=sum(t*t for t in w)/(z*z)
            p2=sum(t**4 for t in w)/(sum(t*t for t in w)**2)
            assert 1-p2<=f(1-p)
            n+=1
    return {"exact_checks":n+5,"failures":0,"scope":"scalar algebra only"}

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    ap.add_argument("--seeds",nargs="+")
    ap.add_argument("--physical-time",help="positive rational; display mass in reciprocal units")
    args=ap.parse_args()
    if args.self_test:
        print(json.dumps(self_test(),indent=2))
    elif args.seeds:
        print(json.dumps(certificate(args.seeds,args.physical_time),indent=2))
    else:
        ap.error("choose --self-test or --seeds")
