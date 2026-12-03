"""Rescale a whole-column variance on its original smoothed state and norm."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys


STAGE = Path(__file__).resolve().parents[1] / "math_tools/handoffs/2026-12-03/common-k2"


@lru_cache(maxsize=32)
def series(beta, exponential=False):
    """Positive series with a geometric majorant after its terms begin to decrease."""
    if beta < 0:
        raise ValueError("nonnegative electric coupling required")
    term = total = Q(1)
    j = 0
    while True:
        j += 1
        ratio = 2*beta/j if exponential else beta*beta/(j*(j+1))
        if ratio < 1 and term*ratio/(1-ratio) < Q(1,10**34):
            return total, total + term*ratio/(1-ratio)
        term *= ratio
        total += term


@lru_cache(maxsize=64)
def characteristics(beta,d):
    if d < 1:
        raise ValueError("physical half-leg count d must be positive")
    zlo,zhi = series(beta)
    qlo,qhi = ((x-1)/(x+1) for x in (zlo,zhi))
    glow,ghigh = 4*d/(1+zhi),4*d/(1+zlo)
    cap = 2*Q(d,d+1)**(d+1)
    if qlo >= Q(d,d+1):
        cap = min(cap,ghigh*qhi**d)
    return qlo,qhi,glow,ghigh,cap


def endpoints(beta,d,kappa,w,b,*,f_upper=None,m=None):
    """w encloses ||z||². b encloses B_wall, or the actual two-ended B_m."""
    if not (0 <= kappa <= 1 and 0 <= w[0] <= w[1] and 0 <= b[0] <= b[1]):
        raise ValueError("ordered nonnegative bounds and a relative target in [0,1] required")
    qlo,qhi,gl,gu,cap = characteristics(beta,d)
    lo,hi = b
    keep = Q(1)
    if m is not None:
        if m < 1:
            raise ValueError("finite tube half-length must be positive")
        umax = qhi**(m//2)
        if m%2:
            _, exp_upper = series(beta,exponential=True)
            umax *= (exp_upper-1)/(exp_upper+1)
        keep = (1-umax**2)**2
        hi /= keep
    # B_wall <= ||P^d z||² <= W. The cap also constrains both ends jointly.
    if f_upper is not None:
        if f_upper < 0:
            raise ValueError("negative smoothed norm upper bound")
        hi = min(hi,f_upper)
    hi = min(hi,w[1])
    if lo > hi or gl*lo > cap*w[1]:
        raise ValueError("inconsistent variance, source norm and spectral bounds")
    low = gl*lo-kappa*w[1]
    cross = min(w[1],max(w[0],gu*hi/cap))
    high = min(gu*hi,cap*cross)-kappa*cross
    # With F=||P^d z||² and s=(F/W)^(1/d), the second two-step bound is
    # 2d(1-s)F. On s>=q, 2d(1-s)-k/s^d decreases when k<=2q^(d+1).
    if f_upper is not None and qlo > 0 and kappa <= 2*qlo**(d+1):
        slope = gu-kappa/qhi**d
        high = min(high,max(Q(0),slope)*f_upper)
    if high < low:
        raise ValueError("inconsistent common-event endpoints")
    return {"signed_lower":low,"signed_upper":high,
            "scaled_relative_universal_upper":cap,"tube_retention_lower":keep,
            "weight_lower":gl,"weight_upper":gu}


def extract(directory):
    """Replay the published donor code and check the actual two boxes and baseline."""
    disk = json.loads((directory/"wall-results.json").read_text())
    replay = subprocess.check_output([sys.executable,"-B",str(directory/"wall.py")])
    assert json.loads(replay) == disk
    reference = json.loads((directory/"reference.json").read_text())
    names = ("wall.npz","wall-design.json","wall.py","wall-results.json","reference.json")
    hashes = {name:sha256((directory/name).read_bytes()).hexdigest() for name in names}
    assert disk["wall_sha256"] == hashes["wall.npz"]
    out = {}
    for side in ("4","6"):
        b,r = disk["boxes"][side],reference["boxes"][side]
        assert b["chains"]==48 and r["u"][0]==0
        wall_lower=b["waves"]["Pz2"]["column_lower"]
        # Conditioning additionally on the wall can only reduce the two-slice
        # prediction error. Both source brackets are for f=P z_2 itself.
        out[side] = {"w":list(map(str,r["z2_norm_sq"])),"u":list(map(str,r["u"])),
                     "wall_lower":str(wall_lower),"tube_m":4,
                     "tube4_lower":str(b["factors"]["double"]*wall_lower),
                     "tube4_upper":str(b["physical_endpoint_scaled_upper"]/4),
                     "f_upper":str(b["physical_endpoint_true_norm_upper"]),
                     "rows":b["distinct_rows"],"inherited_risks":r["old_box_risks"]}
    return {"hashes":hashes,"reference_commit":reference["commit"],
            "old_archives":reference["input_sha256"],"beta":"2.299188","d":1,
            "kappa":"1/4","boxes":out}


def display(values):
    """Outward decimals for endpoints; exact arithmetic internally."""
    unit = 10**15
    out = {}
    for name,value in values.items():
        upper = name.endswith("upper")
        n = -((-value*unit).__floor__()) if upper else (value*unit).__floor__()
        out[name] = ("-" if n<0 else "")+str(abs(n)//unit)+"."+str(abs(n)%unit).zfill(15)
    return out


def report(data):
    beta,d,kappa=Q(data["beta"]),data["d"],Q(data["kappa"])
    result={}
    for side,b in data["boxes"].items():
        w=tuple(map(Q,b["w"]))
        # Round the inherited binary-float endpoints out before exact reweighting.
        below=lambda x:Q.from_float(math.nextafter(float(x),-math.inf))
        above=lambda x:Q.from_float(math.nextafter(float(x),math.inf))
        w=(max(Q(0),below(w[0])),above(w[1]))
        f=above(b["f_upper"])
        result[side]=display(endpoints(beta,d,kappa,w,(max(Q(0),below(b["wall_lower"])),f),f_upper=f))
        tube=(max(Q(0),below(b["tube4_lower"])),above(b["tube4_upper"]))
        result[side]["from_finite_tube"]=display(endpoints(
            beta,d,kappa,w,tube,m=b["tube_m"],f_upper=f))
    return {"beta":str(beta),"d":d,"kappa":str(kappa),"boxes":result,
            "coefficient_lower_1_over_Z_plus_1":{
                b:display({"coefficient_lower":characteristics(Q(b),1)[2]/4})["coefficient_lower"]
                for b in ("2.299188","2.510363")},
            "d1_universal_relative_upper":{
                b:display({"cap_upper":characteristics(Q(b),1)[4]})["cap_upper"]
                for b in ("2.299188","2.510363")}}


def controls():
    n=0
    for beta in (Q(0),Q(1),Q("2.299188"),Q("2.510363")):
        for d in (1,2,4):
            q,_,gl,_,_=characteristics(beta,d)
            for j in range(1,8):
                x,y=Q(j,8),Q(8-j,8)
                W=Q(3,4)
                F=W*(x**d+2*y**d)/3
                diss=W*(x**d*(1-x)+2*y**d*(1-y))/3
                B=min(F,diss/(1-q))/2
                for k in (Q(1,4),Q(1,16),Q(4,5)):
                    fixed=endpoints(beta,d,k,(W,W),(B,B),f_upper=F)
                    assert fixed["signed_lower"] <= gl*B-k*W <= fixed["signed_upper"]
                    for m in (3,4):
                        retention=endpoints(beta,d,k,(W,W),(B,B),m=m)["tube_retention_lower"]
                        finite=endpoints(beta,d,k,(W,W),(B*retention,B*retention),f_upper=F,m=m)
                        assert finite["signed_lower"] <= gl*B-k*W <= finite["signed_upper"]
                    n+=1
    for beta in (Q("2.299188"),Q("2.510363")):
        # At x=q, both initial scalar estimates of the wall can coincide.
        # Input only a loose W interval and the measured norm, so the new
        # upper must reproduce the endpoint without relying on a precise W.
        q,_,gl,_,_=characteristics(beta,1)
        W=Q(1)
        k=Q(1,4)
        sharp=endpoints(beta,1,k,(Q(0),Q(10)),(Q(0),q),f_upper=q)
        discrepancy=sharp["signed_upper"]-(gl*q-k)
        assert 0<=discrepancy<Q(1,10**31)
    return {"two_sided_controls":n,"tube_half_lengths":[3,4],
            "sharp_scalar_norm_controls":2}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    modes=cli.add_subparsers(dest="mode",required=True)
    rep=modes.add_parser("report")
    rep.add_argument("--verify-source",type=Path)
    inp=modes.add_parser("extract")
    inp.add_argument("directory",type=Path)
    modes.add_parser("controls")
    tube=modes.add_parser("tube",help="same-wave finite two-ended variance endpoints")
    tube.add_argument("beta",type=Q)
    tube.add_argument("d",type=int)
    tube.add_argument("kappa",type=Q)
    tube.add_argument("m",type=int)
    tube.add_argument("bounds",type=Q,nargs=4,metavar="endpoint",
                      help="W_low W_high (B_m)_low (B_m)_high")
    tube.add_argument("--norm-upper",type=Q,help="optional same-wave ||P^d z||² upper")
    args=cli.parse_args()
    if args.mode=="extract":
        answer=extract(args.directory.resolve())
    elif args.mode=="controls":
        answer=controls()
    elif args.mode=="tube":
        answer=display(endpoints(args.beta,args.d,args.kappa,args.bounds[:2],args.bounds[2:],
                                 f_upper=args.norm_upper,m=args.m))
    else:
        inputs=json.loads((STAGE/"wall-input.json").read_text())
        if args.verify_source:
            assert extract(args.verify_source.resolve())==inputs
        answer=report(inputs)
    print(json.dumps(answer,indent=2))
