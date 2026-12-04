"""Audit the frozen thin-band gates using complete whole chains and separate event budgets."""
import argparse
import subprocess
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.stats import t

import disk_bounds

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
DISTANCES = {"mirror": F(47070, 10**6), "svd": F(232, 4096)}
DISPLAY_GATES = {"mirror": F("0.0000587283"), "svd": F("0.0000299761")}
PAD = F(1, 10**9)
PRINT_PAD = F(1, 10**16)
SCALE = 10**24


def sqrt_interval(x):
    if x < 0:
        raise ValueError("Negative variance")
    k = isqrt(x.numerator * SCALE**2 // x.denominator)
    return F(k, SCALE), F(k+1, SCALE)


def archived_json(p):
    return json.loads(p.read_text(), parse_float=Decimal)


def bounds(row):
    means = [sum(map(F.from_float, samples), F()) / len(samples) for samples in row]
    n = len(means)
    mean = sum(means) / n
    se = sqrt_interval(sum((v-mean)**2 for v in means) / (n*(n-1)))[1]
    return mean, se, (mean-4*se-PAD, mean+4*se+PAD)


def archive(path, columns, known_hash=None):
    with np.load(path, allow_pickle=False) as f:
        data = f["frames"]
    if data.shape != (32,32,columns) or not np.isfinite(data).all():
        raise ValueError(f"Expected a sealed 32×32×{columns} archive in {path.name}")
    np.testing.assert_array_equal(data[:,:,-3], 16*12*8)
    ids = set(map(tuple, data[:,:,-2:].reshape(-1,2)))
    assert len(ids) == 1024
    digest = sha256(data.tobytes()).hexdigest()
    if known_hash:
        assert digest == known_hash
    return data, ids, digest


def costs(data, names, saved):
    result = {}
    for i,name in enumerate(names):
        mean,se,(lo,hi) = bounds(data[:,:,i])
        ref = saved["H"+name]
        for value,stored in zip((mean,se,lo,hi),(ref["mean"],ref["se_upper"],*ref["interval"]),strict=True):
            assert abs(value-F(stored)) < F(1,10**16), name
        result[name] = {"mean":float(mean),"SE":float(se),"interval":[float(lo),float(hi)]}
    return result


def same_float(a,b):
    assert abs(float(a)-float(b)) < 1e-14, (a,b)


def trace_and_rank_checks():
    def kernel(n,z):
        def term(j):
            return F(1)/((n+j)**2+z*z)**4
        return term(0)-2*term(1)+term(2)
    def matrix(z,loss):
        return [[kernel(i+j,z)-(kernel(i+j+1,z) if loss else 0) for j in (1,2)] for i in (1,2)]
    def determinant(a):
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    d,k,r=matrix(F(),False),matrix(F(),True),matrix(F(1,2),True)
    dk=determinant(k)
    assert dk>0 and k[0][0]>0
    adj=((k[1][1],-k[0][1]),(-k[1][0],k[0][0]))
    diff=[[sum(r[l][i]*adj[l][s]*r[s][j] for l in (0,1) for s in (0,1))-
           dk*F(504,1000)*d[i][j] for j in (0,1)] for i in (0,1)]
    assert diff[0][0]>0 and determinant(diff)>0
    # A genuine rank-one orthogonal projector distinguishes the two frozen tests from disk coverage.
    center=F(1,20)
    def direct(alpha):
        return (center-alpha)**2/((1+center**2)*(1+alpha**2))
    assert all(direct(a)>0 for a in DISTANCES.values()) and direct(center)==0
    return {"short_trace_principal_minors_positive":True, "rank_one_misses_center":True}


def audit(root, six_frame=None, six_report=None):
    old = archived_json(root/"innovation36-measure/report.json")
    four = archived_json(root/"physical37-measure/report.json")
    old_risk = float(old["chain_risk_union"])
    e31,e47 = [float(2*t.sf(4,n)) for n in (31,47)]
    four_a,tag_a,digest_a = archive(root/"physical37-measure/frames.npz",22,
        "179f7f2abcc60289c56dd98696dfba421c6bfa5d1443b34e81ac361f301f6b64")
    four_b,tag_b,digest_b = archive(root/"physical37-measure/magnetic.npz",27,
        "18bf39a81e880066f5e366c9fc64135105ead2790ce4c7d7fed27c2cbb1151c5")
    with np.load(root/"innovation36-measure/frames.npz", allow_pickle=False) as f:
        prior = f["frames"]
    prior_ids = set(map(tuple,prior[...,23:25].reshape(-1,2)))
    assert tag_a.isdisjoint(tag_b) and prior_ids.isdisjoint(tag_a|tag_b)
    pairs=("PP","PB","PM","BB","BM","MM")
    ca=costs(four_a,("PP","PB","BB"),four["first"])
    cb=costs(four_b,pairs,four["second"])
    combined=four["complex_mixed_cover"]
    same_float(combined["uniform"],min(combined["outer_M"],combined["inner_combination"]))
    same_float(old_risk+16*e31+e47,four["nominal_union_risk"])
    assert F(combined["uniform"]) > F("0.000030048")
    thin=old["boxes"]["6"]["weak"]
    gates={}
    for label,alpha in DISTANCES.items():
        ref=thin[label]["slab_B"]
        c=tuple(map(F,ref["C"]))
        low=max(F(),c[0]-PRINT_PAD,-c[1]-PRINT_PAD)
        du=F(ref["D_upper"])+PRINT_PAD
        gate=low**2/du
        assert DISPLAY_GATES[label] < gate < DISPLAY_GATES[label]+F(1,10**10)
        gates[label]={"alpha":str(alpha),"C_band":[float(v) for v in c],
                      "D_upper":float(du),"gate":float(gate),"gate_display":float(DISPLAY_GATES[label])}
    four_second_only=disk_bounds.disk(root,old["boxes"]["4"],4,four_b,(F(7,8),F(1),F(-1,2)),[F(2,125)])[0]
    result={"frozen_four_pin":"891e6c04f583cce8faf1bdd5e6446b32de80bf18",
            "scope_checks":trace_and_rank_checks(),
            "four_first":{"array":digest_a,"costs":ca,"incremental_risk":3*e31,
                "risk_with_old":old_risk+3*e31,
                "thin_direction_shares":{k:float(v["first_cohort"]["slab_B"]["share_lower"]) for k,v in four["targets"].items()}},
            "four_three_word":{"array":digest_b,"costs":cb,"incremental_risk_new_chain_marginals":12*e31,
                "separate_uniform_row":four_second_only,"risk_with_old_and_two_slopes":old_risk+13*e31+e47},
            "four_combined":{"uniform":float(combined["uniform"]),"risk":float(four["nominal_union_risk"])},
            "six_frozen":gates,"old_risk":old_risk,
            "six_primary_new_risk":e31,"six_primary_with_old":old_risk+e31,
            "six_auxiliary_with_old":old_risk+13*e31+e47}
    if six_frame is None and six_report is None:
        return result
    if six_frame is None or six_report is None:
        raise ValueError("Use the completed archive and the sealed report together")
    six,ids,digest=archive(six_frame,27,"95296fe60df5447d66ad2f7a4c506961384d9d7dddfee391d6398aca96e13d65")
    assert ids.isdisjoint(prior_ids|tag_a|tag_b)
    official=archived_json(six_report)
    assert digest == official["frame_raw_sha256"]
    six_cost=costs(six,pairs,official["frame_rows"])
    _,_,hi_pair=bounds(six[:,:,3])
    cost_upper=hi_pair[1]
    if cost_upper < 0:
        raise ValueError("The upper endpoint contradicts positivity on this event")
    rows={}
    for label in DISTANCES:
        ref=thin[label]["slab_B"]
        c_lower=max(F(),F(ref["C"][0])-PRINT_PAD,-F(ref["C"][1])-PRINT_PAD)
        du=F(ref["D_upper"])+PRINT_PAD
        wu=F(ref["W"][1])+PRINT_PAD
        margin=c_lower**2-du*cost_upper
        direct=max(F(),c_lower/sqrt_interval(du)[1]-sqrt_interval(cost_upper)[1])**2/wu
        published=official["primary"][label]
        same_float(margin,published["margin_lower"])
        same_float(direct,published["direct_share_lower"])
        assert (margin>0)==(published["decision"]=="passed")
        rows[label]={"decision":published["decision"],"direct_share":float(direct),
                     "best_share":float(published["share_lower"]),"margin":float(margin)}
    same_float(result["six_primary_with_old"],official["risk"]["primary_plus_old36"])
    same_float(result["six_auxiliary_with_old"],official["risk"]["all_six_with_old36"])
    disks=disk_bounds.disk(root,old["boxes"]["6"],6,six,(F(),F(1),F(-3,8)),
                        [F(2,125),F(official["grid_disk"]["radius"])])
    for row,name in zip(disks,("fixed_disk","grid_disk"),strict=True):
        assert official[name]["inside_winner"]=="B_minus_3M8"
        same_float(row["uniform"],official[name]["uniform_lower"])
    result["six_new"]={"archive":digest,"costs":six_cost,"primary":rows,
                      "fixed_disk":disks[0],"selected_disk":disks[1]}
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream",type=Path,default=DAY,help="round-37 handoffs/2026-12-04")
    parser.add_argument("--six-data",type=Path,help="sealed full six-box frames.npz")
    parser.add_argument("--six-report",type=Path,help="corresponding final report.json")
    parser.add_argument("--check",action="store_true",help="audit the packaged inputs and compare all sealed rows")
    parser.add_argument("--lean",action="store_true",help="check the scalar threshold and counterexample lemmas")
    args=parser.parse_args()
    if args.check:
        if args.six_data or args.six_report:
            parser.error("--check uses the canonical pair of sealed input files")
        for name,digest in json.loads((HERE/"inputs.json").read_text()).items():
            if sha256((args.upstream/name).read_bytes()).hexdigest()!=digest:
                raise ValueError("Input changed: "+name)
        args.six_data=args.upstream/"physical38-measure/frames.npz"
        args.six_report=args.upstream/"physical38-measure/report.json"
    event=audit(args.upstream,args.six_data,args.six_report)
    if args.lean:
        code=(HERE/"Events.lean").read_text()
        names=[s.split()[1] for s in code.splitlines() if s.startswith("theorem ")]
        assert len(names)==8
        checks=code+"".join("\n#print axioms RestEvents."+n for n in names)
        output=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,input=checks,text=True)
        assert "sorryAx" not in output and "Lean.ofReduceBool" not in output
    if args.check:
        if event!=json.loads((HERE/"events.json").read_text()):
            raise ValueError("A sealed event result changed")
        print("Verified two four-box cohorts, their published intersection, and the independent six-box cohort.")
        print("Six-box raw frames:", event["six_new"]["archive"])
        print("Primary outcomes:", {name:v["decision"] for name,v in event["six_new"]["primary"].items()})
        if args.lean:
            print("Eight scalar lemmas passed.")
    else:
        print(json.dumps(event,indent=2,allow_nan=False))
