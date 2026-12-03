"""Held-out two-box analysis. All intervals are chainwise statistical working intervals."""
import argparse
import json
from math import sqrt

import numpy as np
from scipy.stats import t

from rows import E, FEATURES, HERE, bil, envelope, filehash, fit, read, target


RULER_SHA = "e23ae02bd4ee1cae0945084846609cae57131a81e75738358480064553dffd42"
MAX_ROWS = 600


def rootplus(x):
    return sqrt(max(0., x))


def away(lo, hi):
    return max(0., lo, -hi)


class Rows:
    def __init__(self, data, side, risk=.05, budget=MAX_ROWS):
        self.chain = data.mean(axis=1)
        self.crit = float(t.isf(risk/(2*budget), len(data)-1))
        self.env = envelope(side)
        self.cache = {}

    def one(self, row):
        key = row.tobytes()
        if key not in self.cache:
            n = self.chain.shape[1]
            if len(row)>n and np.any(row[n:]):
                raise ValueError("Requested a field absent from this run")
            a = self.chain @ row[:n]
            se = a.std(ddof=1)/sqrt(len(a))
            thermal = (abs(row) @ self.env)*(.43**33+.43**36)
            pad = self.crit*se + thermal + 1e-10*(1+sum(abs(row)))
            self.cache[key] = dict(lo=float(a.mean()-pad), hi=float(a.mean()+pad),
                                   mean=float(a.mean()), se=float(se), thermal=float(thermal))
        return self.cache[key]

    def curve(self, term, ends):
        # A quadratic along the interval is a Bernstein convex combination
        # of its two diagonal endpoint coefficients and the mixed coefficient.
        x, y = ends
        vals = [self.one(term(x,x)), self.one(term(y,y))]
        vals.append(self.one((term(x,y)+term(y,x))/2))
        return dict(lo=min(v["lo"] for v in vals), hi=max(v["hi"] for v in vals),
                    at_mid=self.one(term((x+y)/2,(x+y)/2)))


def analyse(side, data, frozen, old):
    audit = Rows(data, side)
    transfer = np.array(frozen["scorefit"])
    additive = np.array(frozen["linear_endpoint"])
    trained = np.array(frozen["product_endpoint"])
    u = old["u"]
    fc = [target(ui) for ui in u]
    q2 = old["z2_norm_sq"]

    def gram(key, ends):
        return audit.curve(lambda x,y:bil(key,x,y), ends)

    def endpoint_pair(x,y):
        # <h, avg(M_-,M_+)> = <h, PM>. Same for R, at the same center.
        ax, ay = x@additive, y@additive
        cost = bil("endpoint", np.r_[ax,0.], np.r_[ay,0.])
        return (bil("realnorm", x,y) - bil("realnorm",x,ay@E[:2])
                - bil("realnorm",ax@E[:2],y) + cost)

    def inner_endpoint(x,y):
        ax, ay = x@trained, y@trained
        return (bil("trialnorm",x,y)-bil("with_endpoint",x,ay)
                -bil("with_endpoint",y,ax)+bil("endpoint",ax,ay))

    def determine(ends):
        x,y = ends
        directions = [*np.eye(3), ((x+y)/2)@transfer]
        lowers = []
        for a in directions:
            if not np.any(a):
                continue
            c = audit.one(bil("score",a,a))
            mixed = [audit.one(bil("transfer",z,a)) for z in ends]
            lo = min(v["lo"] for v in mixed)
            hi = max(v["hi"] for v in mixed)
            assert c["hi"]>0
            lowers.append(away(lo,hi)**2/c["hi"])
        color = gram("color",ends)
        bias = gram("bias",ends)
        norm = gram("realnorm",ends)
        linear = audit.curve(endpoint_pair,ends)
        nonlin = audit.curve(inner_endpoint,ends)
        delta = rootplus(bias["hi"])
        L = max(0.,rootplus(color["lo"])-delta)**2
        U = (rootplus(color["hi"])+delta)**2
        end_upper = min(norm["hi"],linear["hi"],(rootplus(nonlin["hi"])+delta)**2)
        if end_upper < 0 or L > min(U,end_upper) or max(lowers)>min(U,end_upper):
            raise ValueError("Inconsistent held-out direction; report a failed working event.")
        return {
            "true_color":[max(L,*lowers),min(U,end_upper)],
            "direct_score_lower":max(lowers),
            "crossfold_color":color, "inner_error_sq":bias, "true_norm_sq":norm,
            "linear_endpoints_error_sq":linear, "nonlinear_proxy_endpoint_error_sq":nonlin,
            "true_endpoint_error_upper":end_upper, "calibrated_direct":[L,U],
        }

    words = {name:determine([c,c]) for name,c in
             [("PM",E[0]),("PR",E[1]),("sum",E[0]+E[1]),("diff",E[0]-E[1])]}
    words["finite_inner_MR_cross"] = audit.one(bil("color", E[0],E[1]))
    words["true_norm_MR_cross"] = audit.one(bil("realnorm", E[0],E[1]))
    p,m = words["sum"]["true_color"],words["diff"]["true_color"]
    a,b = words["PM"]["true_color"],words["PR"]["true_color"]
    mag = sqrt(a[1]*b[1])
    c = words["finite_inner_MR_cross"]
    em,er = [rootplus(words[k]["inner_error_sq"]["hi"]) for k in ("PM","PR")]
    tm,tr = [rootplus(words[k]["crossfold_color"]["hi"]) for k in ("PM","PR")]
    err = em*tr+er*tm+em*er
    lo = max(-mag,(p[0]-m[1])/4,(p[0]-a[1]-b[1])/2,
             (a[0]+b[0]-m[1])/2,c["lo"]-err)
    hi = min(mag,(p[1]-m[0])/4,(p[1]-a[0]-b[0])/2,
             (a[1]+b[1]-m[0])/2,c["hi"]+err)
    assert lo <= hi
    words["true_MR_cross_interval"] = [lo,hi]
    src = determine(fc)
    third = frozen["third"]
    pivot = next(p for p in frozen["pivots"] if p["k"]==third)
    r = np.array(pivot["residual"])
    testpivot = determine([r,r])
    # Validation of coverage of the actual target, including uncovered remainder.
    coverage = []
    for f in frozen["fits"]:
        fitmat = np.array(f)
        ss = [z@fitmat for z in fc]
        rem = [z-s for z,s in zip(fc,ss)]
        pred = determine(ss)
        err2 = gram("realnorm",rem)
        floor = max(0.,rootplus(pred["true_color"][0])-rootplus(err2["hi"]))**2
        coverage.append(dict(true_fitted_color=pred["true_color"],true_remainder_norm_sq=err2,
                             transfer_lower=floor))
    raw_pair = audit.curve(lambda x,y:4*bil("pairs",x,y), fc)
    i2upper = min(src["true_color"][1],(rootplus(raw_pair["hi"])+rootplus(src["inner_error_sq"]["hi"]))**2)
    i2lower = max(0.,rootplus(raw_pair["lo"])-rootplus(src["inner_error_sq"]["hi"]))**2
    assert i2lower <= i2upper
    # I2/number_of_pairs is a positive contraction dominated by whole-colour variance.
    lower = 4*max(src["true_color"][0], max(v["transfer_lower"] for v in coverage),i2lower)
    upper = 4*src["true_color"][1]
    cap = old["old_scaled_fraction_cap"]
    absolute = [lower,min(upper,old["old_scaled_endpoint"][1],cap*q2[1])]
    fraction = [lower/q2[1],min(cap,upper/q2[0],old["old_scaled_endpoint"][1]/q2[0])]
    # B/N<=cap is a common-denominator bound; carry it into the margin directly.
    kappa = 1/4
    margin = [max(lower-kappa*q2[1],(fraction[0]-kappa)*q2[int(fraction[0]<kappa)]),
              min(absolute[1]-kappa*q2[0],(fraction[1]-kappa)*q2[int(fraction[1]>=kappa)])]
    assert margin[0]<=margin[1] and fraction[0]<=fraction[1]
    bare = [audit.one(bil("bare",np.eye(2)[i],np.eye(2)[j])) for i,j in ((0,0),(0,1),(1,1))]
    if len(audit.cache)>MAX_ROWS:
        raise ValueError("Working multiplicity exceeded")
    return {
        "chains":len(data),"frames_per_chain":data.shape[1],"critical":audit.crit,
        "distinct_validation_rows":len(audit.cache),"allowed_validation_rows":MAX_ROWS,
        "working_coverage": {"new_and_purity":.935,"including_all_parent_inputs":.90},
        "u":u, "denominator":q2, "words":words, "source":src,
        "three_word_schur":{"candidate":FEATURES[third],"train_pivot":pivot["training_pivot"],
                            "held_frozen_residual":testpivot,"two_then_three":coverage},
        "pair_diagnostic":{"number_of_pairs":side**3*(side**3-2)//8,
                           "finite_inner_per_pair":raw_pair,"true_per_pair":[i2lower,i2upper]},
        "independent_bare_MR_gram":bare, "new_scaled_true_B": [lower,upper],
        "scaled_same_section_endpoint_upper":4*src["true_endpoint_error_upper"],
        "best_scaled_B_abs":absolute, "best_scaled_B_fraction":fraction,
        "upstream_positive_log10_fraction_floor":old["log10_fixed_x_floor"],
        "signed_margin_kappa_1_4":margin,
        "decision":"reject" if margin[1]<0 else ("supports" if margin[0]>0 else "unresolved"),
    }


def report():
    assert filehash(HERE/"rulers.json")==RULER_SHA
    frozen = json.loads((HERE/"rulers.json").read_text())
    assert fit()==frozen
    old = json.loads((HERE/"reference.json").read_text())
    data = read("held")
    return {"held_sha256":filehash(HERE/"held.npz"), "rulers_sha256":RULER_SHA,
            "boxes":{str(n):analyse(n,d,frozen["boxes"][str(n)],old["boxes"][str(n)])
                     for n,d in zip((4,6),data)}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--brief",action="store_true")
    args=parser.parse_args()
    output=report()
    if args.brief:
        for v in output["boxes"].values():
            print(v["u"],v["best_scaled_B_fraction"],v["signed_margin_kappa_1_4"],
                  [v["words"][k]["true_color"] for k in ("PM","PR")],
                  v["words"]["true_MR_cross_interval"],v["distinct_validation_rows"])
    else:
        print(json.dumps(output,indent=2,allow_nan=False))
