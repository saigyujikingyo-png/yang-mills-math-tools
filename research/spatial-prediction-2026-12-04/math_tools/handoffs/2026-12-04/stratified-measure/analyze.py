"""Whole-outer-chain inference for the frozen two-wall gate and its two strata."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import t as student

from replay import HERE, HIST, COST, TRAIN, PINS, calibrate, pin


WORDS = ("B", "M", "T", "SM", "low_B", "low_M", "high_B", "high_M")
TIMES = ("1", "2", "3", "p")
PAIRS = ("BB", "BM", "BT", "MM", "MT", "TT", "low_BB", "low_BM", "low_MM",
         "high_BB", "high_BM", "high_MM", "SMSM")
NAMES = ([f"C_{g}_{j}" for g in WORDS for j in TIMES]
         + [f"{kind}_{pair}" for kind in ("W", "H") for pair in PAIRS]
         + [f"D_lag{j}" for j in range(2,7)] + ["D_p", "Pr_low"])
assert len(NAMES) == len(set(NAMES)) == 65
CRIT = np.ceil(student.isf(.05/(2*2*len(NAMES)), 23)*1e9)/1e9
PAD = 1e-9


def load_array(path):
    with np.load(path, allow_pickle=False) as archive:
        return archive["frames"]


def training():
    raw = load_array(TRAIN)
    spec = json.loads((HERE/"design.json").read_text())
    out = {}
    for k, side in enumerate((4, 6)):
        rows = raw[k, ..., 48:57].reshape(32, 32, 3, 3).mean(axis=(0,1))
        old = np.array([rows[:,0], rows[:,1]-17*rows[:,0]/16])/np.sqrt(side)
        cross = np.cross(*old)
        frozen = np.rint(4096*cross/cross[-1]).astype(int)
        if frozen.tolist() != spec["blind_numerators"][str(side)]:
            raise ValueError("frozen direction is not reproduced from the training fields")
        out[side] = frozen
    return out


def cross_gram(arms):
    gram = np.zeros((*arms.shape[:-2], 2, 2))
    for a in range(4):
        for b in range(4):
            if a != b:
                gram += arms[..., a, :, None]*arms[..., b, None, :]/12
    return (gram+gram.swapaxes(-2,-1))/2


def cost_rows(h, s):
    centered = s-3/5
    bb, bm, mm = h[...,0,0], h[...,0,1], h[...,1,1]
    low = s<3/5
    return np.stack((bb,bm,centered*bm,mm,centered*mm,centered**2*mm,
                     low*bb,low*bm,low*mm,(~low)*bb,(~low)*bm,(~low)*mm,
                     s*s*mm), axis=-1).mean(axis=-2)


def columns(side, frames, old, c):
    direct = frames[..., :18].reshape(24,24,6,3)
    old_bm = old[...,:9].reshape(24,24,3,3)[...,[1,0]].swapaxes(-2,-1)/np.sqrt(side)
    # The direct half-trace factor always belongs to the same cut as its word.
    low = direct[...,4:6,:] + (old_bm-direct[...,:2,:])/2
    t = direct[...,2:3,:]
    sm = t + (3/5)*old_bm[...,1:2,:]
    response = np.concatenate((old_bm,t,sm,low,old_bm-low), axis=-2)
    np.testing.assert_allclose(direct[...,3,:], t[...,0,:]+(3/5)*direct[...,1,:], atol=2e-13,rtol=0)
    signed = np.concatenate((response, (response @ c)[...,None]), axis=-1)
    cut = frames[...,40:-2].reshape(24,24,4,28)
    tindex = ((np.arange(24)[:,None]+np.arange(24))%72)[...,None]+72*np.arange(4)
    zindex = (np.arange(24)[:,None,None]+np.arange(24)[None,:,None]+np.arange(4))%side
    np.testing.assert_array_equal(cut[...,0], tindex)
    np.testing.assert_array_equal(cut[...,1], zindex)
    s = (cut[...,2]+cut[...,3])/2
    arms = cut[...,8:16].reshape(24,24,4,4,2)
    h = cost_rows(cross_gram(arms),s)
    w = frames[...,18:31]
    for vals in (w,h):
        np.testing.assert_allclose(vals[...,6:9]+vals[...,9:12], vals[...,[0,1,3]],
                                   rtol=0,atol=4e-13)
        np.testing.assert_allclose(vals[...,12], vals[...,5]+1.2*vals[...,4]+.36*vals[...,3],
                                   rtol=0,atol=4e-13)
    values = np.concatenate((signed.reshape(24,24,-1), w, h, old[...,3:18:3],
                             old[...,19:20], frames[...,31:32]),axis=-1)
    l1 = np.abs(c).sum()
    response_pad = np.outer([1,1,2,3,2,2,2,2], [1,1,1,l1])
    cost_pad = [1,1,2,1,2,3,1,1,1,1,1,1,1]
    pads = PAD*np.r_[response_pad.ravel(),cost_pad,cost_pad,np.ones(5),l1*l1,1]
    assert values.shape == (24,24,65) and len(pads)==65
    # Four specific cuts measured both R and cost. The full translation average
    # and the paired multilevel adjustment are used for inference.
    src = cut[...,16:].reshape(24,24,4,3,2,2).mean(axis=-2)
    direct_cut = cut[...,6:8,None]*src[...,None,:,1]
    direct_cut[...,0] = (cut[...,4:6]*src[...,0,1,None]+cut[...,6:8]*src[...,0,0,None])/2
    same_cut_T = ((s-3/5)[...,None]*direct_cut[...,1,:]).mean(axis=2)
    same_cut_Tp = (same_cut_T@c).mean(axis=1)
    diff = (signed[...,2,3].mean(axis=1)-same_cut_Tp)
    diagnostic = {
        "same_cost_cuts_Tp_mean": float(same_cut_Tp.mean()),
        "all_cuts_minus_cost_cuts_Tp_mean": float(diff.mean()),
        "all_cuts_minus_cost_cuts_Tp_se": float(diff.std(ddof=1)/np.sqrt(24)),
        "sparse_low_fraction": float((s<3/5).mean()),
        "all_cuts_mean_S": float(frames[...,32].mean()),
        "all_cuts_sd_S": float(np.sqrt(frames[...,33].mean()-frames[...,32].mean()**2)),
        "same_arm_T_square": float(((s-3/5)**2*(arms[...,1]**2).mean(axis=-1)).mean()),
        "max_abs_control_identity": float(np.max(np.abs(
            direct[...,3,:]-t[...,0,:]-(3/5)*direct[...,1,:]))),
    }
    return values, pads, diagnostic


def summarize(values,pads):
    chain = values.mean(axis=1)
    mean = chain.mean(axis=0)
    se = chain.std(axis=0,ddof=1)/np.sqrt(len(chain))
    rad = CRIT*se+pads
    lo,hi = np.nextafter(mean-rad,-np.inf),np.nextafter(mean+rad,np.inf)
    rows = {n: {"mean":v,"se":s,"lo":a,"hi":b} for n,v,s,a,b in zip(NAMES,mean,se,lo,hi)}
    diagnostics = {label:dat.tolist() for label,dat in
                   [("cold",chain[::2].mean(axis=0)), ("hot",chain[1::2].mean(axis=0)),
                    ("first_12_frames",values[:,:12].mean(axis=(0,1))),
                    ("last_12_frames",values[:,12:].mean(axis=(0,1)))]}
    return rows,chain,diagnostics


def interval(rows,key):
    return tuple(F.from_float(float(rows[key][i])) for i in ("lo","hi"))


def outward(v,side):
    return float(np.nextafter(float(v), -np.inf if side=="lo" else np.inf))


def old_two_time_minor(rows):
    intervals = [interval(rows,f"C_{g}_{j}") for g in ("B","M") for j in ("1","2")]
    det = [a*d-b*c for a,b,c,d in product(*intervals)]
    assert max(det)<0
    frobenius_sq = sum(max(abs(lo),abs(hi))**2 for lo,hi in intervals)
    offdiag = max(map(abs,interval(rows,"W_BM")))
    word_norm = max(interval(rows,"W_BB")[1], interval(rows,"W_MM")[1])+offdiag
    return {"det_range":[outward(min(det),"lo"),outward(max(det),"hi")],
            "source_gram_floor_on_first_two_coordinates":
                outward(max(det)**2/(frobenius_sq*word_norm),"lo"),
            "rational_vertices":len(det)}


def frozen_null(rows,c):
    # Express eight readers in terms of five and retain their exact identities.
    basis = [[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,F(3,5),1,0,0],
             [0,0,0,1,0],[0,0,0,0,1],[1,0,0,-1,0],[0,1,0,0,-1]]
    cf = [F(int(x),4096) for x in c]
    assert cf[-1]==1
    times = [(1,0),(0,1),(-cf[0],-cf[1]),(0,0)]
    inequalities,limits,proof = [],[],[]
    for g,weights in zip(WORDS,basis):
        for j,coord in zip(TIMES,times):
            a = [F(w)*F(x) for w in weights for x in coord]
            lo,hi = interval(rows,f"C_{g}_{j}")
            proof.append((a,lo,hi))
            # Scale each inequality to unit width and seek a point safely inside.
            radius = (hi-lo)/2
            aa = [float(x/radius) for x in a]
            inequalities.extend([aa+[1], [-x for x in aa]+[1]])
            limits.extend([float(hi/radius),float(-lo/radius)])
    sol = linprog([0]*10+[-1],A_ub=inequalities,b_ub=limits,
                  bounds=[(None,None)]*11,method="highs")
    if not sol.success or sol.x[-1]<0:
        return {"found":False}
    den=10**15
    x = [F(round(float(v)*den),den) for v in sol.x[:-1]]
    margin=min(min(sum(w*v for w,v in zip(a,x))-lo,hi-sum(w*v for w,v in zip(a,x)))
               for a,lo,hi in proof)
    if margin<=0:
        raise ValueError("rounded singular witness is outside a registered interval")
    return {"found":True, "basis":["B","M","T","low_B","low_M"],
            "first_two_columns_denominator":den,
            "first_two_columns_numerators":[[int(z*den) for z in x[k:k+2]] for k in range(0,10,2)],
            "rank_of_compatible_response":2,
            "third_column":"-c1*column1-c2*column2, c3=1",
            "minimum_absolute_rational_slack":str(margin), "intervals_checked":len(proof)}


def gates(rows):
    diagonals = ["BB","MM","TT","SMSM","low_BB","low_MM","high_BB","high_MM"]
    # (1+s) sum C^2/(W+sH) <= D+sV; for a layer one may select its best
    # single reader. All operations for the stated lower bounds are rational.
    budgets = [F(10)**k for k in range(-2,11)]
    out = {}
    for j,dkey in zip(TIMES,["D_lag2","D_lag4","D_lag6","D_p"]):
        dlo,dhi = interval(rows,dkey)
        assert dhi>0
        best = {}
        for g,diag in zip(WORDS,diagonals):
            clo,chi = interval(rows,f"C_{g}_{j}")
            wlo,whi = interval(rows,"W_"+diag)
            hlo,hhi = interval(rows,"H_"+diag)
            assert whi>0 and hhi>0
            cmin,cmax=max(F(0),clo,-chi),max(abs(clo),abs(chi))
            lower,upper=cmin*cmin-dhi*hhi,cmax*cmax-max(F(0),dlo)*max(F(0),hlo)
            def term(s):
                return cmin*cmin/(whi+s*hhi)
            contributions=[term(s) for s in budgets]
            frac=max(F(0),max(((1+s)*v/dhi-1)/s for s,v in zip(budgets,contributions)))
            best[g] = contributions
            out[f"{g}_{j}"]={"C2_minus_DH":[outward(lower,"lo"),outward(upper,"hi")],
                              "share_lower":max(0.,outward(frac,"lo")),
                              "response_required_using_upper_DH":float(np.sqrt(float(dhi*hhi)))}
        two = [max(a,b)+max(c,d) for a,b,c,d in zip(best["low_B"],best["low_M"],
                                                     best["high_B"],best["high_M"])]
        ratios=[max(F(0),((1+s)*v/dhi-1)/s) for s,v in zip(budgets,two)]
        idx=ratios.index(max(ratios))
        out[f"two_strata_{j}"]={"share_lower":max(0.,outward(ratios[idx],"lo")),
                                 "s":str(budgets[idx])}
    return out


def report():
    pin(PINS)
    archive=load_array(HERE/"frames.npz")
    old,cost=load_array(HIST),load_array(COST)
    assert archive.shape==(2,24,24,154)
    ids=archive[...,-2:].reshape(-1,2)
    assert len(np.unique(ids,axis=0))==1152
    trained_ids = load_array(TRAIN)[...,-2:].reshape(-1,2)
    # The training array appends two split 32-bit field identifiers.
    assert np.array_equal(trained_ids,trained_ids.astype("uint64"))
    assert len({tuple(p) for p in ids} & {tuple(p) for p in trained_ids}) == 0
    result={"boxwise_family_size":65,"critical":CRIT,"names":NAMES,"unique_fields":len(ids),
            "field_array_sha256":sha256(archive.tobytes()).hexdigest(),"boxes":{}}
    directions=training()
    for k,side in enumerate((4,6)):
        calibrate(archive[k],old[k],cost[k],side)
        c=directions[side]
        vals,pads,diagnostic=columns(side,archive[k],old[k],c/4096)
        rows,chain,starts=summarize(vals,pads)
        result["boxes"][str(side)]={"c_numerators":c.tolist(),"statistics":rows,
                                   "diagnostics":{**diagnostic,**starts},"gates":gates(rows),
                                   "old_two_time_minor":old_two_time_minor(rows),
                                   "common_frozen_null":frozen_null(rows,c),"chain_means":chain.tolist(),
                                   "numerical_pads":pads.tolist()}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path,help="write the computed report to the specified file")
    args=parser.parse_args()
    out=report()
    path=HERE/"report.json"
    if args.write:
        with args.write.open("w") as f:
            json.dump(out,f,indent=2,allow_nan=False)
            f.write("\n")
    elif out!=json.loads(path.read_text()):
        raise ValueError("registered report mismatch")
    for s,box in out["boxes"].items():
        print(s,"common frozen null",box["common_frozen_null"]["found"])
        for g in ("T","SM","low_M","high_M"):
            stat=box["statistics"][f"C_{g}_p"]
            print(g,"blind response interval x 1e6",stat["lo"]*1e6,stat["hi"]*1e6)
        print("two-stratum shares", [box["gates"]["two_strata_"+j]["share_lower"] for j in TIMES])


if __name__=="__main__":
    main()
