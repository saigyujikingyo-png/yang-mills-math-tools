"""Matched-volume Wilson shear on L=6, using the same one-step difference as on L=4."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from io import BytesIO
import json
from math import ceil, exp, floor, log
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .ir_fifth_chains import DATA
from .midpoint_purity_seam import ARCHIVE as SEAM4, DESIGN as DESIGN4, compute as seam4
from .mixed_paired_sewn import inspect
from .mixed_wilson_measure import load_chain


ROOT=Path(__file__).resolve().parents[1]
BOX=ROOT/"math_tools/handoffs/2026-12-02/joint515-volume"
DESIGN=BOX/"design.json"


def simulate(dest,workers):
    spec=json.loads(DESIGN.read_text())["large_shear"]
    groups={}
    with TemporaryDirectory() as tmp:
        for n,seed in spec["seeds"].items():
            exe=Path(tmp)/f"circle{n}"
            subprocess.run(["g++","-O3","-march=native","-std=c++17",
                            f"-DIR_FIFTH_PERIOD={n}",f"-DIR_FIFTH_SPATIAL_LENGTH={spec['side']}",
                            ROOT/"scalar/ir_fifth_box.cpp","-o",exe],check=True)
            def chain(i):
                args=[i,spec["frames"],spec["warmup"],spec["inner"],spec["stride"],seed]
                raw=subprocess.check_output([exe,*map(str,args),"dyadic"])
                table=np.loadtxt(BytesIO(raw),delimiter=",")
                assert table.shape==(spec["frames"],24) and np.all(table[:,0]==i)
                assert np.array_equal(table[:,1],np.arange(spec["frames"])) and np.isfinite(table).all()
                return table[:,2:]
            with ThreadPoolExecutor(workers) as pool:
                groups["circle"+n]=np.stack(list(pool.map(chain,range(spec["chains"]))))
            print(f"completed {n}-step circle",flush=True)
    np.savez_compressed(dest,**groups)


def doublet(y,n):
    t=y**n
    return (1+2*t*t)/(1+2*t)**2


def cap(p,n):
    if not 0<=p<=1 or n<=0:
        raise ValueError("use a purity in [0,1] and a positive time length")
    if p<=F(1,3):
        return F(1)
    den=10**9
    lo,hi=0,den
    while hi-lo>1:
        mid=(hi+lo)//2
        if doublet(F(mid,den),n)>=p:
            lo=mid
        else:
            hi=mid
    return F(hi,den)


def centered_cap(q,moments):
    """Outer edge necessary for the centered quotient limit to be at most q."""
    low,high=moments[0]
    third=moments[2][1]
    assert q>4*high
    def jensen(y):
        return low**3+(y-low)*(y-q)*(2*low+q)
    den=10**9
    a,b=int(q*den),den
    assert jensen(q)<=third and jensen(F(1))>third
    while b-a>1:
        m=(a+b)//2
        if jensen(F(m,den))<=third: a=m
        else: b=m
    y=F(a,den)
    p=(y-q)/(2*y-q-low)
    x=low+q-y
    c=[p*y**j+(1-p)*x**j for j in (1,2,3)]
    assert 0<x<y and 0<p<1 and (1-p)*y+p*x==q
    return {"necessary_edge_upper":str(F(b,den)),"two_point_edge":str(y),
            "two_point_within_all_three":all(l<=v<=u for (l,u),v in zip(moments,c))}


def statistics(path):
    design=json.loads(DESIGN.read_text())["large_shear"]
    six_summary=json.loads((ROOT/"scalar/mixed_paired_expansion_data/sewn.json").read_text())
    four_summary=json.loads((DATA/"midpoint-purity-seam.json").read_text())
    assert six_summary["L"]==six_summary["T"]==6 and six_summary["projected"] is False
    assert six_summary["beta"]==float(F(design["beta"]))
    rows=[]
    for side,n,m,s in ((4,8,four_summary["log_estimate"],four_summary["se_working"]),
                        (6,6,six_summary["log_ratio"],six_summary["se_working"])):
        thresholds={q:doublet(F(q),n) for q in ("0.80","0.81")}
        ps={q:float(student.sf((m-log(float(th)))/s,15)) for q,th in thresholds.items()}
        endpoints={}
        for risk in (.015,.025,.05):
            p=F(floor(exp(m-float(student.isf(risk,15))*s)*10**9),10**9)
            endpoints[str(risk)]={"purity_lower":str(p),"source_upper":str(cap(p,n))}
        rows.append({"side":side,"thermal_steps":n,"thresholds":{q:str(v) for q,v in thresholds.items()},
                     "one_sided_p":ps,"endpoints":endpoints})
    # The six-layer odds ratio bounds the whole one-copy excited trace.
    # S6^4 bounds both S24 and max_{j>0} t_j^24. This rational choice is checked below.
    p=F(rows[1]["endpoints"]["0.015"]["purity_lower"])
    odds=F(27,100)
    assert 1/p-1<1 and (1+odds**2)/(1+odds)**2 < p and odds<1
    alpha=(1+odds**4)*odds**4
    correlations={}
    with np.load(path,allow_pickle=False) as ar:
        for n in (24,48):
            a=ar[f"circle{n}"]
            assert a.shape==(design["chains"],design["frames"],22)
            means=a.mean(axis=1)
            series=[means[:,6]-2*means[:,7]+means[:,8],*means[:,17:20].T]
            crit=float(student.isf(.035/16,design["chains"]-1))
            def interval(v):
                mean=float(v.mean())
                w=crit*float(v.std(ddof=1)/np.sqrt(len(v)))
                return [F(floor((mean-w)*10**12),10**12),F(ceil((mean+w)*10**12),10**12)]
            correlations[n]=list(map(interval,series))
    unnorm=[(max(F(0),x[0]-alpha*z[1]),x[1]) for x,z in zip(correlations[48],correlations[24])]
    assert unnorm[0][0]>0
    moments=[(max(F(0),lo/unnorm[0][1]),min(F(1),hi/unnorm[0][0])) for lo,hi in unnorm[1:]]
    assert all(lo<=hi for lo,hi in moments)
    rho=F(rows[1]["endpoints"]["0.015"]["source_upper"])
    c1,c2,c3=moments
    u1=c1
    u2=(max(F(0),c2[0]-c1[1]**2),min(c2[1]-c1[0]**2,c1[1]*(rho-c1[0])))
    u3=(max(F(0),c3[0]-2*c1[1]*c2[1]+c1[0]**3),
        min(rho*u2[1],c3[1]-2*c1[0]*c2[0]+c1[1]**3))
    assert all(lo<=hi for lo,hi in (u1,u2,u3))
    weighted={}
    for q in map(F,("0.80","0.81")):
        z=1/q
        assert rho<q
        total=min(z*rho,z*u1[1]+z*z*u2[1]/(1-z*rho),
                  z*u1[1]+z*z*u2[1]+z**3*u3[1]/(1-z*rho))
        weighted[str(q)]={"upper":str(total),"upper_approx":float(total)}
    small_box=BOX.parent/"wilson-return-review/return-box.json"
    small_moments=[tuple(map(F,v["exact"])) for v in json.loads(small_box.read_text())["moments"]]
    centered={str(q):{"L4":centered_cap(q,small_moments),"L6":centered_cap(q,moments)}
              for q in map(F,("0.80","0.81"))}
    assert centered["4/5"]["L4"]["necessary_edge_upper"]==str(F(801535570,10**9))
    assert centered["4/5"]["L4"]["two_point_within_all_three"]
    return {"purity":rows,"conjunction_p":{q:max(r["one_sided_p"][q] for r in rows) for q in ("0.80","0.81")},
            "joint_upper_for_max_edge":str(max(F(r["endpoints"]["0.05"]["source_upper"]) for r in rows)),
            "centered_limit_screen":centered,
            "large_vacuum":{"alpha":str(alpha),"normalized_source_norm_scaled_lower":str(unnorm[0][0]),
                            "first_return_moments":[[str(x) for x in pair] for pair in (u1,u2,u3)],
                            "first_return_sum_at_inverse_q":weighted,
                            "moments":[[str(x) for x in pair] for pair in moments],
                            "moments_approx":[list(map(float,pair)) for pair in moments],
                            "thermal_intervals":{k:[[str(x) for x in t] for t in v] for k,v in correlations.items()}}}


def recheck_seams():
    small=seam4(SEAM4,json.loads(DESIGN4.read_text()))
    assert abs(small["se_working"]-json.loads((DATA/"midpoint-purity-seam.json").read_text())["se_working"])<1e-13
    folder=ROOT/"scalar/mixed_paired_expansion_data"
    samples=[]
    for i in range(16):
        d=load_chain(folder/"sewn"/f"ladder{i:02d}.txt.gz")
        assert d["meta"]["sewn"]=="1" and (int(d["meta"]["L"]),int(d["meta"]["T"]))==(6,6)
        assert float(d["meta"]["beta"])==2.299188
        assert d["score"].shape==(1536,41) and int(d["meta"]["seed"])==9036312512008+104729*i
        d["batch"]="a" if i<8 else "b"
        samples.append(d)
    large=inspect(samples,ten_step_character=False)
    ref=json.loads((folder/"sewn.json").read_text())
    assert abs(small["short_purity"]-.6596521640535877)<1e-12
    for key in ("log_ratio","se_working","purity"):
        assert abs(large[key]-ref[key])<1e-12
    return {"large_ladders":len(samples),"score_rows":sum(len(d["score"]) for d in samples),
            "small_purity":small["short_purity"],"large_purity":large["purity"]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay-to",type=Path)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--recheck-seams",action="store_true")
    p.add_argument("--data",type=Path,default=BOX/"large-shear.npz")
    a=p.parse_args()
    if a.replay_to:
        simulate(a.replay_to,a.workers)
    elif a.recheck_seams:
        print(json.dumps(recheck_seams(),indent=2))
    else:
        print(json.dumps(statistics(a.data),indent=2))
