"""Zero-electric-flux thermal traces on two matched Wilson boxes."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
from math import exp, log, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_character_cost import vacuum_floor
from scalar.mixed_paired_center_extremal import interval_ceiling, top_floor
from scalar.mixed_paired_matched import COUPLINGS
from scalar.mixed_paired_sewn import inspect
from scalar.mixed_wilson_measure import bar, influence_se, load_chain


HERE=Path(__file__).parent
DIR=HERE/"mixed_paired_center_sewn_data"


def settings(space,chain):
    return (17 if space==3 else 49,4096 if chain<8 else 8192,12288,4,
            5829143910031+1000003*space+282559*chain,chain%2,space,space,COUPLINGS[space])


def path(space,chain):
    return DIR/f"l{space}"/f"ladder{chain:02d}.txt.gz"


def read(space,chain):
    file=path(space,chain)
    data=load_chain(file)
    config=settings(space,chain)
    keys=("K","warm","measured","stride","seed","hot","L","T","beta")
    if tuple(float(data["meta"][key]) for key in keys)!=config or data["meta"].get("center_sewn")!="1":
        raise ValueError("unexpected zero-flux geometry or sequence")
    k=config[0]
    data["codes"]=np.loadtxt(file,comments="#",dtype=int,usecols=(k+5,k+6,k+7))
    if data["score"].shape!=(3072,k) or data["codes"].shape!=(3072,3):
        raise ValueError("incomplete zero-flux thermal endpoints")
    if not np.isfinite(data["score"]).all() or data["codes"].min()<0 or data["codes"].max()>7:
        raise ValueError("invalid lattice observable or center label")
    data["batch"]="a" if chain<8 else "b"
    return data


def run(binary,workers):
    def one(job):
        l,c=job
        dst=path(l,c)
        if not dst.exists():
            dst.parent.mkdir(parents=True,exist_ok=True)
            raw=subprocess.check_output([binary,*map(str,settings(l,c))])
            partial=dst.with_suffix(".partial")
            partial.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            partial.replace(dst)
        read(l,c)
    with ThreadPoolExecutor(workers) as pool:
        tasks=[pool.submit(one,(l,c)) for c in range(16) for l in (6,3)]
        for i,entry in enumerate(as_completed(tasks),1):
            entry.result()
            if i%4==0:
                print(f"{i}/32 complete",flush=True)


def chars():
    table=np.empty((3,8))
    for weight in range(1,4):
        charges=[e for e in range(1,8) if e.bit_count()==weight]
        for twist in range(8):
            table[weight-1,twist]=sum((-1)**((e&twist).bit_count()) for e in charges)/len(charges)
    return table


def observation(rows):
    return dict(mean=float(rows.mean()),se=float(influence_se(rows,4)))


def center_diagnostics(codes):
    rows=codes.shape[1]
    chain=np.arange(len(codes))
    diagnostics={}
    for endpoint in ("short","long"):
        labels=codes[:,:,:2] if endpoint=="short" else codes[:,:,2,None]
        contrasts={}
        for charge in range(1,8):
            signs=np.array([(-1)**((charge&z).bit_count()) for z in range(8)])
            sample=signs[labels].mean(axis=2)
            per_chain=sample.mean(axis=1)
            orbit=chars()[charge.bit_count()-1][labels].mean(axis=2)
            def compare(x):
                mean=x.mean()
                se=x.std(ddof=1)/sqrt(len(x))
                return [float(mean),float(se),float(mean/se) if se>0 else None]
            def split(mask):
                a,b=per_chain[mask],per_chain[~mask]
                diff=a.mean()-b.mean()
                se=sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
                return [float(diff),float(se),float(diff/se) if se>0 else None]
            contrasts[str(charge)]=dict(mean=float(per_chain.mean()),half=compare(
                sample[:,rows//2:].mean(axis=1)-sample[:,:rows//2].mean(axis=1)),
                batch=split(chain>=8),hot=split(chain%2==1),
                orientation_minus_orbit=compare((sample-orbit).mean(axis=1)))
        counts=np.stack([np.bincount(x.ravel(),minlength=8) for x in labels])
        diagnostics[endpoint]=dict(contrasts=contrasts,smallest_single_chain_label_count=int(counts.min()),
                                   chains_missing_label=int((counts.min(axis=1)==0).sum()),
                                   changes_per_chain_min=int(np.count_nonzero(
                                       labels[:,1:]!=labels[:,:-1],axis=(1,2)).min()))
    return diagnostics


def spectrum(period,inverse_a_tc,log_p,se_p,observed,tail,endpoint_error=(0.,0.),df=15,within=False):
    qt=student.isf(tail,df)
    d0,d1=endpoint_error
    if not (0<=d0<1 and 0<=d1<1):
        raise ValueError("the chosen weight perturbation does not give a positive denominator")
    p=exp(log_p-qt*se_p)*(1-d1)/(1+d0)
    if p>1:
        return dict(physical_interval_empty=True,purity_lower=p)
    v=vacuum_floor(p)
    # sum of squared probabilities of all excitations is at most their total mass squared
    neutral=min(1.,(1-v)/v)
    v_long=v*v/p
    # For p<=1/2 the expression v(p)^2/p is not monotone at all packing breaks.
    # The top probability increases with time, and v is then always a valid lower bound.
    if p<=.5:
        v_long=v
    def energy(r):
        return max(0.,-inverse_a_tc*log(min(1.,r))/period) if r>0 else None
    result={}
    for weight in range(1,4):
        short,long_=(observed[t][weight-1] for t in ("short","long"))
        c=short["mean"]+qt*short["se"]
        c2=long_["mean"]+qt*long_["se"]
        if min(c,c2)<0:
            return dict(physical_interval_empty=True,purity_lower=p,invalid_charge=weight)
        c=min(1.,(c+d0)/(1-d0))
        c2=min(1.,(c2+d1)/(1-d1))
        ratio=min(1.,c/v,sqrt(c2/v_long))
        group=dict(short_upper=c,long_upper=c2,ratio_upper=ratio,energy_over_Tc_lower=energy(ratio))
        if within:
            lower2=max(0.,(long_["mean"]-qt*long_["se"]-d1)/(1+d1))
            pe=p*lower2/c**2 if c>0 else 0.
            internal=None
            if .5<pe<1:
                top=vacuum_floor(pe)
                internal=energy((1-top)/top)
            group.update(long_lower=lower2,within_purity_lower=pe,within_energy_over_Tc_lower=internal)
        result[str(weight)]=group
    worst=max(neutral,*(group["ratio_upper"] for group in result.values()))
    return dict(purity_lower=p,neutral_vacuum_probability_lower=v,neutral_long_vacuum_lower=v_long,
                neutral_n_step_ratio_upper=neutral,neutral_energy_over_Tc_lower=energy(neutral),
                flux=result,all_energy_over_Tc_lower=energy(worst),n_step_ratio_upper=worst)


def analyze(space):
    chains=[read(space,c) for c in range(16)]
    summary=inspect(chains,ten_step_character=False)
    summary.update(projected=True,spatial_boundary="zero spatial electric flux, periodic spatial torus",
                   temporal_sewing=["two independently projected short circles","one projected double circle"])
    codes=np.stack([c["codes"] for c in chains])
    table=chars()
    obs={"short":[observation(row[codes[:,:,:2]].mean(axis=2)) for row in table],
         "long":[observation(row[codes[:,:,2]]) for row in table]}
    f1=(codes[:,:,:2]==0).mean(axis=2)
    f2=(codes[:,:,2]==0).astype(float)
    raw_scores=np.stack([c["score"] for c in chains])
    logp=summary["log_ratio"]
    se=summary["se_working"]
    ratio1,ratio2=float(f1.mean()),float(f2.mean())
    reconstructed=logp+log(ratio2)-2*log(ratio1)-log(8)
    deriv=bar(raw_scores)[2]+f2/ratio2-2*f1/ratio1
    leave=[]
    for c in range(16):
        mask=np.arange(16)!=c
        leave.append(bar(raw_scores[mask])[0]+log(f2[mask].mean())-2*log(f1[mask].mean())-log(8))
    jack=sqrt(15*np.mean((leave-np.mean(leave))**2))
    reconstructed_se=float(max(jack,influence_se(deriv,4)))
    ordinary=json.loads((HERE/"mixed_paired_matched_data"/f"l{space}.json").read_text())
    inverse=4 if space==3 else 8
    # The two-box neutral-only conclusion depends only on the two purities.
    neutral_p=exp(logp-student.isf(.025,15)*se)
    neutral_only_result=dict(purity_lower=neutral_p)
    if neutral_p<=1:
        top=vacuum_floor(neutral_p)
        neutral_only_result["energy_over_Tc_lower"]=max(0.,-inverse/space*log((1-top)/top)) if top<1 else None
    summary.update(flux_relative=obs,short_label_histogram=np.bincount(codes[:,:,:2].ravel(),minlength=8).tolist(),
                   long_label_histogram=np.bincount(codes[:,:,2].ravel(),minlength=8).tolist(),
                   short_no_twist=observation(f1),long_no_twist=observation(f2),center_diagnostics=center_diagnostics(codes),
                   reconstructed_log_ordinary=reconstructed,reconstructed_log_se=reconstructed_se,
                   independent_log_ordinary=ordinary["log_ratio"],ordinary_difference_sigma=
                   (reconstructed-ordinary["log_ratio"])/np.hypot(reconstructed_se,ordinary["se_working"]),
                   neutral_only=neutral_only_result,
                   joint=spectrum(space,inverse,logp,se,obs,.05/14),
                   within_joint=spectrum(space,inverse,logp,se,obs,.0025,within=True),
                   observed_trips=sum(c["recorded_round_trips"] for c in summary["per_chain"]),
                   raw_sha256={path(space,i).name:hashlib.sha256(path(space,i).read_bytes()).hexdigest() for i in range(16)})
    for attr,label in (("batch","b"),("start","hot")):
        groups=[[row["log_ratio"] for row in summary["per_chain"] if (row[attr]==label)==keep] for keep in (False,True)]
        summary[attr+"_difference"]=float(np.mean(groups[1])-np.mean(groups[0]))
        summary[attr+"_difference_se"]=float(sqrt(sum(np.var(g,ddof=1)/len(g) for g in groups)))
    (DIR/f"l{space}.json").write_text(json.dumps(summary,allow_nan=False,indent=2)+"\n")
    print(space,"pQ",exp(logp),"log SE",se,"whole",summary["joint"].get("all_energy_over_Tc_lower"),
          "neutral",neutral_only_result,"ordinary cross-check z",summary["ordinary_difference_sigma"],flush=True)
    return summary


def compare_boxes():
    # Secondary comparison using exactly one additional, previously published, ordinary input.
    result={"common_one_sided_tail":.05/15,"method":"secondary comparison of three fixed geometries",
            "matched":{},"within_sector":{}}
    for space in (3,6):
        d=json.loads((DIR/f"l{space}.json").read_text())
        inv=4 if space==3 else 8
        joint=spectrum(space,inv,d["log_ratio"],d["se_working"],d["flux_relative"],.05/15)
        if joint.get("physical_interval_empty"):
            raise ValueError("inconsistent input in the three-box comparison")
        # When every factor is below one, each charged group has at least one
        # unclipped trace-norm input giving its stated ratio also at longer time.
        ratios=[joint["neutral_n_step_ratio_upper"]]+[joint["flux"][str(h)]["ratio_upper"] for h in (1,2,3)]
        if max(ratios)<1:
            joint["excited_to_vacuum_at_2_4_8_short_periods"]=[
                sum(mult*r**j for mult,r in zip((1,3,3,1),ratios)) for j in (2,4,8)]
        result["matched"][str(space)]=joint
        w=d["within_joint"]
        if w.get("physical_interval_empty"):
            continue
        p=w["purity_lower"]
        limits=[(1/sqrt(p),1.,1.)]+[(v["short_upper"]/sqrt(p),v["long_lower"],v["long_upper"])
                                    for v in w["flux"].values()]
        alpha_by_sector=[top_floor(total,lo) for total,lo,hi in limits]
        alpha=max(alpha_by_sector)
        if alpha>1+1e-12:
            raise ValueError("inconsistent lower bound on the neutral Perron weight")
        ceiling=[[min(1.,interval_ceiling(total,lo,hi,j)/alpha) for j in (1,2,3)] for total,lo,hi in limits]
        ceiling[0][1]=min(ceiling[0][1],sqrt(max(0.,1/alpha**2-1)))
        result["within_sector"][str(space)]=dict(alpha_by_sector=alpha_by_sector,
            first_three_ratios_by_h=ceiling,physical_energy_second_by_h=[-inv/space*log(x[1]) for x in ceiling])
        # Independent ordinary purity combined only with probabilities of untwisted labels.
        old=json.loads((HERE/"mixed_paired_matched_data"/f"l{space}.json").read_text())
        t=student.isf(.05/6,15)
        short=d["short_no_twist"]
        long_=d["long_no_twist"]
        alternate=8*exp(old["log_ratio"]-t*old["se_working"])*max(0.,short["mean"]-t*short["se"])**2/(
            min(1.,long_["mean"]+t*long_["se"]))
        result.setdefault("neutral_purity_from_ordinary_and_labels",{})[str(space)]=alternate
    ordinary=json.loads((HERE/"mixed_paired_expansion_data"/"sewn.json").read_text())
    p=exp(ordinary["log_ratio"]-student.isf(.05/15,15)*ordinary["se_working"])
    vac=vacuum_floor(p)
    ratio=min(1.,(1-vac)/vac)
    result["expanded"]=dict(purity_lower=p,n_step_ratio_upper=ratio,all_energy_over_Tc_lower=-log(ratio)/1.5,
                            excited_to_vacuum_at_2_4_8_short_periods=[ratio**j for j in (2,4,8)] if ratio<1 else None)
    result["all_box_energy_over_Tc_lower"]=min(result["expanded"]["all_energy_over_Tc_lower"],
                *(v["all_energy_over_Tc_lower"] for v in result["matched"].values()))
    (DIR/"three_boxes.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")
    print("common three-box energy lower",result["all_box_energy_over_Tc_lower"])


def coupling_bands():
    tail=.05/18
    t=student.isf(tail,15)
    result={}
    for space,h,center,inv in ((3,.000061,.60,4),(6,.000071,.65,8)):
        d=json.loads((DIR/f"l{space}.json").read_text())
        faces=12*space**4
        plaq=np.stack([read(space,c)["plaquette"] for c in range(16)])
        margins=[observation(np.expm1(h*faces*np.abs(plaq[:,:,i]-center))) for i in (0,1)]
        upper=tuple(v["mean"]+t*v["se"] for v in margins)
        band=spectrum(space,inv,d["log_ratio"],d["se_working"],d["flux_relative"],tail,upper)
        result[str(space)]=dict(beta=d["beta"],half_width=h,face_count=faces,center_over_faces=center,
            weight_cost=margins,cost_upper=upper,joint=band,
            lattice_gap_lower=band["all_energy_over_Tc_lower"]/inv)
    (DIR/"coupling_bands.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")
    print("two beta bands, a times gap",*(v["lattice_gap_lower"] for v in result.values()))


def initial_state_sensitivity():
    result={}
    for space,inv in ((3,4),(6,8)):
        result[str(space)]={}
        for init in (0,1):
            chains=[read(space,i) for i in range(init,16,2)]
            scores=np.stack([c["score"] for c in chains])
            point,_,influence=bar(scores)
            leave=np.array([bar(np.delete(scores,i,axis=0))[0] for i in range(8)])
            se=max(sqrt(7*np.mean((leave-leave.mean())**2)),influence_se(influence,4))
            codes=np.stack([c["codes"] for c in chains])
            obs={"long":[observation(row[codes[:,:,2]]) for row in chars()],
                 "short":[dict(mean=1.,se=0.) for _ in range(3)]}
            # The three short upper bounds of one are exact mathematical inputs.
            joint=spectrum(space,inv,point,se,obs,.05/16,df=7)
            result[str(space)]["hot" if init else "cold"]=dict(log_p=point,se=se,joint=joint)
    (DIR/"by_initial_state.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")
    print("initialization-stratified long-circle analysis",
          [(l,k,round(g["joint"]["all_energy_over_Tc_lower"],4)) for l,res in result.items() for k,g in res.items()])


def compare_replication():
    from scalar import mixed_paired_center_replication as single
    from scalar import mixed_paired_center_temper_run as runs
    paired=json.loads((DIR/"three_boxes.json").read_text())
    fresh=json.loads((runs.DIR/"replication.json").read_text())
    result={"full_gap_by_box":{},"single_circle_by_initialization":{}}
    for space,inv in ((3,4),(6,8)):
        key=str(space)
        b=fresh["geometries"][key]
        new=single.spectrum(np.array(b["endpoints_raw"]),np.array(b["endpoints_working_se"]),
                            .05/15,15,space,inv,True)
        old=paired["matched"][key]["all_energy_over_Tc_lower"]
        new_gap=new.get("all_energy_over_Tc_lower")
        result["full_gap_by_box"][key]=dict(sewn=old,single=new_gap,
                                            minimum=min(old,new_gap) if new_gap is not None else None)
        ordinary=json.loads((HERE/"mixed_paired_matched_data"/f"l{space}.json").read_text())
        circles=[]
        for time in (space,2*space):
            circles.append(np.stack([single.read_ladder(runs.output(space,time,i),runs.settings(space,time,i))[0]
                                     for i in range(16)]))
        result["single_circle_by_initialization"][key]={}
        for init in (0,1):
            theta,se,_=single.combine_sources(ordinary,*(c[init::2] for c in circles),4)
            limits=single.spectrum(theta,se,.05/16,7,space,inv,False)
            result["single_circle_by_initialization"][key]["hot" if init else "cold"]=dict(
                purity=float(np.exp(theta[0])),log_se=float(se[0]),purity_lower=limits["purity_lower"],
                all_energy_over_Tc_lower=limits.get("all_energy_over_Tc_lower"))
    big=paired["expanded"]["all_energy_over_Tc_lower"]
    result["expanded_ordinary"]=big
    minimum=[v["minimum"] for v in result["full_gap_by_box"].values()]
    result["all_three_lower_envelope"]=min(big,*minimum) if all(v is not None for v in minimum) else None
    (runs.DIR/"three_boxes.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")
    print("three-box lower envelope",result["all_three_lower_envelope"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","analyze","compare","bands","initial","replicated"))
    parser.add_argument("--binary",default="/tmp/ym-center-sewn-20261129")
    parser.add_argument("--workers",type=int,default=12)
    parser.add_argument("--space",type=int,choices=(3,6))
    args=parser.parse_args()
    if args.mode=="run":
        run(args.binary,args.workers)
    elif args.mode=="analyze":
        for space in ((args.space,) if args.space else (3,6)):
            analyze(space)
    elif args.mode=="compare":
        compare_boxes()
    elif args.mode=="bands":
        coupling_bands()
    elif args.mode=="initial":
        initial_state_sensitivity()
    else:
        compare_replication()
