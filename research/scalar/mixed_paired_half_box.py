"""Reconstruct two neutral moments on one larger space, with the common circle retained."""
import argparse
import hashlib
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_center_replication import (
    ALL_OBS, OBS, array_report, combine_sources, independent_contrast, ordinary_diagnostics,
    record, spectrum, worst_contrasts,
)
from scalar.mixed_paired_character_cost import vacuum_floor
from scalar.mixed_paired_expansion import read as read_expansion
from scalar.mixed_paired_half_box_run import BETA, DIR, file, read
from scalar.mixed_paired_sewn import inspect


HERE=Path(__file__).parent
MULT=np.array([3.,3.,1.])


def load_json(name):
    raw=(HERE/name).read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()


def purity_interval(value,se,tails):
    d=student.isf(.05/tails,15)*se
    return [math.exp(value-d),math.exp(value+d)]


def coldest_lower_purity(p):
    # Least fourth moment at fixed first and second moments, including integer ties.
    if p<=0:return 0.
    if p>=.5:
        return math.nextafter(1-.5*((1-p)/p)**2,0.)
    k=math.floor(1/p)
    b=vacuum_floor(p)
    return ((k*b**4+(1-k*b)**4)/(p*p))*(1-2e-15)


def two_times(a,b):
    # Both thermal circles measure one Hamiltonian, so their moments must be compatible.
    plo,phi=a[0],min(1.,a[1],b[1])
    qlo,qhi=b[0],min(1.,b[1])
    if plo>1 or qlo>1:return dict(physical_interval_empty=True)
    qlo=max(qlo,coldest_lower_purity(plo))
    if plo>phi or qlo>qhi:return dict(physical_interval_empty=True)
    if coldest_lower_purity(phi)>qhi:
        lower,upper=plo,phi
        for _ in range(58):
            mid=(lower+upper)/2
            if coldest_lower_purity(mid)<=qhi:lower=mid
            else:upper=mid
        phi=upper
    v6=math.nextafter(vacuum_floor(qlo),0.)
    v3=math.nextafter(max(vacuum_floor(plo),math.sqrt(plo*v6)),0.)
    upper_v3=(phi*phi*qhi)**.25
    upper_v6=math.sqrt(qhi)
    if v3>upper_v3+1e-12:raise ValueError("two moment intervals conflict")
    ratio_hi=min(1.,(1-v3)/v3,math.sqrt((1-v6)/v6))
    root=math.sqrt(plo)
    fourth=qhi**.25
    denom=fourth*(-math.expm1(.5*math.log(plo)+.25*math.log(qhi)))
    ratio_lo=root*(1-qhi)/((1+math.sqrt(qhi))*denom) if denom>0 else 0.
    return dict(physical_interval_empty=False,p3=[plo,phi],p6=[qlo,qhi],
                v3=[v3,upper_v3],v6=[v6,upper_v6],
                F3=[1/upper_v3,1/v3],F6=[1/upper_v6,1/v6],three_step_ratio=[ratio_lo,ratio_hi],
                neutral_energy_Tc_lower=-4/3*math.log(ratio_hi),
                neutral_energy_Tc_upper=None if ratio_lo<=0 else -4/3*math.log(ratio_lo))


def sector_factor(characters):
    return (1+MULT@np.sqrt(characters))/math.sqrt(1+MULT@characters)


def factor_extrema(lo,hi):
    # Optimize the angle with the uniform vector on the box of sqrt(characters).
    ends=np.sqrt([lo,hi])
    points=[]
    for faces in product((0,1,2),repeat=3):
        mask=np.array(faces)==2
        y=np.array([0. if free else ends[d,j] for j,(d,free) in enumerate(zip(faces,mask))])
        if mask.any():
            threshold=(1+MULT@(y*y))/(1+MULT@y)
            y[mask]=threshold
            if np.any(y<ends[0]-1e-15) or np.any(y>ends[1]+1e-15):continue
        points.append((1+MULT@y)/math.sqrt(1+MULT@(y*y)))
    return min(points),max(points)


def thermal_defect(ordinary,long_chars,long_se,tails=16):
    p=purity_interval(ordinary["log_ratio"],ordinary["se_working"],tails)
    c=student.isf(.05/tails,15)
    lo=np.maximum(0.,long_chars-c*long_se)
    hi=np.minimum(1.,long_chars+c*long_se)
    raw=None if np.any(long_chars<0) else 1-math.exp(ordinary["log_ratio"]/2)*sector_factor(long_chars)
    out=dict(tails=tails,ordinary_p_raw=p,long_characters_raw=long_chars.tolist(),raw_d=raw)
    if np.any(lo>hi) or p[0]>1:return dict(out,physical_interval_empty=True)
    minimum,maximum=factor_extrema(lo,hi)
    lower=1-math.sqrt(min(1.,p[1]))*maximum
    upper=1-math.sqrt(p[0])*minimum
    if upper<0:return dict(out,physical_interval_empty=True,raw_interval=[lower,upper])
    return dict(out,physical_interval_empty=False,character_intervals=np.array([lo,hi]).T.tolist(),
                raw_interval=[lower,upper],d=[max(0.,lower),min(1.,upper)],
                outside_eight_fraction=[max(0.,lower),min(1.,(1+1/math.sqrt(2))*upper)])


def ordinary_three():
    chains=[read("pair",3,i) for i in range(16)]
    hashes=[hashlib.sha256(file("pair",3,i).read_bytes()).hexdigest() for i in range(16)]
    archive=DIR/"ordinary3.json"
    if archive.is_file():
        old=json.loads(archive.read_text())
        if old.get("raw_sha256")==hashes:return old
    pair=inspect(chains,ten_step_character=False)
    per=np.array([x["log_ratio"] for x in pair["per_chain"]])
    split=independent_contrast(per,np.arange(16)>=8)
    pair.update(independent_batch_difference=split["difference"],independent_batch_difference_se=split["se"])
    pair["raw_sha256"]=hashes
    working=archive.with_suffix(".partial")
    working.write_text(json.dumps(pair,indent=2,allow_nan=False)+"\n")
    working.replace(archive)
    return pair


def pressure_readings():
    def batch_error(rows):
        choices=[rows.mean(axis=1).std(ddof=1)/math.sqrt(len(rows))]
        for span in (512,1024,2048,4096):
            block=span//4
            count=rows.shape[1]//block
            if count>=2:
                panels=rows[:,:count*block].reshape(-1,block).mean(axis=1)
                choices.append(panels.std(ddof=1)/math.sqrt(len(panels)))
        return max(choices)
    report={}
    for time in (3,6):
        chains=[read("pair",3,i) if time==3 else read_expansion("sewn",i) for i in range(16)]
        x=np.stack([c["plaquette"] for c in chains])
        diff=x[:,:,0]-x[:,:,1]
        factor=12*time*6**3
        report[str(time)]=dict(endpoint_means=x.mean(axis=(0,1)).tolist(),
                               endpoint_working_se=[batch_error(x[:,:,j]) for j in (0,1)],
                               plaquette_difference=diff.mean(),paired_working_se=batch_error(diff),
                               total_faces=factor,d_entropy_d_beta=factor*diff.mean(),
                               d_entropy_d_beta_se=factor*batch_error(diff))
    short,long_=report["3"],report["6"]
    common=short["endpoint_means"][1]-long_["endpoint_means"][0]
    se=math.hypot(short["endpoint_working_se"][1],long_["endpoint_working_se"][0])
    report["independent_shared_six_step_plaquette"]=record(common,se)
    (DIR/"pressure.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report)


def analyze():
    pair=ordinary_three()
    ordinary={3:pair}
    ordinary[6],arch_sha=load_json("mixed_paired_expansion_data/sewn.json")
    assert (ordinary[6]["L"],ordinary[6]["T"],ordinary[6]["beta"],ordinary[6]["df"])==(6,6,BETA,15)
    prior,prior_sha=load_json("mixed_paired_center_temper_data/replication.json")
    prior=prior["geometries"]["3"]
    assert prior["beta"]==BETA and prior["short_period"]==3
    mats,circles={},{}
    for t in (3,6,12):
        items=[read("circle",t,i) for i in range(16)]
        mats[t]=np.stack([x for x,_ in items])
        circles[t]=array_report(mats[t],[y for _,y in items],4)
    mg,band,full,defects={}, {}, {}, {}
    contrasts={}
    for t in (3,6):
        theta,se,detail=combine_sources(ordinary[t],mats[t],mats[2*t],4)
        mg[t]=dict(theta=theta.tolist(),se=se.tolist(),detail=detail,neutral_p_raw=math.exp(theta[0]))
        band[t]=purity_interval(theta[0],se[0],4)
        full[t]=spectrum(theta,se,.05/8,15,t,4,False)
        defects[t]=thermal_defect(ordinary[t],theta[4:],se[4:])
        contrasts[f"ordinary{t}"]=ordinary_diagnostics(ordinary[t])
    for t in (3,6,12):
        for key in OBS:contrasts[f"{key}_{t}"]=circles[t]["input_contrasts"][key]
    # Linear combinations of the two log purities share just the six-step circle.
    def combination(c1,c2,reference=0.,refse=0.):
        first=mg[3]["detail"]["se_by_independent_source"]
        second=mg[6]["detail"]["se_by_independent_source"]
        e6=first["long"][0]
        assert math.isclose(e6,second["short"][0]/2,rel_tol=1e-11)
        factors=np.array([c1,c2,2*c1,-c1+2*c2,-c2])
        errors=np.array([ordinary[3]["se_working"],ordinary[6]["se_working"],
                         first["short"][0]/2,e6,second["long"][0]])
        val=c1*mg[3]["theta"][0]+c2*mg[6]["theta"][0]-reference
        se=math.sqrt(np.dot(factors*errors,factors*errors)+refse**2)
        return dict(**record(val,se),source_order=["ordinary3","ordinary6","log_f3","log_f6","log_f12"],
                    source_coefficients=factors.tolist(),marginal_source_se=errors.tolist())
    shared=mg[3]["detail"]["se_by_independent_source"]["long"][0]
    differences=dict(six_minus_three=combination(-1,1),fourth_power=combination(2,1),
                     expanded_minus_old_space_at_fixed_t=combination(1,0,prior["log_neutral_purity"],
                                                                        prior["log_neutral_purity_se"]),
                     conservative_shared_log_covariance=-2*shared**2)
    for k in ("six_minus_three","expanded_minus_old_space_at_fixed_t"):
        x=differences[k]
        x["two_sided_t95_ratio"]=purity_interval(x["difference"],x["se"],2)
    six_bands={str(t):purity_interval(mg[t]["theta"][0],mg[t]["se"][0],6) for t in (3,6)}
    six_bands["old_space_n3"]=purity_interval(prior["log_neutral_purity"],prior["log_neutral_purity_se"],6)
    full_lower=None
    if all(not x.get("physical_interval_empty") for x in full.values()):
        full_lower=max(x["all_energy_over_Tc_lower"] for x in full.values())
    seeds=[c["seed"] for ts in circles.values() for c in ts["ladders"]]
    seeds.extend(c["seed"] for data in ordinary.values() for c in data["per_chain"])
    assert len(seeds)==80 and len(set(seeds))==80
    short_cap=purity_interval(pair["log_ratio"],pair["se_working"],2)[1]
    long_floor=purity_interval(ordinary[6]["log_ratio"],ordinary[6]["se_working"],2)[0]
    counting=dict(each_tail=.025,ordinary_p3_upper=short_cap,ordinary_p6_lower=long_floor,
                  probability_outside_any_eight_at_t3_lower=max(0.,1-math.sqrt(8*short_cap)),
                  states_needed_for_half_at_t3_lower=math.ceil(1/(4*short_cap)),
                  probability_outside_vacuum_at_t6_upper=1-vacuum_floor(long_floor))
    report=dict(geometry=dict(L=6,beta=BETA,inverse_aTc=4),ordinary3=pair,ordinary6_sha256=arch_sha,
                old_small_box_sha256=prior_sha,circles=circles,neutral_moments=mg,
                two_times_four_tails=dict(raw_intervals=band,bounds=two_times(band[3],band[6])),
                space_comparison_six_tails=six_bands,full_spectrum_eight_tails=full,
                shared_full_energy_Tc_lower=full_lower,shared_source_differences=differences,
                ordinary_eight_state_counting=counting,
                sector_thermal_defect_sixteen_tails=defects,worst_diagnostics=worst_contrasts(contrasts),
                ordinary3_sha256=[hashlib.sha256(file("pair",3,i).read_bytes()).hexdigest() for i in range(16)],
                independent_new_groups=64,independent_archived_ordinary_groups=16)
    (DIR/"analysis.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for t in (3,6): print(t,mg[t]["neutral_p_raw"],band[t],full[t].get("all_energy_over_Tc_lower"),defects[t])
    print("two times",report["two_times_four_tails"]["bounds"])
    print("time and space",differences["six_minus_three"],differences["expanded_minus_old_space_at_fixed_t"])


def self_check():
    rng=np.random.default_rng(3839281)
    for k in range(2,35):
        for _ in range(50):
            w=np.sort(rng.uniform(.001,1.,k)**rng.uniform(.2,9.))[::-1]
            w/=sum(w)
            p=sum(w*w)
            u=w*w/p
            q=sum(u*u)
            if min(p,q)<1e-12:continue
            bounds=two_times([p*(1-2e-14),p*(1+2e-14)],[q*(1-2e-14),q*(1+2e-14)])
            a,b=bounds["three_step_ratio"]
            assert a-1e-12<=w[1]/w[0]<=b+1e-12
            assert bounds["v3"][0]-1e-12<=w[0]<=bounds["v3"][1]+1e-12
    for _ in range(120):
        lo,hi=np.sort(rng.random((2,3)),axis=0)
        low,high=factor_extrema(lo,hi)
        for inside in rng.uniform(lo,hi,(150,3)):
            d=sector_factor(inside)
            assert low-2e-14<=d<=high+2e-14
    print("Two neutral moments bracket 1650 spectra; charge-root extremum boxes agree.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--ordinary-only",action="store_true")
    parser.add_argument("--pressure",action="store_true")
    args=parser.parse_args()
    if args.check:self_check()
    elif args.pressure:pressure_readings()
    elif args.ordinary_only:
        ordinary=ordinary_three()
        print(ordinary["log_ratio"],ordinary["se_working"],ordinary["purity_t95_raw"])
    else:analyze()
