"""Vacuum scalar energy bounds from finite-temperature, three-copy Wilson rank probes."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from scalar.mixed_paired_center_replication import independent_contrast, record, spectrum
from scalar.mixed_paired_character_cost import vacuum_floor
from scalar.mixed_paired_rank_run import BOXES, DIR, path, read


HERE=Path(__file__).parent
OPS=("plaquette","matched_square","winding_pair")
RANKS=("Kendall","Spearman")
MAIN_TAIL=.05/117
EXTERIOR_TAIL=.05/36
MULT=np.array([3,3,1])


def archive(name):
    raw=(HERE/name).read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()


def heat_source(box,tail):
    if box=="coarse_large":
        item,digest=archive("mixed_paired_expansion_data/sewn.json")
        assert (item["L"],item["T"],item["beta"],item["df"],item["projected"])==(6,6,2.299188,15,False)
        p=math.exp(item["log_ratio"]-student.isf(tail,15)*item["se_working"])
        if not .5<p<=1:
            raise ValueError("ordinary heat input cannot bound the old full gap")
        v=vacuum_floor(p)
        r=(1-v)/v
        gap=-4/6*math.log(r)
        return dict(n=6,purity_lower=p,ordinary_ratio=r,neutral_energy_lower=gap,
                    full_energy_lower=gap,file_sha256=digest)
    space=BOXES[box][0]
    prior,digest=archive("mixed_paired_center_temper_data/replication.json")
    item=prior["geometries"][str(space)]
    assert item["beta"]==BOXES[box][2] and item["ordinary_df"]==15
    band=spectrum(np.array(item["endpoints_raw"]),np.array(item["endpoints_working_se"]),
                  tail,15,space,item["inverse_a_Tc"],False)
    return dict(n=space,spectrum=band,neutral_energy_lower=band["neutral_energy_over_Tc_lower"],
                full_energy_lower=band["all_energy_over_Tc_lower"],file_sha256=digest)


def heat_tail(source,steps):
    q=steps/source["n"]
    if q<2:raise ValueError("requires at least two short heat periods")
    if "ordinary_ratio" in source:
        return source["ordinary_ratio"]**q
    s=source["spectrum"]
    charged=np.array(s["charged_long_squared_L2_upper"])*np.array(s["charge_n_step_ratio_upper"])**(q-2)
    return float(s["neutral_short_excited_L1_upper"]*s["neutral_n_step_ratio_upper"]**(q-1)+MULT@charged)


def sampling(rows,with_diagnostics=True):
    groups,size,dimension=rows.shape
    if groups<4 or size<64 or size%2:raise ValueError("insufficient independent groups or half histories")
    means=rows.mean(axis=1)
    errors={"independent_groups":means.std(axis=0,ddof=1)/math.sqrt(groups)}
    for width in (512,1024,2048):
        count=size//(width//8)
        if not count:continue
        blocks=rows[:,:count*(width//8)].reshape(groups*count,width//8,dimension).mean(axis=1)
        errors[str(width)]=blocks.std(axis=0,ddof=1)/math.sqrt(len(blocks))
    se=np.max(list(errors.values()),axis=0)
    half=rows[:,size//2:].mean(axis=1)-rows[:,:size//2].mean(axis=1)
    diagnostics=[]
    for k in range(dimension if with_diagnostics else 0):
        diagnostics.append(dict(
            hot_minus_cold=independent_contrast(means[:,k],np.arange(groups)%2==1),
            longer_minus_shorter_warmup=independent_contrast(means[:,k],np.arange(groups)>=8),
            second_minus_first=record(half[:,k].mean(),half[:,k].std(ddof=1)/math.sqrt(groups))))
    return means.mean(axis=0),se,diagnostics,{key:v.tolist() for key,v in errors.items()}


def energy_upper(ratio,time):
    if ratio<=0:return None
    if ratio>1+2e-12:raise ValueError("empty physical correlation interval")
    return -math.log(min(1.,ratio))/time


def seed_ceiling(lower_total):
    # A near-pure state with collision probability p has total odds at most r(p).
    w=min(1.,lower_total)
    return (1+w*w)/(1+w)**2


def main_bounds(box,rows):
    source=heat_source(box,MAIN_TAIL)
    _,period,_,jump=BOXES[box]
    sn=heat_tail(source,period)
    val,se,diags,errors=sampling(rows)
    tcrit=student.isf(MAIN_TAIL,15)
    all_ops={}
    candidates=[]
    for j,op in enumerate(OPS):
        methods={}
        for h,method in enumerate(RANKS):
            readings=[]
            for k in range(1,4):
                i=j*6+2*(k-1)+h
                st=heat_tail(source,period-k*jump)
                bias=st*(2+st) if method=="Kendall" else st+sn**2
                lo=val[i]-tcrit*se[i]-bias
                hi=val[i]+tcrit*se[i]
                if lo>hi or hi<0:
                    raise ValueError("disjoint physical rank interval")
                raw_lower=max(0.,lo)
                # With no ties each marginal rank transform has norm squared 1/3.
                # The weaker bounds used here also hold for atoms.
                r=(3*raw_lower/(math.sqrt(1+3*raw_lower)+1) if method=="Kendall" else 3*raw_lower)
                upper=energy_upper(r,k/4)
                item=dict(lag=k*jump,t_Tc=k/4,thermal_mean=val[i],working_se=se[i],
                          cooling_error=bias,raw_vacuum_scaled_lower=lo,vacuum_scaled_upper=hi,
                          rank_ratio_lower=r,energy_upper=upper,diagnostics=diags[i])
                if upper is not None:candidates.append((upper,op,method,f"0-{k}"))
                readings.append(item)
            ratios=[]
            for k in range(3):
                for m in range(k+1,3):
                    denom=readings[k]["vacuum_scaled_upper"]
                    ratio=max(0.,readings[m]["raw_vacuum_scaled_lower"])/denom if denom>0 else 0.
                    upper=energy_upper(ratio,(m-k)/4)
                    ratios.append(dict(from_lag=k+1,to_lag=m+1,ratio_lower=ratio,energy_upper=upper))
                    if upper is not None:candidates.append((upper,op,method,f"{k+1}-{m+1}"))
            methods[method]=dict(readings=readings,ratios=ratios)
        all_ops[op]=methods
    best=min(candidates) if candidates else None
    l=BOXES[box][0]
    physical_half_side=l/(2*(8 if box=="fine_small" else 4))
    model_seed_ceiling=(seed_ceiling(math.exp(-physical_half_side*best[0]))
                        if best is not None and l%2==0 else None)
    return dict(heat=source,excited_trace_at_N_upper=sn,operators=all_ops,working_errors=errors,
                first_scalar_upper=best,tail=MAIN_TAIL,student_critical=tcrit,
                matched_seed_time_Tc=physical_half_side if l%2==0 else None,
                matched_seed_purity_upper_from_scalar=model_seed_ceiling)


def exterior_bounds(box,rows):
    source=heat_source(box,EXTERIOR_TAIL)
    _,period,_,jump=BOXES[box]
    sn=heat_tail(source,period)
    diff=rows[:,:,::2]-2*rows[:,:,1::2]
    val,se,diags,errors=sampling(diff)
    tcrit=student.isf(EXTERIOR_TAIL,15)
    out=[]
    feasible=[]
    for j,op in enumerate(OPS):
        for k in range(1,4):
            i=j*3+k-1
            st=heat_tail(source,period-k*jump)
            projected=st*(2+st)+2*sn**2
            # Three-cycle comparisons sum to a sign, and annihilate every repeated score.
            alternating=st*(1+st+st**2/3)
            bias=min(projected,alternating)
            lo=val[i]-tcrit*se[i]-bias
            upper=energy_upper(3*max(0.,lo),k/4)
            item=dict(op=op,t_Tc=k/4,K_minus_2S=val[i],paired_se=se[i],cooling_error=bias,
                      two_copy_bias=projected,three_copy_bias=alternating,
                      sum_energy_exponential_lower=3*max(0.,lo),sum_two_energies_upper=upper,diagnostics=diags[i])
            out.append(item)
            if upper is not None:feasible.append((upper,op,k/4))
    best=min(feasible) if feasible else None
    l=BOXES[box][0]
    physical_half_side=l/(2*(8 if box=="fine_small" else 4))
    seed_upper=(seed_ceiling(2*math.exp(-physical_half_side*best[0]/2))
                if best is not None and l%2==0 else None)
    return dict(readings=out,working_errors=errors,heat=source,best_sum_upper=best,tail=EXTERIOR_TAIL,
                student_critical=tcrit,second_scalar_upper=None if best is None else best[0]-source["neutral_energy_lower"],
                matched_seed_purity_upper_from_second_sum=seed_upper)


def self_check():
    # Unequal site weights, ties and different vacuum/thermal one-slice distributions.
    rng=np.random.default_rng(29172113)
    for nsites in (4,7,11):
        u=rng.uniform(.1,1.,(nsites,nsites))
        kernel=u@u.T+.9*np.eye(nsites)
        eig,vec=np.linalg.eigh(kernel)
        kernel/=eig[-1]
        eig=eig/eig[-1]
        omega=vec[:,-1]
        vac=omega**2
        for obs in (rng.permutation(nsites),rng.integers(0,3,size=nsites)):
            sign=np.sign(obs[:,None]-obs[None,:])
            g=sign@vac
            h=sign-g[:,None]+g[None,:]
            for period in (5,13):
                kn=np.linalg.matrix_power(kernel,period)
                sn=sum(eig[:-1]**period)
                thermal=np.diag(kn)/(1+sn)
                gn=sign@thermal
                hn=sign-gn[:,None]+gn[None,:]
                assert abs(thermal@gn)<1e-12 and thermal@(gn**2)<=1/3+1e-12
                assert np.max(abs(hn))<=1+1e-12
                for t in (1,2,3):
                    kt=np.linalg.matrix_power(kernel,t)
                    finite=kt*np.linalg.matrix_power(kernel,period-t).T/(1+sn)
                    joint=omega[:,None]*kt*omega[None,:]
                    st=sum(eig[:-1]**(period-t))
                    def double(f,part):
                        return np.einsum("ij,ik,jl,kl->",f,part,part,f)
                    kval=double(sign,finite)
                    sval=gn@finite@gn
                    hval=double(hn,finite)
                    assert abs(kval-2*sval-hval)<3e-12
                    triple=sign[:,:,None]+sign[None,:,:]+sign.T[:,None,:]
                    assert abs(triple).max()<=1 and np.all(triple+triple.swapaxes(0,1)==0)
                    def three(part):
                        return np.einsum("abc,ad,be,cf,def->",triple,part,part,part,triple,optimize=True)
                    assert abs(three(finite)-3*hval)<6e-12
                    ck=double(sign,joint)/(1+sn)**2
                    cs=(gn@joint@gn-(vac@gn)**2)/(1+sn)
                    ch=double(h,joint)/(1+sn)**2
                    alternate=three(joint)/(1+sn)**3
                    assert (3*hval-st*(3+st*(3+st))-2e-12<=alternate<=3*hval+2e-12
                            and alternate<=(eig[-2]*eig[-3])**t+2e-12)
                    for v,lo,hi in ((ck,kval-st*(2+st),kval),
                                    (cs,sval-st-sn**2,sval),(ch,hval-st*(2+st)-2*sn**2,hval)):
                        assert lo-1e-12<=v<=hi+1e-12
                    x=eig[-2]**t
                    assert ck<=(2*x+x*x)/3+1e-12 and cs<=x/3+1e-12
                    assert ch<=(eig[-2]*eig[-3])**t/3+1e-12
    print("Finite kernels with atoms: rank projection, thermal corrections and first/second levels verified.")


def analyze():
    output={}
    for box in BOXES:
        data=np.stack([read(box,i) for i in range(16)])
        output[box]=dict(geometry=BOXES[box],main=main_bounds(box,data),exterior=exterior_bounds(box,data),
                         raw_sha256=[hashlib.sha256(path(box,i).read_bytes()).hexdigest() for i in range(16)])
    target=DIR/"analysis.json"
    target.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    for box,report in output.items():
        m,e=report["main"],report["exterior"]
        print(box,m["heat"]["neutral_energy_lower"],m["first_scalar_upper"],e["best_sum_upper"],e["second_scalar_upper"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check",action="store_true")
    if p.parse_args().check:self_check()
    else:analyze()
