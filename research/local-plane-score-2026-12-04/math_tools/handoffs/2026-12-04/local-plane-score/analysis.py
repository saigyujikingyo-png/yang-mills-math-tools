"""Simultaneous whole-chain working intervals and old-plane signed Schur bounds."""
import math
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from bounds import signed

HERE=Path(__file__).resolve().parent
DIRECTIONS={"face":(1,0),"pair":(0,1),"sum":(1,1),"difference":(1,-1)}
ARM_LABELS=("f1","f4","face","pair","old_rect","old_sign")


def thermal(side,n):
    period,r,y = (8,.420,.898) if side==4 else (6,.256,.797)
    assert n>=period
    return r**(n//period)*y**(n%period)


def records(rows,side):
    # Axes: chain, frame, same old-plane cut, component. Preserve signs before any average.
    assert rows.shape==(16,12,53)
    a=rows[:,:,2:13]
    cuts=rows[:,:,13:].reshape(16,12,4,10)
    b=cuts[:,:,:,0]
    left=np.concatenate((cuts[:,:,:,2:6],cuts[:,:,:,0:2]),axis=-1)
    right=np.concatenate((cuts[:,:,:,6:10],cuts[:,:,:,0:2]),axis=-1)
    cap=2*math.sqrt(side**3)*301/256
    maxima=(cap,cap,1.,1.,1.,1.)
    out={}
    def add(name, x, size):
        assert name not in out and np.isfinite(x).all()
        out[name]=(x.reshape(16,-1).mean(axis=1),float(size))
    for i in range(6):
        for j in range(i,6):
            cross=(left[...,i]*right[...,j]+left[...,j]*right[...,i])/2
            add(f"K_{ARM_LABELS[i]}_{ARM_LABELS[j]}",cross,maxima[i]*maxima[j])
    for k,d in enumerate((1,4)):
        for h,label in enumerate(("A","Rface","Rpair","Rold")):
            add(f"{d}_{label}",a[:,:,4*k+h],cap*(cap if h==0 else 1.))
    for j,label in enumerate(("face2","facepair","pair2")):
        add(label,a[:,:,8+j],1.)
    for name,(x,y) in DIRECTIONS.items():
        cost=x*x*a[:,:,8]+2*x*y*a[:,:,9]+y*y*a[:,:,10]
        add(name+"_cost",cost,(abs(x)+abs(y))**2)
        for adj in (0,1):
            gamma=adj*(x/8+y/4)
            key=f"{name}_{adj}"
            g1=x*left[...,2]+y*left[...,3]-gamma*b
            g2=x*right[...,2]+y*right[...,3]-gamma*b
            gmax=abs(x)+abs(y)+abs(gamma)
            add(key+"_gg",g1*g2,gmax**2)
            for k,d in enumerate((1,4)):
                add(f"{d}_{key}_fg",(left[...,k]*g2+right[...,k]*g1)/2,cap*gmax)
                raw=x*a[:,:,4*k+1]+y*a[:,:,4*k+2]-gamma*a[:,:,4*k+3]
                add(f"{d}_{key}_raw",raw,cap*gmax)
    return out


def work_interval(item,side,quantile):
    vector,size=item
    mean=float(vector.mean())
    se=float(vector.std(ddof=1)/4)
    radius=quantile*se
    # All random quantities can be integrated conditional on the parent's real 28-layer window.
    # The term from Z multiplies the circle expectation; the numerical guard scales by size.
    delta=size*(math.sqrt((1+thermal(side,56))*thermal(side,520))+thermal(side,288))
    numeric=2e-11*(1+size)
    return {"mean":mean,"se":se,"thermal":[mean-radius,mean+radius],
            "vacuum":[mean-radius-delta-numeric,mean+radius+delta+numeric],
            "ring_adjustment":delta,"numeric":numeric,
            "cold":float(vector[::2].mean()),"hot":float(vector[1::2].mean())}


def scaled(s,interval):
    return sorted((s*interval[0],s*interval[1]))


def meet(a,b):
    low=max(a[0],b[0]);high=min(a[1],b[1])
    if low>high:
        raise ValueError("incompatible enclosures for the same observable")
    return [low,high]


def one_direction(table,side,d,name,cap):
    x,y=DIRECTIONS[name]
    def interval(key):return table[key]["vacuum"]
    B=interval(f"K_f{d}_f{d}")[1]
    old=interval(f"{d}_Rold")
    raw0=interval(f"{d}_{name}_0_raw")
    cost=interval(name+"_cost")
    out={}
    for adj in (0,1):
        gamma=adj*(x/8+y/4)
        key=f"{name}_{adj}"
        C=interval(f"{d}_{key}_fg")
        D=interval(key+"_gg")[1]
        bounded=signed(B,D,C[0],C[1],cap)
        offset=scaled(gamma,old)
        original=[bounded[0]+offset[0],bounded[1]+offset[1]]
        raw=interval(f"{d}_{key}_raw")
        res=[raw[0]-bounded[1],raw[1]-bounded[0]]
        uncapped=signed(B,D,C[0],C[1],B)
        direct=math.sqrt(cap*D)
        out["subtracted" if adj else "bare"]={
            "conditional_cross_after_subtraction":bounded,
            "old_static_cross":original,"net_cross":res,"uncapped":uncapped,
            "separate_cauchy_upper":math.sqrt(min(B,cap)*D),
            "finite_sweep_signed_cross":C,
            "direct_exterior_net_cross":[raw[0]-direct,raw[1]+direct]}
    static=meet(out["bare"]["old_static_cross"],out["subtracted"]["old_static_cross"])
    net=meet(out["bare"]["net_cross"],out["subtracted"]["net_cross"])
    net=meet(net,[raw0[0]-static[1],raw0[1]-static[0]])
    phi=2*math.sqrt(side**3)*301/256
    endpoint_error=16*phi*(abs(x)+abs(y))*thermal(side,192)
    bridge=[net[0]-endpoint_error,net[1]+endpoint_error]
    for family in ("bare","subtracted"):
        bridge=meet(bridge,out[family]["direct_exterior_net_cross"])
    if cost[1]<=0 or cap<=0:
        raise ValueError("missing positive same-source normalization")
    gain=max(0.,bridge[0],-bridge[1])**2/(cost[1]*cap)
    out.update({"same_site_cost":cost,"raw":raw0,"old_static_cross":static,
                "net_cross":net,"net_cross_ell96":bridge,"ell96_error":endpoint_error,
                "local_projection_fraction_lower":gain})
    return out


def analyze(path=HERE/"frames.npz"):
    with np.load(path,allow_pickle=False) as f:
        blocks={s:np.array(f[f"L{s}"]) for s in (4,6)}
    fingerprints=[tuple(map(int,p)) for a in blocks.values() for p in a[:,:,:2].reshape(-1,2)]
    assert len(set(fingerprints))==len(fingerprints)==384
    inputs={s:records(a,s) for s,a in blocks.items()}
    tests=sum(len(v) for v in inputs.values())
    quantile=float(student.ppf(1-.04/(2*tests),15))
    report={}
    for side,rows in inputs.items():
        table={key:work_interval(val,side,quantile) for key,val in rows.items()}
        layouts={}
        for d in (1,4):
            cap=table[f"{d}_A"]["vacuum"][1]
            uses={"this_cohort":cap}
            if side==4 and d==1:
                uses["with_independent_source_cap"]=min(cap,5.101674e-6)
            budgets={}
            for basis,upper in uses.items():
                budgets[basis]={"A_upper":upper,"directions":{
                    key:one_direction(table,side,d,key,upper) for key in DIRECTIONS}}
            layouts[str(d)]=budgets
        report[str(side)]={"layout":layouts,"measurement":table}
    return {"boxes":report,"work":{"circle_risk":.04,"purity_per_box":.015,
            "additional_source_cap_risk":.025,"scalar_intervals":tests,
            "student_multiplier":quantile,"independent_chains_per_box":16,
            "different_parent_frames":384,"same_root_pairs":1536}}
