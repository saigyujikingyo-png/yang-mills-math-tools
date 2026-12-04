"""Frozen external-chain tests and circle-to-vacuum budgets."""
from hashlib import sha256
from pathlib import Path
import math
import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
ALPHA=.05/128
def product(a,b):
    pts=[x*y for x in a for y in b]
    return [min(pts),max(pts)]
def ratio(a,b):
    assert b[0]>0
    return product(a,[1/b[1],1/b[0]])
def square(a):
    return [0 if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a)]
def inflate(a,e):return [a[0]-e,a[1]+e]
def heat(l,k):
    j,r,y=(8,.420,.898) if l==4 else (6,.256,.797)
    return r**(k//j)*y**(k%j)
def row(a):
    mean=a.mean()
    se=a.std(ddof=1)/math.sqrt(len(a))
    # Prices guard binary64 rounding. Statistical bands remain working intervals.
    rad=student.ppf(1-ALPHA/2,len(a)-1)*se+2e-12*(1+max(abs(a)))
    return dict(mean=float(mean),se=float(se),interval=[float(mean-rad),float(mean+rad)],
                paired_hot_cold_se=float(((a[::2]+a[1::2])/2).std(ddof=1)/math.sqrt(len(a)//2)),
                hot_minus_cold=float(a[1::2].mean()-a[::2].mean()))
def analyze():
    frame_path=HERE/"frames.npz"
    assert sha256(frame_path.read_bytes()).hexdigest()=="b0594fcdaf1c53431fba585dc817bbeed9d791c75d2e512d82db57bcad39f3fc"
    report={};seen=set();count=0
    with np.load(frame_path,allow_pickle=False) as archive:
        for l in (4,6):
            for q in (4,16):
                key=f"L{l}q{q}"
                frames=archive[key]
                assert frames.shape==(12,24,23) and np.isfinite(frames).all()
                ids={(int(x),int(y)) for x,y in frames[:,:,:2].reshape(-1,2)}
                assert len(ids)==288 and seen.isdisjoint(ids)
                seen.update(ids)
                assert np.max(np.abs(frames[:,:,[7,15]]))<=5e-16
                assert np.all(frames[:,:,3]>=frames[:,:,11]) and np.all(frames[:,:,11]>=0)
                assert np.max(abs(frames[:,:,2]-1))<1e-11
                av=frames.mean(1)
                moment_names=["m2","g2","M2"]+(["reflected_proxy_error","reflected_fstar_norm"] if q==16 else [])
                moments={name:row(av[:,18+j]) for j,name in enumerate(moment_names)}
                rec=dict(binary64_sha256=sha256(frames.tobytes()).hexdigest(),moments=moments,gates={})
                count+=len(moments)
                z=[1,1+heat(l,8*q)]
                if q==16:
                    has=heat(l,48)
                    tail=math.sqrt((1+has)*heat(l,2*(8*q-24)))
                    boundM=2*math.sqrt(l**3)
                    for s,coeff in (("reflected_proxy_error",305/256),("reflected_fstar_norm",301/256)):
                        errors=inflate(product(z,moments[s]["interval"]),(coeff*boundM)**2*tail)
                        rec[s+"_vacuum_interval"]=[max(0,errors[0]),max(0,errors[1])]
                for idx,name in enumerate(("none","same_old_bit")):
                    names=["gate","cost","m","g","M","additive_null"]+(["local_path","volume_path"] if q==16 else [])
                    rows={k:row(av[:,2+8*idx+j]) for j,k in enumerate(names)}
                    count+=len(rows)
                    C=lambda a:rows[a]["interval"]
                    B=C("cost")
                    assert B[0]>0
                    signed=ratio(product(C("m"),C("g")),B)
                    taken_m=ratio(square(C("m")),B)
                    taken_g=ratio(square(C("g")),B)
                    m2=moments["m2"]["interval"];g2=moments["g2"]["interval"]
                    err=math.sqrt(max(0,m2[1]-taken_m[0])*max(0,g2[1]-taken_g[0]))
                    g=dict(rows=rows,thermal_signed_local_piece=signed,
                           thermal_whole_signed_enclosure=inflate(signed,err),
                           fraction_on_local_mother=ratio(taken_m,m2))
                    if q==16:
                        cap=4*math.sqrt((1+heat(l,4*q))*heat(l,12*q))
                        norm_upper=rec["reflected_proxy_error_vacuum_interval"][1]
                        bvac=product(z,B)
                        measured_proxy=product([1/64,1/64],C("M"))
                        proxy_fee=math.sqrt(norm_upper*bvac[1])+boundM/64*cap
                        fvac=inflate(product(z,measured_proxy),proxy_fee)
                        gvac=inflate(product(z,C("g")),cap)
                        g.update(thermal_path_piece=ratio(product(C("volume_path"),C("g")),B),
                                 vacuum_z_times_cost=bvac,vacuum_fstar_r=fvac,vacuum_g_r=gvac,
                                 vacuum_fstar_signed_piece=ratio(product(fvac,gvac),bvac),
                                 vacuum_proxy_fee=proxy_fee,clip_fee_per_unit=cap)
                    rec["gates"][name]=g
                report[key]=rec
    assert len(seen)==1152 and count==72
    return dict(design_commit="958204337bac64b12191a2d2380a3ecd691baf02",protected_scalars=count,
                budget_per_interval=ALPHA,working_family_budget=count*ALPHA,
                external_chains=48,distinct_frames=len(seen),boxes=report)

