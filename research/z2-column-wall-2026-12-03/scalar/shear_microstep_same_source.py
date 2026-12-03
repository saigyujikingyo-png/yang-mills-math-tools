"""Same-source homogeneous microstep tests on the two frozen 288-slice boxes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from math import exp, floor, log, log10, sqrt, asinh
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from scalar import shear_source_bridge as original


HERE = Path(__file__).resolve().parent
DATA = HERE/"shear_microstep_extra.npz"
EXTRA = (15,16,19,20)
LAGS = original.LAGS+EXTRA
DESIGN=HERE/"shear_microstep_confirm_design.json"
CONFIRM=HERE/"shear_microstep_confirm_frames.npz"


def generate(path,workers):
    source = original.CPP.read_text()
    declaration = "std::array<int,15> lags={"+",".join(map(str,original.LAGS))+"};"
    assert source.count(declaration)==1
    source=source.replace(declaration,"std::array<int,19> lags={"+",".join(map(str,LAGS))+"};")
    header = '#include "mixed_paired_free_arc_boundary.cpp"'
    assert source.count(header)==1
    with TemporaryDirectory() as work:
        cpp=Path(work)/"observe.cpp"
        cpp.write_text(source.replace(header,'#include "'+str(HERE/"mixed_paired_free_arc_boundary.cpp")+'"'))
        new=original.replay_frames(cpp,35,workers)
    with np.load(original.RAW,allow_pickle=False) as archived:
        previous=archived["frames"]
    assert previous.shape==(2,12,64,31)
    error=float(np.max(abs(new[...,:31]-previous)))
    assert error<2e-12
    np.savez_compressed(path,frames=new[...,31:],original_sha256=sha256(original.RAW.read_bytes()).hexdigest(),
                        maximum_old_error=error,lags=EXTRA)
    return {"shape":list(new[...,31:].shape),"old_max_error":error,"sha256":sha256(path.read_bytes()).hexdigest()}


def confirm_generate(path,workers):
    d=json.loads(DESIGN.read_text())
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"observer"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",HERE/"shear_microstep_confirm.cpp","-o",exe],check=True)
        def one(job):
            L,i=job
            args=[L,d["period"],i,d["frames"],d["warmup"],d["stride"],d["base_seed"]]
            tab=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=",")
            assert tab.shape==(d["frames"],7) and np.isfinite(tab).all()
            assert np.all(tab[:,0]==i) and np.array_equal(tab[:,1],np.arange(d["frames"]))
            return tab[:,2:]
        # Compare all signed mixed entries on one old seed before launching the new jobs.
        old=json.loads(original.DESIGN.read_text())
        args=[4,old["period"],0,2,old["warmup"],old["stride"],old["seed"]]
        test=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=",")
        with np.load(original.RAW) as a:
            saved=a["frames"][0,0,:2]
        target=np.stack([saved[:,16],saved[:,17],saved[:,7]-17*saved[:,6]/16,
                         saved[:,9]-17*saved[:,8]/16],axis=1)
        assert np.max(abs(test[:,2:6]-target))<2e-12
        jobs=[(L,i) for i in range(d["chains"]) for L in d["sides"]]
        with ThreadPoolExecutor(workers) as pool:
            raw=np.stack(list(pool.map(one,jobs)))
    frames=raw.reshape(d["chains"],len(d["sides"]),d["frames"],5).swapaxes(0,1)
    np.savez_compressed(path,frames=frames,design_sha256=sha256(DESIGN.read_bytes()).hexdigest())
    return {"shape":list(frames.shape),"sha256":sha256(path.read_bytes()).hexdigest()}


def times(a,b):
    values=[x*y for x in a for y in b]
    return np.array([min(values),max(values)])


def sq(a):
    return np.array([0 if a[0]<=0<=a[1] else min(a*a),max(a*a)])


def scale(k,a):
    return k*(a if k>=0 else a[::-1])


def report(path):
    with np.load(original.RAW,allow_pickle=False) as data:
        ref=data["frames"]
    with np.load(path,allow_pickle=False) as data:
        assert data["original_sha256"].item()==sha256(original.RAW.read_bytes()).hexdigest()
        assert tuple(data["lags"])==EXTRA and data["maximum_old_error"].item()<2e-12
        extra=data["frames"]
    assert extra.shape==(2,12,64,4)
    answers={}
    for side,arr in zip((4,6),np.concatenate((ref,extra),axis=3).mean(2),strict=True):
        rows={}
        def linear(name,terms,bound):
            rows[name]=(sum(c*a for c,a in terms),sum(abs(c) for c,_ in terms)*bound)
        w={j:arr[:,16+i] for i,j in enumerate(LAGS)}
        size=side**3
        # |sqrt(V)*(O_bar(t)-O_bar(t+1))| <= 6 sqrt(V), |word| <= 2 sqrt(V).
        env=36*size
        for j in LAGS:
            linear(f"W{j}",[(1,w[j])],env)
        def den(k):
            return [(1,w[k]),(-2,w[k+4]),(1,w[k+8])]
        linear("den",den(0),env)
        directions=[(1,0),(0,1),(1,-1)]
        for i,(a,b) in enumerate(directions):
            c=[a*a,2*a*b,b*b]
            for name,offset,sup in (("pred",0,4*size),("res",3,16*size)):
                linear(f"{name}{i}",[(c[k],arr[:,k+offset]) for k in range(3)],sup)
        for n in (1,2):
            j=4*n
            linear(f"b{n}",[(1,w[j]),(-1,w[j+4])],env)
            for label,terms in (("cross",[(1,j),(-1,j+4)]),("single",[(1,2*j)]),
                                ("w",[(1,0),(-2,4),(1,8)])):
                items=[(c*t,w[k+lag]) for c,k in terms for t,lag in ((6,2),(-8,3),(2,4))]
                linear(f"upper{n}{label}",items,env)
                linear(f"normf{n}{label}",[(c,w[k+2]) for c,k in terms],env)
            for i,(a,b) in enumerate(directions):
                def pair(k):
                    off=6+2*original.J.index(k)
                    return [(a,arr[:,off]),(b,arr[:,off+1])]
                linear(f"pair{n}_{i}",pair(j+1),12*size)
                linear(f"pair_w_{i}",pair(1)+[(-c,u) for c,u in pair(5)],12*size)
        tails=.05/(4*len(rows))
        crit=student.isf(tails,11)
        # All bare cylinder spans <=24. The two original purity events each cost .015.
        thermal=.43**33+.43**36
        interval={}
        for key,(a,bound) in rows.items():
            pad=crit*a.std(ddof=1)/sqrt(12)+bound*thermal+1e-11
            interval[key]=np.array([a.mean()-pad,a.mean()+pad])
        D=interval["den"]
        assert D[0]>0
        inv=1/D[::-1]
        projected={}
        for n in (1,2):
            bb=interval[f"b{n}"]
            weight=times(bb,inv)
            norm=interval[f"W{8*n}"]-times(sq(bb),inv)[::-1]
            def target(name):
                return (interval[f"{name}{n}single"]+scale(-2,times(weight,interval[f"{name}{n}cross"]))
                        +times(sq(weight),interval[f"{name}{n}w"]))
            upper=target("upper")
            normf=target("normf")
            responses=[]
            floor=0.
            for i,direction in enumerate(directions):
                pair=interval[f"pair{n}_{i}"]-times(weight,interval[f"pair_w_{i}"])[::-1]
                responses.append(pair.tolist())
                distance=max(0.,pair[0],-pair[1])-sqrt(max(0,normf[1])*max(0,interval[f"pred{i}"][1]))
                if distance>0:
                    floor=max(floor,4*distance**2/interval[f"res{i}"][1])
            cap=4*(sqrt(2)-1)**2
            projected[str(n)]={"norm_interval_after_positivity":[max(0.,norm[0]),norm[1]],
                     "scaled_endpoint_average_interval":upper.tolist(),"scaled_color_absolute_lower":floor,
                     "scaled_color_absolute_upper":min(upper[1],cap*norm[1]),
                     "scaled_color_fraction_if_nonzero":[floor/norm[1],
                        min(cap,upper[1]/norm[0]) if norm[0]>0 else cap],
                     "signed_spatial_pairs":responses}
        mono=all(F.from_float(interval[f"W{j}"][0])<F(11,200)*F(13,500)**j
                  <F.from_float(interval[f"W{j}"][1]) for j in LAGS)
        assert mono
        controls={}
        for label,b in (("rare_fast",F(1,10**6)),("rare_interior",F(643594,10**6))):
            a,p=F(13,500),F(1,10**8)
            for j in LAGS:
                moment=F(11,200)*((1-p)*a**j+p*b**j)
                assert F.from_float(interval[f"W{j}"][0])<moment<F.from_float(interval[f"W{j}"][1])
            # The two independent spin coordinates leave just one direction
            # perpendicular to (1-P^4)v. Every nonzero z_n has this direction.
            wb=(1-p)*(1-a**4)**2/((1-p)*(1-a**4)**2+p*(1-b**4)**2)
            kernel=lambda x:4*x*x*(1-x*x)/(1+x*x)
            fraction=(1-wb)*kernel(a)+wb*kernel(b)
            controls[label]={"x":str(b),"normalized_scaled_whole_bridge":float(fraction)}
        answers[str(side)]={"working_rows_per_box":len(rows),"projected":projected,"single_atom_all_19":mono,
                            "two_spin_controls_all_19":controls,
                            "extras_mean_and_chain_se":{j:[w[j].mean(),w[j].std(ddof=1)/sqrt(12)] for j in EXTRA}}
    return {"sha256":sha256(path.read_bytes()).hexdigest(),"joint_old_working_coverage":.92,"boxes":answers}


def confirmation(path):
    with np.load(path,allow_pickle=False) as a:
        assert a["design_sha256"].item()==sha256(DESIGN.read_bytes()).hexdigest()
        data=a["frames"]
    assert data.shape==(2,32,128,5)
    out={}
    for side,frames in zip((4,6),data,strict=True):
        w0,w1,c0,c1,uu=frames.mean(1).T
        size=side**3
        # Per-configuration raw bounds include the explicit spatial normalization.
        f=6*sqrt(size); u=(1+17/16)*2*sqrt(size)
        rows=[(c1,u*f),(c1-c0/10,1.1*u*f),(w0/10-w1,1.1*f*f),
              (w0,f*f),(w1-w0/64,(1+1/64)*f*f),(uu,u*u),(w0,f*f)]
        thermal=.43**33+.43**36
        tcrit=student.isf(.02/14,31)
        bounds=[]
        for i,(row,env) in enumerate(rows):
            width=tcrit*row.std(ddof=1)/sqrt(32)+env*thermal+1e-12
            bounds.append(row.mean()+(-1 if i<5 else 1)*width)
        a,b,mean_cap,positive,mean_floor,cost,source=bounds
        variance=max(0.,min(a,b))**2/(cost*source) if min(mean_cap,positive)>0 else 0.
        # Each power bound is for ||z_n||²/||v||². The denominator D is <=1.
        def power(n):
            k=4*max(1,n)
            # A_1(x,y)=x-y; otherwise A_n >= (x^n-y^n)/n.
            base=4**(k-1)*variance**k
            if mean_floor>0 and variance>0:
                mean_ratio=max(1/64,2*sqrt(variance))
                base=max(base,variance*mean_ratio**(2*k-2)/max(1,n)**2)
            return base
        # The Cauchy--Schwarz propagation ratio at n=1 lower-bounds every
        # later ratio. Report powers of ten rather than underflowing e^-O(V).
        retained=4**3*variance**4
        def log_floor(penalty, prefactor):
            if not retained:
                return None
            return floor(log10(prefactor*retained)-penalty*2.299188*size/log(10))
        out[str(side)]={"seven_frozen_bounds":bounds,"variance_lower":variance,
                        "normalized_projected_norm_squared_lower":{str(n):power(n) for n in (0,1,2)},
                        "all_n_smoothed_over_projected_norm_squared_lower":retained,
                        "all_n_scaled_six_color_lower_power_of_ten":log_floor(18,4/6),
                        "all_n_scaled_fixed_x_parity_lower_power_of_ten":log_floor(18,4/12),
                        "all_n_scaled_whole_microbridge_lower_power_of_ten":log_floor(12,4),
                        "response_cold_hot_means":c1.reshape(-1,2).mean(0).tolist(),
                        "endpoint_response_mean_and_chain_se":[[r.mean(),r.std(ddof=1)/sqrt(32)] for r in (c1,c1-c0/10)]}
    return {"sha256":sha256(path.read_bytes()).hexdigest(),"joint_confirmation_working_coverage":.95,"boxes":out}


def exact():
    cases=0
    for m in range(1,7):
        for x in (F(0),F(1,9),F(1,3),F(2,3),F(1)):
            p0=F(1,2)
            for i in range(4):
                extra=((1-x)**4/(2*(1+x*x)))*((1-x*x)/2)**(2*i)
                loss=2*(1+x*x)*(p0-x/(1+x*x))**2
                assert extra==loss
                p0-=(1-x)**2/4*((1-x*x)/2)**i
                cases+=1
            for y in (F(0),x/3,x):
                AX=(1-y)*x**m-(1-x)*y**m
                assert AX>=(x-y)**m and m*AX>=x**m-y**m
    angles=0
    # Cross-check the angle and the all-n smoothing bound directly, including
    # a rare fast atom, a rare slow atom and a mixed spectrum with an endpoint.
    for weights in ([F(1,3)]*3,[F(1,101),F(99,101),F(1,101)],[F(499,500),F(1,1000),F(1,1000)]):
        for atoms in ((F(0),F(1,10),F(3,4)),(F(1,4),F(1,2),F(1)),(F(1,3),F(1,3),F(2,3))):
            for d in (1,2):
                T=[x**(4*d) for x in atoms]
                avg=lambda values:sum(w*a for w,a in zip(weights,values,strict=True))
                w=[1-t for t in T]
                D=avg([a*a for a in w])
                var=avg([t*t for t in T])-avg(T)**2
                common=var/(D*avg([x**(6*d) for x in atoms]))
                prev=F(1)
                for n in range(9):
                    y=[t**n for t in T]
                    mixed=avg([a*u for a,u in zip(w,y,strict=True)])
                    norm_y=avg([u*u for u in y])
                    alpha2=mixed*mixed/(D*norm_y)
                    z=[u-mixed*a/D for a,u in zip(w,y,strict=True)]
                    zn=avg([u*u for u in z])
                    smooth=avg([x**(2*d)*u**2 for x,u in zip(atoms,z,strict=True)])
                    assert 0<zn and alpha2<=prev and smooth>=common*zn
                    if n==0:
                        first=z
                    if n==1:
                        assert first==z
                    prev=alpha2
                    angles+=1
    cube_checks=0
    # The longitudinal projection for axis i has squared length 3*u_i^2/2
    # on the traceless diagonal plane. The three projectors sum to 3I/2.
    for u in ((1,-1,0),(2,1,-3),(-3,2,1)):
        size=sum(a*a for a in u)
        for longitudinal,transverse in ((F(0),F(3)),(F(2),F(0)),(F(1,3),F(2,7))):
            axial=[transverse*size+(longitudinal-transverse)*F(3*a*a,2) for a in u]
            average=sum(axial)/3
            assert average==(longitudinal+transverse)*size/2
            if u==(1,-1,0):
                assert axial[0]==axial[1] and average/2<=axial[0]<=3*average/2
            cube_checks+=1
    side={}
    for d in (1,8,64):
        side[d]={"sharp_cap":4*d*exp(-d*asinh(1/d))/(sqrt(d*d+1)+d),
                 "endpoint_polynomial_error_0_1_2":[float(min(2*d*F(d,d+2+l)**(2*d)*F(2+l,d+2+l)**(4+2*l),
                              2*d*F(d,d+2)**(2*d)*F(2,d+2)**4/F(4)**l)) for l in range(3)]}
    return {"exact_endpoint_identities":cases,"exact_all_order_angle_checks":angles,
            "cubic_color_checks":cube_checks,"sharp_caps_and_upper_errors":side}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("generate","archive","exact","confirm-generate","confirm"))
    p.add_argument("--data",type=Path)
    p.add_argument("--workers",type=int,default=12)
    args=p.parse_args()
    if args.mode=="generate":
        result=generate(args.data or DATA,args.workers)
    elif args.mode=="confirm-generate":
        result=confirm_generate(args.data or CONFIRM,args.workers)
    elif args.mode=="confirm":
        result=confirmation(args.data or CONFIRM)
    elif args.mode=="archive":
        result=report(args.data or DATA)
    else:
        result=exact()
    print(json.dumps(result,indent=2))
