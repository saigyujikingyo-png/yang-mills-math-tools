"""Replay both clover polarizations with the same time support and report their shape ratios."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import subprocess

import numpy as np
from scipy.stats import t as student

from .ir_fifth_chains import samples
from .radial_shell_pilot import multiply, AXIS, SHAPE

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"scalar/shear_polarization_means.json"


def independent_field(path):
    """Validate the two operators against a second plaquette implementation."""
    u=np.fromfile(path,dtype="<f4").reshape(SHAPE).astype(float)
    u/=np.linalg.norm(u,axis=-1,keepdims=True)
    inv=np.array([1.,-1.,-1.,-1.])
    clover={}
    for a in range(4):
        for b in range(a+1,4):
            dirs=[(a,1),(b,1),(a,-1),(b,-1)]
            cl=0.
            for start in range(4):
                shifts=[0]*4
                q=np.array([1.,0.,0.,0.])
                for axis,sgn in dirs[start:]+dirs[:start]:
                    if sgn<0:
                        shifts[AXIS[axis]]-=1
                    link=np.roll(u[...,axis,:],tuple(-s for s in shifts),axis=(0,1,2,3))
                    q=multiply(q,link if sgn>0 else inv*link)
                    if sgn>0:
                        shifts[AXIS[axis]]+=1
                cl=cl+q[...,1:]/4
            clover[a,b],clover[b,a]=cl,-cl
    signal=[]
    for i,j in ((1,2),(2,3),(3,1)):
        diag=sum(np.sum(clover[i,a]**2,axis=-1) for a in range(4) if a!=i)
        diag-=sum(np.sum(clover[j,a]**2,axis=-1) for a in range(4) if a!=j)
        off=2*sum(np.sum(clover[i,a]*clover[j,a],axis=-1) for a in range(4) if a not in (i,j))
        signal.append([f.mean(axis=(1,2,3)) for f in (diag,off)])
    sig=np.asarray(signal)
    return np.asarray([12**3*(sig*np.roll(sig,-k,axis=2)).mean(axis=(0,2)) for k in (1,2,3)])


def measure(workers,batch,frames):
    expected=json.loads((ROOT/"math_tools/handoffs/2026-12-02/wilson-return-review/honeycomb-box.json").read_text())["sha256"]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"polarization"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",str(Path(__file__).with_suffix(".cpp")),"-o",exe],check=True)
        small=[]
        for chain in range(8):
            draws=[]
            for i in (16,48):
                path=ROOT/"scalar/mixed_paired_cover_probe_data"/f"chain{chain}_draw{i}.f32"
                assert sha256(path.read_bytes()).hexdigest()==expected[path.name]
                raw=subprocess.check_output([exe,"field",path],text=True)
                draws.append(np.fromstring(raw,sep=" ").reshape(3,2))
                if chain==0 and i==16:
                    assert np.max(abs(draws[-1]-independent_field(path)))<1.e-11
            small.append(np.mean(draws,axis=0).tolist())
        design=dict(samples()[batch][1])
        if frames is not None:
            if not 1<=frames<=design["frames_per_chain"]:
                raise ValueError("requested frame prefix is outside the original schedule")
            design["frames_per_chain"]=frames
        def chain_mean(j):
            args=[j,*[design[key] for key in ("frames_per_chain","warmup_sweeps","outer_stride","slab_sweeps","seed_base","time_period")]]
            raw=subprocess.check_output([exe,*map(str,args)],text=True)
            rows=np.fromstring(raw,sep=" ").reshape(design["frames_per_chain"],2,design["time_period"]//2,2)
            return rows.mean(axis=0).tolist()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            long=list(pool.map(chain_mean,range(design["chains"])))
    return {"old_fields":small,"periodic":long,"design":design}


def thermal_rows(data):
    for key in ("periodic","twelve_slice","pilot"):
        if key in data:
            return np.asarray(data[key])
    raise ValueError("missing periodic time correlations")


def summary(data):
    small=np.array(data["old_fields"])[:,2,:]
    # Only t=3 has a strictly positive gap between support intervals on this short circle.
    raw=thermal_rows(data)
    means=raw[:,1,2:5,:]
    n=len(means)
    c=means.mean(axis=0)
    se=means.std(ddof=1,axis=0)/np.sqrt(n)
    tcrit=student.ppf(1-.05/12,n-1)
    lo,hi=c-tcrit*se,c+tcrit*se
    shapes=[]
    fieller=student.ppf(1-.05/8,n-1) # four two-sided ratios at their true value
    for k in range(1,3):
        intervals=[]
        for j in range(2):
            x,y=means[:,0,j],means[:,k,j]
            vx,cov,vy=np.cov(x,y,ddof=1).ravel()[[0,1,3]]/n
            a=x.mean()**2-fieller**2*vx
            b=x.mean()*y.mean()-fieller**2*cov
            f=y.mean()**2-fieller**2*vy
            disc=b*b-a*f
            if a>0 and disc>=0:
                intervals.append([max(0.,float((b-np.sqrt(disc))/a)),float((b+np.sqrt(disc))/a)])
            else:
                intervals.append(None)
        # On a separated pair the exact positive transfer gives nonnegative entries.
        bound=None
        if np.min(lo[[0,k]])>0:
            bound=[float(lo[k,0]*lo[0,1]/(hi[0,0]*hi[k,1])),
                   float(hi[k,0]*hi[0,1]/(lo[0,0]*lo[k,1]))]
        shapes.append(dict(time=k+3,reference=3,normalized_shapes=(c[k]/c[0]).tolist(),
                           joint_fieller=intervals,joint_positive_rectangle_double_ratio=bound))
    fixed=[]
    for i,r in enumerate((2/5,1/3),1):
        score=(means[:,i]-r*means[:,0])*np.array([1.,-1.])
        lower=score.mean(axis=0)-student.ppf(1-.05/4,n-1)*score.std(axis=0,ddof=1)/np.sqrt(n)
        fixed.append(dict(time=3+i,ruler=r,signed_means=score.mean(axis=0).tolist(),
                          four_single_sided_working_lowers=lower.tolist()))
    return dict(six_slice_lag3_mean=small.mean(axis=0).tolist(),
                six_slice_lag3_se=(small.std(ddof=1,axis=0)/np.sqrt(len(small))).tolist(),
                time_period=data["design"]["time_period"],separations=[3,4,5],
                thermal_mean=c.tolist(),thermal_se=se.tolist(),
                thermal_working_lower=lo.tolist(),thermal_working_upper=hi.tolist(),
                shape_ratios=shapes,fixed_signs=fixed)


def vacuum(with_short=False):
    def read(n):
        path=DATA.with_stem(DATA.stem+f"_circle{n}")
        d=json.loads(path.read_text())
        assert d["design"]["time_period"]==n
        return thermal_rows(d)[:,1,2:5,:]
    c24,c48=read(24),read(48)
    def endpoint(x,level,upper):
        # Each archived independent chain is one observation.
        width=student.ppf(1-level,len(x)-1)*x.std(axis=0,ddof=1)/np.sqrt(len(x))
        return x.mean(axis=0)+(width if upper else -width)
    alpha=2/25
    # The eight-to-sixteen purity event uses .015. The remaining .035 is
    # shared by the 7 directed sign endpoints and 18 raw ratio endpoints.
    level=.035/(29 if with_short else 25)
    near=endpoint(c48,level,False)-alpha*endpoint(c24,level,True)
    high=endpoint(c48,level,True)
    ratios=[]
    signs=[]
    for i,r in enumerate((2/5,1/3),1):
        band=[]
        for ch in range(2):
            lower=max(0.,near[i,ch]/high[0,ch]) if high[0,ch]>0 else 0.
            upper=min(1.,high[i,ch]/near[0,ch]) if near[0,ch]>0 else 1.
            band.append([float(lower),float(upper)])
        d=endpoint(c48[:,i,0]-r*c48[:,0,0],level,False)-alpha*endpoint(c24[:,i,0],level,True)
        o=endpoint(r*c48[:,0,1]-c48[:,i,1],level,False)-alpha*r*endpoint(c24[:,0,1],level,True)
        if near[0,0]>0:
            band[0][0]=max(band[0][0],float(r+d/(high[0,0] if d>=0 else near[0,0])))
        if near[0,1]>0:
            band[1][1]=min(band[1][1],float(r-o/(high[0,1] if o>=0 else near[0,1])))
        ratios.append(band)
        signs.append([float(d),float(o)])
    result=dict(assumed_u8=.583473,excited_removal_upper=alpha,risk_budget=.05,
                reference_lower=near[0].tolist(),vacuum_ratio_intervals=ratios,
                q0_times_signed_contrast_lowers=signs)
    if with_short:
        path=DATA.with_stem(DATA.stem+"_target_320")
        short=thermal_rows(json.loads(path.read_text()))[:,1,2:5,:]
        result["short_circle_signed_lowers"]=[endpoint((short[:,i]-r*short[:,0])*[1,-1],level,False).tolist()
                                               for i,r in enumerate((2/5,1/3),1)]
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay",action="store_true")
    p.add_argument("--workers",type=int,default=12)
    p.add_argument("--batch",choices=("pilot","confirm","target","circle24","circle48"),default="pilot")
    p.add_argument("--frames",type=int)
    p.add_argument("--vacuum",action="store_true",help="combine the two full circle archives with the u8 working event")
    p.add_argument("--joint",action="store_true",help="count the four fixed 12-circle signs in the same vacuum working event")
    args=p.parse_args()
    if args.vacuum:
        print(json.dumps(vacuum(args.joint),indent=2))
        raise SystemExit
    path=DATA.with_stem(DATA.stem+"_"+args.batch) if args.batch!="pilot" else DATA
    if args.frames is not None:
        path=path.with_stem(path.stem+"_"+str(args.frames))
    if args.replay:
        data=measure(args.workers,args.batch,args.frames)
        path.write_text(json.dumps(data,separators=(",",":"))+"\n")
    else:
        data=json.loads(path.read_text())
    print(json.dumps(summary(data),indent=2))
