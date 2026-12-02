"""Run and reproduce the complete time-band integration-by-parts experiment."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile
from time import monotonic

import numpy as np
from scipy.stats import t as student
from scalar.mixed_slice_measure import Estimator


ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_band_current_data"
BATCHES={"a":(37391144200,2048),"b":(38291605200,4096)}
COUNT,STRIDE,BLOCK=32768,16,8
CHAINS=4
EYE=np.eye(18)


def params(batch,seam,i):
    base,warm=BATCHES[batch]
    return dict(seam=seam,warm=warm,count=COUNT,stride=STRIDE,block=BLOCK,
                seed=base+20000018*seam+104729*i)


def filename(batch,seam,i):
    return DATA/batch/f"seam{seam}-chain{i}.txt.gz"


def read(batch,seam,i):
    with gzip.open(filename(batch,seam,i),"rt") as stream:
        parts=stream.readline().split()[1:]
        meta=dict(zip(parts[::2],parts[1::2]))
        raw=np.loadtxt(stream,ndmin=2)
    par=params(batch,seam,i)
    if any(float(meta[k])!=v for k,v in {**par,"L":6,"N":6,"beta":2.510363,"hot":i%2}.items()):
        raise ValueError("wrong Wilson chain metadata")
    width=STRIDE*BLOCK
    if raw.shape!=(COUNT//width,19) or not np.isfinite(raw).all():
        raise ValueError("missing or non-finite blocks")
    np.testing.assert_array_equal(raw[:,0],np.arange(1,len(raw)+1)*width)
    obs=raw[:,1:]
    assert np.all(obs[:,4]**2<=obs[:,3]*obs[:,5]+1e-15)
    for start in (6,12):
        assert np.all(obs[:,start]**2<=4*obs[:,start+1]+1e-15)
        if seam!=1:
            assert np.all(obs[:,start]==0) and np.all(obs[:,0]==0)
    return dict(meta=meta,batch=batch,m=obs[:,None,:])


def run(binary,workers):
    def one(job):
        batch,seam,i=job
        path=filename(*job)
        if path.exists():
            read(*job)
            return
        path.parent.mkdir(parents=True,exist_ok=True)
        cfg=params(*job); start=monotonic()
        result=subprocess.run([binary,*map(str,cfg.values())],check=True,capture_output=True)
        with NamedTemporaryFile(dir=path.parent,delete=False) as out:
            out.write(gzip.compress(result.stdout,mtime=0))
            temp=Path(out.name)
        temp.replace(path)
        read(*job)
        print(batch,seam,i,round(monotonic()-start,1),"s",flush=True)
    jobs=[(b,s,i) for b in BATCHES for i in range(CHAINS) for s in range(3)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one,jobs))


def analyze():
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    eta=json.loads((ROOT/"mixed_slice_smearing_data/frozen6.json").read_text())["coefficients"]["ape"]["eta"]
    classes=[[read(b,c,i) for b in BATCHES for i in range(CHAINS)] for c in range(3)]
    seeds=[int(ch["meta"]["seed"]) for col in classes for ch in col]
    rseeds={int(ch["seed"]) for p in ratio["paths"] for ch in p["per_chain"]}
    assert len(set(seeds))==3*2*CHAINS and set(seeds).isdisjoint(rseeds)
    est=Estimator(6,classes,ratio)
    def project(e,k):
        start=6+6*(k-1)
        w=0. if k==1 else .5
        force=EYE[3]+2*w*EYE[4]+w*w*EYE[5]
        base=eta*EYE[start]-.5*eta**2*EYE[start+1]
        rem=EYE[0]-eta*EYE[start+2]
        stats={name:e.linear(0,v) for name,v in {
            "A":EYE[0],"D":force,"B":base,"A_rem":rem,"F":EYE[1]+w*EYE[2],
        }.items()}
        stats["Vmid_res"]=e.linear(0,eta**2*EYE[start+3]-2*eta*EYE[start+4],class_offset=[1,-1,1])
        a,d,b,ar=(stats[key]["value"] for key in ("A","D","B","A_rem"))
        # Post-center relative bound = A^2/(u*D). Pre-center combined uses its own absolute residual.
        stats["post_bound"]=a*a/d
        stats["post_relative"]=a*a/(d*e.u)
        stats["residual_bound"]=ar*ar/d
        stats["pre_combined"]=b+ar*ar/d
        stats["pre_combined_relative"]=max(0.,stats["pre_combined"])/(e.u+max(0.,stats["pre_combined"]))
        stats["pre_probe_relative"]=max(0.,b)/(e.u+max(0.,b))
        def q(upper):return student.ppf(upper,e.df)
        def dist0(key,tail):
            return max(0.,abs(stats[key]["value"])-q(1-tail/2)*stats[key]["se"])
        # Three events for the first standalone relative bound. Four for the residual plus old probe.
        tail=.05/3
        ap=dist0("A",tail)
        dp=d+q(1-tail)*stats["D"]["se"]
        up=e.u+q(1-tail)*e.se_u
        stats["post_relative_lower95"]=ap*ap/(dp*up)
        tail=.05/4
        alp=dist0("A_rem",tail)
        dp=d+q(1-tail)*stats["D"]["se"]
        bu=b-q(1-tail)*stats["B"]["se"]
        up=e.u+q(1-tail)*e.se_u
        absolute=max(0.,bu+alp*alp/dp)
        stats["residual_lower_joint95"]=alp*alp/dp
        stats["pre_combined_relative_lower95"]=absolute/(up+absolute)
        return stats
    def partial(test):
        e=Estimator(6,[[ch for ch in col if test(ch)] for col in classes],ratio)
        return {k:project(e,k) for k in (1,2)}
    halves=[[{**ch,"m":ch["m"][len(ch["m"])//2:]-ch["m"][:len(ch["m"])//2]}
              for ch in col] for col in classes]
    half_est=Estimator(6,halves,ratio)
    return dict(L=6,N=6,beta=2.510363,shift=2,eta=eta,chains=len(seeds),blocks=len(seeds)*COUNT//(STRIDE*BLOCK),
                u=est.u,u_se=est.se_u,weights=est.w.tolist(),df=est.df,
                full={k:project(est,k) for k in (1,2)},by_batch={b:partial(lambda ch:ch["batch"]==b) for b in BATCHES},
                by_start={b:partial(lambda ch:int(ch["meta"]["hot"])==b) for b in (0,1)},
                second_minus_first_A=half_est.linear(0,EYE[0]),seeds=seeds)


def holdout():
    from scalar import mixed_band_smooth as independent
    from scalar import mixed_magnetic_current as magnetic
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    classes=[[independent.read(independent.DATA,b,c,i) for b in independent.BATCHES
              for i in range(independent.CHAINS)] for c in range(3)]
    used={params(b,c,i)["seed"] for b in BATCHES for c in range(3) for i in range(CHAINS)}
    used.update(magnetic.setup(b,c,i)["seed"] for b in magnetic.BATCH for c in range(3) for i in range(magnetic.CHAINS))
    used.update(int(ch["seed"]) for p in ratio["paths"] for ch in p["per_chain"])
    current={int(ch["meta"]["seed"]) for cs in classes for ch in cs}
    assert len(current)==48 and current.isdisjoint(used)
    e=Estimator(6,classes,ratio)
    eta=json.loads((ROOT/"mixed_slice_smearing_data/frozen6.json").read_text())["coefficients"]["ape"]["eta"]
    assert eta==19.160772132225226
    c=independent.coeff(0,2)
    obs={key:e.linear(0,vec) for key,vec in {
        "A":c["A"],"rem":c["A"]-eta*c["Q"],"D":c["D"],"B":eta*independent.EYE[29]-.5*eta**2*independent.EYE[30],
    }.items()}
    def end(key,direction,tail):
        return obs[key]["value"]+direction*student.ppf(1-tail,e.df)*obs[key]["se"]
    def lower(tail):
        return max(0.,end("rem",-1,tail))**2/end("D",1,tail)
    conservative=lower(.0125)
    absolute=max(0.,end("B",-1,.0125)+conservative)
    up=e.u+student.ppf(.9875,e.df)*e.se_u
    obs.update(chains=len(current),blocks=sum(len(ch["m"]) for cs in classes for ch in cs),df=e.df,
               positive_residual_se=obs["rem"]["value"]/obs["rem"]["se"],
               residual_absolute=obs["rem"]["value"]**2/obs["D"]["value"],
               residual_absolute_lower95=lower(.025),residual_lower_in_joint95=conservative,
               combined_relative_lower95=absolute/(up+absolute),u=e.u,u_se=e.se_u)
    return obs


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=["run","analyze","holdout"])
    parser.add_argument("--binary",default="/tmp/ym-band-current-20261129")
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--save",action="store_true")
    args=parser.parse_args()
    if args.operation=="run":
        run(args.binary,args.workers)
    elif args.operation=="holdout":
        outcome=holdout()
        if args.save:
            (DATA/"holdout.json").write_text(json.dumps(outcome,indent=2)+"\n")
        print(json.dumps(outcome,indent=2))
    else:
        summary=analyze()
        if args.save:
            (DATA/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        for k,row in summary["full"].items():
            print("Width",k,{name:(row[name]["value"],row[name]["se"]) for name in ("A","D","B","A_rem","F")})
            print("Standalone relative and joint lower",row["post_relative"],row["post_relative_lower95"])
            print("Residual, its joint lower and combined relative lower",
                  row["residual_bound"],row["residual_lower_joint95"],row["pre_combined_relative_lower95"])
