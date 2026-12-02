"""Preregistered paired long-wave center-force and raw-center Wilson band experiment."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student
from scalar.mixed_slice_measure import Estimator


ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_band_smooth_data"
BATCHES={"a":(89352064012,2048),"b":(93870415064,4096)}
CHAINS,COUNT,STRIDE,BLOCK=8,65536,8,16
TYPES=("raw","normal_smooth","normal_smooth_low")
EYE=np.eye(31)


def settings(batch,seam,i):
    base,warm=BATCHES[batch]
    return seam,warm,COUNT,STRIDE,BLOCK,base+20000018*seam+104729*i


def filename(folder,batch,seam,i):
    return folder/batch/f"seam{seam}-chain{i}.csv.gz"


def run(folder,binary,workers):
    if not 1<=workers<=6:raise ValueError("use one to six workers")
    folder.mkdir(parents=True,exist_ok=False)
    for b in BATCHES:(folder/b).mkdir()
    subprocess.run([binary,"--check"],check=True)
    def one(job):
        cfg=settings(*job);t=monotonic()
        p=subprocess.run([binary,*map(str,cfg)],capture_output=True,check=True)
        if len(p.stdout.splitlines())!=COUNT//(STRIDE*BLOCK)+1:raise ValueError("incomplete chain")
        path=filename(folder,*job)
        path.write_bytes(gzip.compress(p.stdout,compresslevel=4,mtime=0))
        return job,monotonic()-t
    st=monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs=[(b,c,i) for i in range(CHAINS) for b in BATCHES for c in range(3)]
        for future in as_completed([pool.submit(one,j) for j in jobs]):
            j,t=future.result();print(j,f"{t:.1f}s elapsed {monotonic()-st:.1f}s",flush=True)
    (folder/"runtime.txt").write_text(f"{workers} workers, {monotonic()-st:.2f}s\n")


def read(folder,b,c,i):
    path=filename(folder,b,c,i)
    with gzip.open(path,"rt") as f:
        meta=f.readline().split()[1:];meta=dict(zip(meta[::2],meta[1::2]))
        data=np.loadtxt(f,ndmin=2)
    par=dict(zip(("seam","warm","count","stride","block","seed"),settings(b,c,i)))
    assert all(float(meta[k])==v for k,v in {**par,"L":6,"N":6,"beta":2.510363,"hot":i%2}.items())
    assert data.shape==(COUNT//(STRIDE*BLOCK),32) and np.all(np.isfinite(data))
    np.testing.assert_array_equal(data[:,0],STRIDE*BLOCK*np.arange(1,len(data)+1))
    a=data[:,1:]
    for j in (0,9,18):
        assert np.all(a[:,j+4]**2<=a[:,j+3]*a[:,j+5]+1e-14)
        assert np.all(a[:,j+8]>=0)
        if c!=1:assert np.max(np.abs(a[:,j]))<1e-14
    return dict(meta=meta,batch=b,m=a[:,None,:])


def coeff(j,k):
    w=0. if k==1 else .16
    offset=9*j
    return dict(A=EYE[offset],D=EYE[offset+3]+2*w*EYE[offset+4]+w*w*EYE[offset+5],
                F=EYE[offset+1]+w*EYE[offset+2],Q=EYE[offset+5+k],hh=EYE[offset+8])


def analyze(folder):
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    eta=json.loads((ROOT/"mixed_slice_smearing_data/frozen6.json").read_text())["coefficients"]["ape"]["eta"]
    classes=[[read(folder,b,c,i) for b in BATCHES for i in range(CHAINS)]for c in range(3)]
    allseeds={int(ch["meta"]["seed"]) for group in classes for ch in group}
    old=json.loads((ROOT/"mixed_band_current_data/summary.json").read_text())
    external={int(ch["seed"])for p in ratio["paths"] for ch in p["per_chain"]}|set(old["seeds"])
    assert len(allseeds)==3*len(BATCHES)*CHAINS and not(allseeds & external)
    def project(est,kind,k):
        j=TYPES.index(kind);co=coeff(j,k);lo=27+2*(k-1)
        combos={**co,"rem":co["A"]-eta*co["Q"],"B":eta*EYE[lo]-.5*eta**2*EYE[lo+1]}
        ans={key:est.linear(0,g) for key,g in combos.items()}
        val=lambda name:ans[name]["value"]
        # Statistical working lower bounds for the preregistered k=2 low-mode endpoint.
        # A positive u is required only for point ratios. Its uncertainty is propagated with an upper bound.
        d=val("D");h=val("hh");u=est.u
        ans["post"]=val("A")**2/d;ans["post_relative"]=ans["post"]/u
        ans["residual"]=val("rem")**2/d
        ans["combined"]=val("B")+ans["residual"];ans["D_per_h2"]=d/h
        scaled=d/h
        ans["D_per_h2_se"]=est.linear(0,(co["D"]-scaled*co["hh"])/h)["se"]
        if j:
            raw_co=coeff(0,k)
            raw_d=est.linear(0,raw_co["D"])["value"]
            raw_h=est.linear(0,raw_co["hh"])["value"]
            raw_a=est.linear(0,raw_co["A"])["value"]
            raw_scaled=raw_d/raw_h
            deriv=(co["D"]-scaled*co["hh"])/h-(raw_co["D"]-raw_scaled*raw_co["hh"])/raw_h
            ans["scaled_D_minus_raw"]=scaled-raw_scaled
            ans["scaled_D_minus_raw_se"]=est.linear(0,deriv)["se"]
            derivative=(2*val("A")/d*co["A"]-(val("A")/d)**2*co["D"]
                        -2*raw_a/raw_d*raw_co["A"]+(raw_a/raw_d)**2*raw_co["D"])
            ans["post_minus_raw"]=ans["post"]-raw_a*raw_a/raw_d
            ans["post_minus_raw_delta_se"]=est.linear(0,derivative)["se"]
        def lower_abs(name,tail):
            q=ans[name];return max(0.,abs(q["value"])-student.ppf(1-tail/2,est.df)*q["se"])
        tail=.05/3
        joint=student.ppf(1-tail,est.df)
        ans["post_lower95"]=lower_abs("A",tail)**2/(d+joint*ans["D"]["se"])/(u+joint*est.se_u)
        tail=.05/4;joint=student.ppf(1-tail,est.df)
        ans["res_lower95"]=lower_abs("rem",tail)**2/(d+joint*ans["D"]["se"])
        abs_lower=max(0.,val("B")-joint*ans["B"]["se"]+ans["res_lower95"])
        ans["combined_relative_lower95"]=abs_lower/(u+joint*est.se_u+abs_lower)
        if j:
            for key in ("A","D"):
                ans[key+"_minus_raw"]=est.linear(0,co[key]-coeff(0,k)[key])
        return ans
    e=Estimator(6,classes,ratio)
    full={kind:{k:project(e,kind,k) for k in (1,2)}for kind in TYPES}
    def subgroup(predicate,halfdiff=False):
        selected=[[{**ch,"m":ch["m"][len(ch["m"])//2:]-ch["m"][:len(ch["m"])//2]}
                    if halfdiff else ch for ch in group if predicate(ch)]for group in classes]
        s=Estimator(6,selected,ratio)
        return {typ:{k:{key:s.linear(0,vec) for key,vec in {
                    "A":coeff(i,k)["A"],"rem":coeff(i,k)["A"]-eta*coeff(i,k)["Q"]}.items()}
                         for k in (1,2)}for i,typ in enumerate(TYPES)}
    return dict(beta=2.510363,L=6,N=6,eta=eta,u=e.u,u_se=e.se_u,df=e.df,weights=e.w.tolist(),
                total_chains=len(allseeds),sweeps=len(allseeds)*COUNT,
                total_blocks=len(allseeds)*COUNT//(STRIDE*BLOCK),full=full,
                by_batch={b:subgroup(lambda ch:ch["batch"]==b)for b in BATCHES},
                by_start={name:subgroup(lambda ch:int(ch["meta"]["hot"])==flag)
                          for flag,name in ((0,"cold"),(1,"hot"))},
                second_minus_first=subgroup(lambda ch:True,True),seeds=sorted(allseeds))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=("run","analyze"));p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--binary",default="/tmp/ym-band-smooth-20261129")
    p.add_argument("--workers",type=int,default=6);p.add_argument("--save",action="store_true")
    a=p.parse_args()
    if a.command=="run":run(a.data,a.binary,a.workers)
    else:
        h=analyze(a.data)
        if a.save:(a.data/"summary.json").write_text(json.dumps(h,indent=2)+"\n")
        print("endpoint u, se, df",h["u"],h["u_se"],h["df"])
        for name,q in h["full"].items():
            for k,r in q.items():
                print(name,k,{z:(r[z]["value"],r[z]["se"])for z in ("A","D","rem","F","B")},
                      "post/residual/relative lower",r["post"],r["residual"],r["post_lower95"])
