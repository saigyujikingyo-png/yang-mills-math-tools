"""Paired checkerboard integration of the Wilson central force, fixed design."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_band_checkerboard_data"
BATCH={"a":(785410312606,2048),"b":(859730217342,4096)}
EXE="/tmp/ym-band-checkerboard-20261129"
CHAINS,SWEEPS,STRIDE,BLOCK=4,16384,8,16
COLUMNS="F2 var_lower_even var_both_even var_both_odd quarter_color_diff2 lower_even_mean2 both_even_mean2 both_odd_mean2 symmetric_mean2 raw_mean symmetric_mean var_lower_odd".split()
LABEL_MASK=0xee19a2b315cd67e3


def params(batch,seam,i):
    base,warm=BATCH[batch]
    return seam,warm,SWEEPS,STRIDE,BLOCK,base+20000018*seam+104729*i


def path(folder,batch,seam,i):
    return folder/batch/f"seam{seam}-chain{i}.csv.gz"


def run(folder,binary,workers):
    if not 1<=workers<=6:raise ValueError("use at most six workers")
    folder.mkdir(parents=True,exist_ok=False)
    for b in BATCH:(folder/b).mkdir()
    jobs=[(b,c,i) for i in range(CHAINS) for b in BATCH for c in range(3)]
    (folder/"design.json").write_text(json.dumps(dict(
        L=6,N=6,beta=2.510363,shift=2,alpha=.4,ape_iterations=4,side_weight=0,
        primary="equal average of the two conditional means, both time layers",
        columns=COLUMNS,conditional_variance=True,label_seed_mask=LABEL_MASK,
        parameter_order="seam warm count stride block seed".split(),
        parameters={str(j):params(*j) for j in jobs}),indent=2)+"\n")
    subprocess.run([binary,"--check"],check=True)
    def sample(job):
        binary_args=[binary,*map(str,params(*job))]
        p=subprocess.run(binary_args,check=True,capture_output=True)
        if len(p.stdout.splitlines())!=SWEEPS//(STRIDE*BLOCK)+2:
            raise ValueError("incomplete chain")
        path(folder,*job).write_bytes(gzip.compress(p.stdout,compresslevel=4,mtime=0))
        return job
    start=monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        fut=[pool.submit(sample,j) for j in jobs]
        for x in as_completed(fut):print(x.result(),f"{monotonic()-start:.1f}s",flush=True)
    (folder/"runtime.txt").write_text(f"{monotonic()-start:.2f} seconds for {len(jobs)} chains\n")


def read(folder,b,c,i):
    with gzip.open(path(folder,b,c,i),"rt") as f:
        kv=f.readline().split()[1:];meta=dict(zip(kv[::2],kv[1::2]))
        assert f.readline().split()[2:]==COLUMNS
        a=np.loadtxt(f,ndmin=2)
    actual=dict(zip(("seam","warm","count","stride","block","seed"),params(b,c,i)))
    assert all(float(meta[k])==v for k,v in {**actual,"L":6,"N":6,"beta":2.510363,"hot":i%2}.items())
    assert a.shape==(SWEEPS//(STRIDE*BLOCK),len(COLUMNS)+1) and np.isfinite(a).all()
    np.testing.assert_array_equal(a[:,0],np.arange(1,len(a)+1)*STRIDE*BLOCK)
    z=a[:,1:]
    assert z[:,:9].min()>=0 and np.all(z[:,2]>=z[:,1]) and np.all(z[:,3]>=z[:,11])
    np.testing.assert_allclose(z[:,8],.5*(z[:,6]+z[:,7])-z[:,4],atol=2e-14)
    return dict(meta=meta,batch=b,m=z[:,None,:])


def replay_norm(folder,binary,workers):
    """Non-destructive replay. Every F² block must match its original."""
    if not 1<=workers<=6:raise ValueError("use at most six workers")
    target=folder/"norm"
    target.mkdir(exist_ok=False)
    for b in BATCH:(target/b).mkdir()
    def one(job):
        p=subprocess.run([binary,*map(str,params(*job)),"--norm"],check=True,capture_output=True)
        if len(p.stdout.splitlines())!=SWEEPS//(STRIDE*BLOCK)+2:raise ValueError("incomplete norm replay")
        path(target,*job).write_bytes(gzip.compress(p.stdout,compresslevel=4,mtime=0))
        return job
    start=monotonic()
    jobs=[(b,c,i) for i in range(CHAINS) for b in BATCH for c in range(3)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for done in as_completed([pool.submit(one,j) for j in jobs]):print(done.result(),flush=True)
    (target/"runtime.txt").write_text(f"{monotonic()-start:.2f} seconds\n")


def norm_summary(folder):
    from scipy.special import ive
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    classes=[[] for _ in range(3)]
    worst=0.
    for b in BATCH:
        for c in range(3):
            for i in range(CHAINS):
                orig=read(folder,b,c,i)
                with gzip.open(path(folder/"norm",b,c,i),"rt") as f:
                    meta=f.readline().split()[1:];assert dict(zip(meta[::2],meta[1::2]))==orig["meta"]
                    assert f.readline().split()==["#","sweep","F2","gradient_norm2"]
                    a=np.loadtxt(f,ndmin=2)
                assert np.all(a[:,2]>0.)
                np.testing.assert_array_equal(a[:,0],np.arange(1,len(a)+1)*STRIDE*BLOCK)
                err=np.max(np.abs(a[:,1]-orig["m"][:,0,0]))
                if err>2e-13:raise ValueError("different Wilson trajectory or labels")
                worst=max(float(err),worst)
                orig["m"]=np.concatenate((orig["m"],a[:,None,2:3]),axis=2)
                classes[c].append(orig)
    e=Estimator(6,classes,ratio);unit=np.eye(13);norm=unit[-1];expr=e.linear(0,norm)
    beta=2.510363;k=6*beta
    coef=(ive(2,k)/ive(1,k))**2/540
    gain={"lower_even":unit[1],"both_even":unit[2],"symmetric":.5*(unit[2]+unit[3])+unit[4]}
    ans={}
    for name,x in gain.items():
        frac=e.linear(0,x)["value"]/expr["value"];se=e.linear(0,(x-frac*norm)/expr["value"])["se"]
        ans[name]=dict(gain_per_norm=frac,se=se,ratio_to_reference=frac/coef)
    return dict(norm2=expr,reference_coefficient=float(coef),reference_times_norm=e.linear(0,coef*norm),
                blockwise_F2_max_difference=worst,paired=ans)


def analyze(folder):
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    classes=[[read(folder,b,c,i) for b in BATCH for i in range(CHAINS)] for c in range(3)]
    seeds={int(ch["meta"]["seed"]) for cc in classes for ch in cc}
    archive=[ROOT/"mixed_band_current_data/summary.json",ROOT/"mixed_band_smooth_data/summary.json"]
    previous={int(x["seed"]) for p in ratio["paths"] for x in p["per_chain"]}
    for filename in archive:previous.update(json.loads(filename.read_text())["seeds"])
    assert len(seeds)==3*len(BATCH)*CHAINS and not(seeds&previous)
    assert not(seeds & {x^LABEL_MASK for x in seeds})
    unit=np.eye(len(COLUMNS));raw=unit[0]
    gain={
        "lower_even":unit[1],"both_even":unit[2],"both_odd":unit[3],
        "symmetric":.5*(unit[2]+unit[3])+unit[4],
    }
    direct={"lower_even":unit[5],"both_even":unit[6],"both_odd":unit[7],"symmetric":unit[8]}
    def calculate(est,halfdiff=False):
        value=lambda v:est.linear(0,v)
        d=value(raw)["value"]
        entries={}
        for tag,g in gain.items():
            row=dict(gain=value(g),D=value(raw-g),direct_D=value(direct[tag]),
                     closure=value(raw-g-direct[tag]))
            if not halfdiff:
                frac=row["gain"]["value"]/d
                row.update(fraction=frac,fraction_se=value((g-frac*raw)/d)["se"],
                           factor=1./(1.-frac))
                row["factor_se"]=row["fraction_se"]/(1.-frac)**2
            entries[tag]=row
        rv=dict(raw_D=value(raw),extra_color=value(unit[4]),raw_mean=value(unit[9]),
                    symmetric_mean=value(unit[10]),probes=entries)
        if not halfdiff:
            av=.5*(unit[2]+unit[3]);disc=unit[4]
            a,dd=value(av)["value"],value(disc)["value"]
            lam=a/(a-dd)
            gain_opt=2*lam*av-lam*lam*(av-disc)
            gain_opt_value=value(gain_opt)
            rv["optimal"]=dict(lam=lam,lam_se=value((-dd*av+a*disc)/(a-dd)**2)["se"],
                               gain=gain_opt_value,D=value(raw-gain_opt),
                               extra_over_symmetric=value(gain_opt-gain["symmetric"]))
        return rv
    est=Estimator(6,classes,ratio)
    halves=[[{**c,"m":c["m"][len(c["m"])//2:]-c["m"][:len(c["m"])//2]} for c in group] for group in classes]
    def subest(p):return Estimator(6,[[c for c in cs if p(c)] for cs in classes],ratio)
    batches={b:calculate(subest(lambda c:c["batch"]==b)) for b in BATCH}
    crossfit={}
    for train,test in (("a","b"),("b","a")):
        lam=batches[train]["optimal"]["lam"]
        test_est=subest(lambda c:c["batch"]==test)
        av=.5*(unit[2]+unit[3]);change=(2*lam-lam*lam)*av+lam*lam*unit[4]
        crossfit[f"{train}_to_{test}"]=dict(lam=lam,D=test_est.linear(0,raw-change),
            gain=test_est.linear(0,change),extra_over_symmetric=test_est.linear(0,change-gain["symmetric"]))
    return dict(chains=len(seeds),seeds=sorted(seeds),production_sweeps=len(seeds)*SWEEPS,
                measured=len(seeds)*SWEEPS//STRIDE,blocks=len(seeds)*SWEEPS//(STRIDE*BLOCK),
                weights=est.w.tolist(),df=est.df,all=calculate(est),
                batches=batches,crossfit=crossfit,
                starts={name:calculate(subest(lambda c:int(c["meta"]["hot"])==flag)) for flag,name in ((0,"cold"),(1,"hot"))},
                second_minus_first=calculate(Estimator(6,halves,ratio),True))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=("run","analyze","replay-norm","analyze-norm"));parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--binary",default=EXE);parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--save",action="store_true");args=parser.parse_args()
    if args.command=="run":run(args.data,args.binary,args.workers)
    elif args.command=="replay-norm":replay_norm(args.data,args.binary,args.workers)
    elif args.command=="analyze-norm":
        report=norm_summary(args.data)
        if args.save:(args.data/"norm"/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
        print(json.dumps(report,indent=2))
    else:
        report=analyze(args.data)
        if args.save:(args.data/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
        print("raw D",report["all"]["raw_D"])
        for tag,row in report["all"]["probes"].items():
            print(tag,{k:(row[k]["value"],row[k]["se"]) for k in ("gain","D","direct_D","closure")},
                  "fraction",row["fraction"],row["fraction_se"])
