"""Same-path six-class spatial-link conditional integrals in the inner Wilson band."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import gzip
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.special import ive
from scalar import mixed_band_checkerboard as previous
from scalar.mixed_slice_measure import Estimator

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"mixed_band_spatial_hit_data"
EXE="/tmp/ym-band-spatial-hit-20261129"
NAMES="F2 norm2 mean_cond_var spread mean_projected2 sym2 sym_mean time_spatial_diff2 zt_zs Zt2 Zs2 time_gain var_0 var_1 var_2 var_3 var_4 var_5 norm2_transverse_sum norm2_K2_sum".split()
JOBS=[(b,c,i)for i in range(previous.CHAINS)for b in previous.BATCH for c in range(3)]


def run(folder,binary,workers):
    if not 1<=workers<=6:raise ValueError("one to six workers")
    folder.mkdir(parents=True,exist_ok=False)
    for b in previous.BATCH:(folder/b).mkdir()
    (folder/"design.json").write_text(json.dumps(dict(L=6,N=6,beta=2.510363,k=2,
        primary="six spatial conditional means, direction and transverse parity, both inner shells",
        file_columns=NAMES,parameters={str(j):previous.params(*j)for j in JOBS},
        time_weights=[0,1,0],tag_seed_mask=previous.LABEL_MASK),indent=2)+"\n")
    subprocess.run([binary,"--check"],check=True)
    def one(job):
        p=subprocess.run([binary,*map(str,previous.params(*job))],capture_output=True,check=True)
        if len(p.stdout.splitlines())!=previous.SWEEPS//(previous.STRIDE*previous.BLOCK)+2:
            raise ValueError("incomplete chain")
        previous.path(folder,*job).write_bytes(gzip.compress(p.stdout,compresslevel=4,mtime=0))
        return job
    t=monotonic()
    with ThreadPoolExecutor(max_workers=workers)as ex:
        for done in as_completed([ex.submit(one,j)for j in JOBS]):print(done.result(),flush=True)
    (folder/"runtime.txt").write_text(f"{monotonic()-t:.2f} seconds\n")


def analyze(folder):
    ratio=json.loads((ROOT/"mixed_wilson_measure_data/refine-t6.json").read_text())
    cl=[[] for _ in range(3)];err=np.zeros(2)
    for b,c,i in JOBS:
        orig=previous.read(previous.DATA,b,c,i)
        with gzip.open(previous.path(previous.DATA/"norm",b,c,i),"rt") as f:oldnorm=np.loadtxt(f)
        with gzip.open(previous.path(folder,b,c,i),"rt") as f:
            kv=f.readline().split()[1:];assert dict(zip(kv[::2],kv[1::2]))==orig["meta"]
            assert f.readline().split()[2:]==NAMES
            tab=np.loadtxt(f,ndmin=2)
        assert tab.shape==(len(oldnorm),1+len(NAMES)) and np.isfinite(tab).all()
        np.testing.assert_array_equal(tab[:,0],oldnorm[:,0])
        m=tab[:,1:];err=np.maximum(err,np.max(np.abs(m[:,:2]-oldnorm[:,1:3]),axis=0))
        if np.any(err>2e-13):raise ValueError("trajectory/gradient mismatch")
        np.testing.assert_allclose(m[:,4],m[:,5]+m[:,3],atol=3e-14,rtol=0)
        np.testing.assert_allclose(m[:,2],m[:,12:18].mean(axis=1),atol=3e-14,rtol=0)
        assert np.all(m[:,18]<=2*m[:,1]+1e-13)and np.all(m[:,19]<=m[:,18]+1e-13)and np.all(m[:,19]>=0)
        prior=orig["m"][:,0,:]
        np.testing.assert_allclose(m[:,11],.5*(prior[:,2]+prior[:,3])+prior[:,4],atol=3e-14,rtol=0)
        orig["m"]=m[:,None,:];cl[c].append(orig)
    eye=np.eye(len(NAMES));raw,norm,within,spread=eye[:4];gain=within+spread
    beta=2.510363;x=6*beta;R=ive(2,x)/ive(1,x);tau=R/x;c=1-3*tau-R*R
    def summarize(est,half=False):
        lin=lambda q:est.linear(0,q)
        def quot(n,d):
            a=lin(n)["value"];b=lin(d)["value"];r=a/b
            return dict(value=r,se=lin((n-r*d)/b)["se"])
        out=dict(raw=lin(raw),norm=lin(norm),gain=lin(gain),D=lin(raw-gain),direct_D=lin(eye[5]),
                 closure=lin(raw-gain-eye[5]),mean=lin(eye[6]),within=lin(within),spread=lin(spread),
                 mean_class_square=lin(eye[4]),class_variances=[lin(q) for q in eye[12:18]])
        if half:return out
        common=beta*beta*c*norm/3
        angular=common+beta*beta*(tau-c)*eye[18]/6
        staple=common+beta*beta*(tau-c)*eye[19]/6
        combined=.5*(gain+eye[11])+.25*eye[7]
        a,d=lin(within)["value"],lin(spread)["value"]
        lam=a/(a-d)
        hit_gain=lambda f:(2*f-f*f)*within+f*f*spread
        all_links_direct=-5*raw+6*eye[5]+30*eye[10]
        out.update(percent=quot(100*gain,raw),factor=quot(raw,raw-gain),gain_per_norm=quot(gain,norm),
                   transverse_fraction=quot(eye[18],2*norm),K2_fraction=quot(eye[19],2*norm),
                   bound_scalar=lin(common),bound_angular=lin(angular),bound_K2=lin(staple),
                   angular_fraction_within=quot(angular,within),K2_fraction_within=quot(staple,within),
                   time_gain=lin(eye[11]),space_minus_time=lin(gain-eye[11]),
                   equal_space_time_gain=lin(combined),equal_space_time_percent=quot(100*combined,raw),
                   all_single_links=lin(hit_gain(6)),all_single_links_pct=quot(100*hit_gain(6),raw),
                   all_single_links_direct_D=lin(all_links_direct),
                   all_single_links_closure=lin(raw-hit_gain(6)-all_links_direct),
                   optimal_lam=lam,optimal_lam_se=lin((-d*within+a*spread)/(a-d)**2)["se"],
                   optimal_gain=lin(hit_gain(lam)),optimal_pct=quot(100*hit_gain(lam),raw),
                   direction_norm_closure=lin(within-spread-eye[10]))
        return out
    ev=Estimator(6,cl,ratio)
    def select(pred):return Estimator(6,[[ch for ch in cs if pred(ch)]for cs in cl],ratio)
    half=[[{**ch,"m":ch["m"][len(ch["m"])//2:]-ch["m"][:len(ch["m"])//2]}for ch in cs]for cs in cl]
    batches={b:summarize(select(lambda ch:ch["batch"]==b))for b in previous.BATCH}
    cf={}
    for train,test in (("a","b"),("b","a")):
        lam=batches[train]["optimal_lam"];e=select(lambda ch:ch["batch"]==test)
        g=(2*lam-lam*lam)*within+lam*lam*spread
        cf[f"{train}_to_{test}"]=dict(lam=lam,gain=e.linear(0,g),D=e.linear(0,raw-g))
    return dict(L=6,N=6,beta=beta,chains=len(JOBS),measurements=len(JOBS)*previous.SWEEPS//previous.STRIDE,
                blocks=len(JOBS)*previous.SWEEPS//(previous.STRIDE*previous.BLOCK),df=ev.df,weights=ev.w.tolist(),
                max_abs_replay_error=err.tolist(),A=float(R),tau=float(tau),endpoint_radial=float(c),
                base_bound_coef=float(beta**2*c/3),all=summarize(ev),
                batches=batches,crossfit=cf,
                starts={s:summarize(select(lambda ch:int(ch["meta"]["hot"])==flag))for flag,s in ((0,"cold"),(1,"hot"))},
                second_minus_first=summarize(Estimator(6,half,ratio),True))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cmd",choices=("run","analyze"));p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--binary",default=EXE);p.add_argument("--workers",type=int,default=6);p.add_argument("--save",action="store_true")
    args=p.parse_args()
    if args.cmd=="run":run(args.data,args.binary,args.workers)
    else:
        ans=analyze(args.data)
        if args.save:(args.data/"summary.json").write_text(json.dumps(ans,indent=2)+"\n")
        for key,r in ans["all"].items():
            if isinstance(r,dict):print(key,r["value"],r["se"])
