"""Compare reflected Wilson scalar covariances on two matched four-dimensional boxes."""
import argparse
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
OUT=HERE/"mixed_paired_refined_reflection_data"
SLOPE=11/(3*math.pi**2)
TARGET=(.305/(96*SLOPE))**2


def generate(binary,workers,confirm=False):
    def one(i):
        dst=OUT/(("confirm" if confirm else "chain")+f"{i:02d}.txt")
        if not dst.exists():
            args=[12,i,384 if i<6 else 768,96,16,2.510363]
            if confirm:
                args[2]=1024
                args.append("confirm")
            raw=subprocess.check_output([binary,*map(str,args)])
            if raw.count(b"\n")!=481:raise ValueError("incomplete fine Wilson chain")
            part=dst.with_suffix(".partial");part.write_bytes(raw);part.replace(dst)
        print(dst.name,flush=True)
    with ThreadPoolExecutor(workers) as pool:list(pool.map(one,range(8 if confirm else 12)))


def load(confirm=False):
    ar=[]
    for i in range(8 if confirm else 12):
        a=np.loadtxt(OUT/(("confirm" if confirm else "chain")+f"{i:02d}.txt")).reshape(96,5,12)
        assert np.all(a[:,:,0]==i) and np.all(a[:,:,1]==np.arange(96)[:,None])
        assert np.all(a[:,:,2]==[1,2,4,8,16])
        if confirm:
            assert np.all(a[:,:,3]==a[:,:1,3]) and set(a[:,0,3])==set(range(6))
        else:
            assert np.all(a[:,:,3]==((i+np.arange(96))%6)[:,None])
        assert np.isfinite(a).all()
        ar.append(a[:,:,-8:])
    return np.asarray(ar)


def estimates(a):
    means=a.mean(axis=1)
    per=means[:,-1,:2].mean(axis=1)
    n=len(per);mu_sq=(per.sum()**2-per@per)/(n*(n-1))
    out={"mean":.6+per.mean()}
    for k,depth in enumerate((1,2,4,8,16)):
        left,right=means[:,k,0],means[:,k,1]
        own_product=(left.sum()*right.sum()-left@right)/(n*(n-1))
        out[f"mean_shift{depth}_vs16"]=(left.mean()+right.mean())/2-per.mean()
        for name,j in (("site",2),("block",4),("wall",6)):
            out[f"{name}_cov{depth}"]=means[:,k,j+1].mean()-mu_sq
            out[f"{name}_var{depth}"]=means[:,k,j].mean()-mu_sq
            # A secondary check: cancel arbitrary per-arm offsets within each
            # depth before comparing the different equilibrium projections.
            out[f"{name}_arm_centered_cov{depth}"]=means[:,k,j+1].mean()-own_product
    return out


def jack(a):
    full=estimates(a); n=len(a)
    rest=[estimates(np.delete(a,i,axis=0)) for i in range(n)]
    out={}
    for k,v in full.items():
        se=np.std([x[k] for x in rest])*math.sqrt(n-1)
        out[k]=dict(value=float(v),se=float(se),working95=[float(v-t.ppf(.975,n-1)*se),float(v+t.ppf(.975,n-1)*se)])
    return out


def analyze():
    a=load(); data={k:jack(q) for k,q in
        (("full",a),("cold",a[::2]),("hot",a[1::2]),("short_burn",a[:6]),("long_burn",a[6:]),
         ("first",a[:,:48]),("second",a[:,48:]))}
    coarse=json.loads((HERE/"mixed_paired_cover_probe_data/results.json").read_text())["all"]
    comparison={}
    for channel in ("site","block","wall"):
        c=coarse["wall_cov8" if channel=="wall" else "local_cov8"]
        f=data["full"][channel+"_cov16"]
        delta=12**8*f["value"]-6**8*c["estimate"]
        se=math.hypot(12**8*f["se"],6**8*c["se"])
        comparison[channel]=dict(coarse_scaled=6**8*c["estimate"],coarse_se=6**8*c["se"],
                                 fine_scaled=12**8*f["value"],fine_se=12**8*f["se"],
                                 difference=delta,difference_se=se)
    data["scaled_comparison"]=comparison;data["criterion_squared"]=TARGET
    (OUT/"analysis.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    for k in ("mean","site_cov16","block_cov16","wall_cov16"):print(k,data["full"][k])
    print("coarse/fine",comparison)


def analyze_confirmation():
    a=load(True)
    out={k:jack(v) for k,v in (("full",a),("hot",a[1::2]),("cold",a[::2]),("early",a[:,:48]),("late",a[:,48:]))}
    (OUT/"confirmation.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    for key in ("mean","mean_shift1_vs16","site_cov16","block_cov16","wall_cov16","wall_arm_centered_cov16"):
        print(key,out["full"][key])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate",action="store_true");p.add_argument("--binary",default="/tmp/ym-refined-reflection")
    p.add_argument("--workers",type=int,default=12)
    p.add_argument("--confirm",action="store_true")
    args=p.parse_args()
    if args.generate:generate(args.binary,args.workers,args.confirm)
    if args.confirm:analyze_confirmation()
    else:analyze()
