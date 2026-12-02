"""New independent fine chains with all twelve time origins for a fixed coarse scalar."""
import argparse
import gzip
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import t

from mixed_paired_endpoint_measure import error_bars, independent_product
from mixed_paired_endpoint_measure_run import OUT
from mixed_paired_endpoint_scalar import features, fit, read_short

COUNT=256
CHAINS=16


def path(i,copies=1):
    prefix="fine_confirm" if copies==1 else "fine_long_confirm"
    return OUT/f"{prefix}_{i:02d}.txt.gz"


def read(i,copies=1):
    count=COUNT if copies==1 else 192
    a=np.loadtxt(path(i,copies))
    assert a.shape==(count,8) and np.array_equal(a[:,0],np.arange(count)) and np.isfinite(a).all()
    assert np.all(a[:,4]>=a[:,2]**2-1e-13) and np.all(a[:,7]>=a[:,5]**2-1e-13)
    return a


def generate(binary,workers,copies=1):
    def one(i):
        dst=path(i,copies)
        if not dst.exists():
            if copies==1: warm,count,stride=(768 if i%4<2 else 1280),COUNT,5
            else: warm,count,stride=(1024 if i%4<2 else 1536),192,6
            raw=subprocess.check_output([binary,*map(str,[i,warm,count,stride,copies])])
            assert raw.count(b"\n")==count+1
            part=dst.with_suffix(".part")
            part.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            part.replace(dst)
        read(i,copies)
        print(dst.name,flush=True)
    with ThreadPoolExecutor(workers) as pool:list(pool.map(one,range(CHAINS)))


def signed_confirmation():
    coarse,_=read_short("cold6");fine,_=read_short("cold12")
    c=fit(coarse,6)["smeared spatial plaquette"]
    sd=features(fine)["smeared spatial plaquette"].std()
    short=np.stack([read(i) for i in range(CHAINS)])
    long=np.stack([read(i,2) for i in range(CHAINS)])
    def group(s,l):
        sh=s.mean(1);lg=l.mean(1)
        def calc(S,L):
            d=S.mean(0)-L.mean(0)
            part=96*c*d[2]/sd
            total=96*12**4*d[1]
            return dict(signed=part,D=total,unresolved=total-part,delta_x=d[2]/sd,
                        short_F=S[:,1].mean()+.62,long_F=L[:,1].mean()+.62)
        d1=[calc(np.delete(sh,i,axis=0),lg) for i in range(len(sh))]
        d2=[calc(sh,np.delete(lg,i,axis=0)) for i in range(len(lg))]
        return error_bars(calc(sh,lg),[d1,d2])
    result={"main":group(short,long)}
    ids=np.arange(CHAINS)
    for key,mask in [("hot",ids%2==1),("cold",ids%2==0),("shorter_burn",ids%4<2),("longer_burn",ids%4>=2)]:
        result[key]=group(short[mask],long[mask])
    for key,early in [("early",True),("late",False)]:
        s=short[:,:short.shape[1]//2] if early else short[:,short.shape[1]//2:]
        l=long[:,:long.shape[1]//2] if early else long[:,long.shape[1]//2:]
        result[key]=group(s,l)
    (OUT/"fine_all_origins_pressure.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("matched confirmation",result["main"],flush=True)


def analyze():
    coarse,_=read_short("cold6")
    fine,_=read_short("cold12")
    coef=fit(coarse,6)
    scales={k:x.std() for k,x in features(fine).items()}
    a=np.stack([read(i) for i in range(CHAINS)])
    def evaluate(z):
        F=z[:,1]
        out={}
        for k,j in [("smeared spatial plaquette",2),("spatial plaquette",5)]:
            X,FX,XX=z[:,j],z[:,j+1],z[:,j+2]
            gamma=12**4*(FX.mean()-independent_product(F,X))/scales[k]
            var=(XX.mean()-independent_product(X,X))/scales[k]**2
            out[k+" gamma"]=gamma
            out[k+" variance"]=var
            out[k+" frozen gain"]=2*coef[k]*gamma-coef[k]**2*var
        return out
    def report(z):
        z=z.mean(1)
        n=len(z)
        result=error_bars(evaluate(z),[[evaluate(z[np.arange(n)!=i]) for i in range(n)]])
        # Bonferroni two one-sided 97.5% working bounds for a positive covariance and upper variance.
        for k in scales:
            g=result[k+" gamma"];v=result[k+" variance"]
            lo=g["value"]-t.ppf(.975,n-1)*g["se"]
            hi=v["value"]+t.ppf(.975,n-1)*v["se"]
            if hi<=0:raise ValueError("nonpositive upper variance")
            result[k+" squared projection lower95"]=max(0,lo)**2/hi
        return result
    results=dict(main=report(a),early=report(a[:,:COUNT//2]),late=report(a[:,COUNT//2:]),
                 hot=report(a[1::2]),cold=report(a[::2]),
                 shorter_burn=report(a[np.arange(CHAINS)%4<2]),longer_burn=report(a[np.arange(CHAINS)%4>=2]))
    (OUT/"fine_scalar_confirmation.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print(results["main"],flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--binary");ap.add_argument("--workers",type=int,default=12);ap.add_argument("--analyze",action="store_true")
    ap.add_argument("--long",action="store_true")
    args=ap.parse_args()
    if args.binary: generate(args.binary,args.workers,2 if args.long else 1)
    if args.analyze:
        if args.long: signed_confirmation()
        else: analyze()
