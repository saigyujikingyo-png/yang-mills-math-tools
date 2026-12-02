"""Paired first local opening at the short and long ordinary Wilson endpoints."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess

import numpy as np
from scipy.stats import t

try:
    from .mixed_paired_cold_absolute_run import DIR
except ImportError:
    from mixed_paired_cold_absolute_run import DIR


def destination(n,c):
    return DIR/f"site_{n}_{c}.csv"


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def execute(job):
        n,c=job
        if destination(n,c).exists():raise FileExistsError(destination(n,c))
        raw=subprocess.check_output([binary,str(n),str(c)])
        if len(raw.splitlines())!=81:raise ValueError("incomplete chain")
        destination(n,c).write_bytes(raw)
    jobs=[(n,c) for c in range(8) for n in (6,12)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(execute,jobs))


def read(n,c):
    a=np.loadtxt(destination(n,c),delimiter=",",skiprows=1)
    assert a.shape==(80,9)
    assert np.all(a[:,0]==n) and np.all(a[:,1]==c) and np.all(a[:,2]==c%2)
    assert np.array_equal(a[:,3],np.arange(80))
    return a[:,4:]


def endpoints(short,long):
    x=short[:,:,0].mean(axis=1)
    count=len(x)
    ds=(x.sum()**2-x@x)/(count*(count-1))
    dl=long[:,:,2].mean()
    od=long[:,:,4].mean()
    d0=.00003224
    lipschitz=abs(np.log(dl/d0))/4
    return {"short_first":ds,"long_first":dl,"log_p_first_term":np.log(ds)-np.log(dl),
            "short_mean_phi":x.mean(),"long_mean_phi":long[:,:,0].mean(),
            "long_overlap_d0":od,
            "long_overlap_lower":max(od-lipschitz,od*min(1,d0/dl)),
            "long_overlap_upper":min(od+lipschitz,od*max(1,d0/dl)),
            "long_chi_overlap_floor":1/(1+long[:,:,3].mean()/dl**2)}


def statistics(short,long):
    full=endpoints(short,long)
    n=len(short)
    short_loo=[endpoints(np.delete(short,i,axis=0),long) for i in range(n)]
    long_loo=[endpoints(short,np.delete(long,i,axis=0)) for i in range(n)]
    result={}
    for name,value in full.items():
        se_short=np.std([x[name] for x in short_loo])*np.sqrt(n-1)
        se_long=np.std([x[name] for x in long_loo])*np.sqrt(n-1)
        se=np.hypot(se_short,se_long)
        width=t.ppf(.975,n-1)*se
        result[name]=dict(estimate=value,se=se,low=value-width,high=value+width)
    return result


def main():
    opts=argparse.ArgumentParser()
    opts.add_argument("--run")
    opts.add_argument("--workers",type=int,default=7,choices=range(1,9))
    args=opts.parse_args()
    if args.run:run(args.run,args.workers)
    short,long=[np.stack([read(n,i) for i in range(8)]) for n in (6,12)]
    views={"all":(short,long),"cold":(short[::2],long[::2]),"hot":(short[1::2],long[1::2]),
           "first":(short[:,:40],long[:,:40]),"last":(short[:,40:],long[:,40:])}
    result={g:statistics(*v) for g,v in views.items()}
    (DIR/"site_matched.json").write_text(json.dumps(result,indent=2)+"\n")
    for name,item in result["all"].items():
        print(name,item)
    for g in ("cold","hot","first","last"):
        print(g,result[g]["log_p_first_term"])


if __name__=="__main__":
    main()
