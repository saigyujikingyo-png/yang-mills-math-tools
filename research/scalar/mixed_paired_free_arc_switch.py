"""Read the signed seam weights, keeping conditional switch probabilities in log space."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.special import iv, logsumexp


BETA=2.299188
V=12**3
LN10=np.log(10.)
DIR=Path(os.environ.get("YM_FREE_ARC_SWITCH_DIR",
                        Path(__file__).with_name("mixed_paired_free_arc_switch_data")))


def path(i):
    return DIR/f"pair_{i}.csv.gz"


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def one(i):
        destination=path(i)
        if destination.exists():
            raise FileExistsError(destination)
        raw=subprocess.check_output([binary,str(i)])
        if len(raw.splitlines())!=193:
            raise ValueError("incomplete D pair")
        destination.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one,[0,4,1,5,2,6,3,7]))
    print(f"8 independent D pairs finished in {time.monotonic()-start:.1f}s",flush=True)


def read():
    records=[]
    for i in range(8):
        with gzip.open(path(i),"rt") as f:
            x=np.loadtxt(f,delimiter=",",skiprows=1)
        assert x.shape==(192,17) and np.all(x[:,0]==i) and np.array_equal(x[:,1],np.arange(192))
        records.append(x[:,2:])
    return np.stack(records)


def logmean(x):
    return float((logsumexp(x)-np.log(x.size))/LN10)


def compressed(logp):
    total=logsumexp(logp)
    weights=np.exp(logp-total)
    logged=logp/LN10
    flat=logp.ravel()
    max_index=int(np.argmax(flat))
    log_tail=(logsumexp(np.delete(flat,max_index))-total)/LN10
    chain_logmean=[logmean(row) for row in logp]
    statistic={"log10_sample_mean":logmean(logp),"median_log10":float(np.median(logged)),
               "quantiles_log10":np.quantile(logged,[0,.01,.25,.5,.75,.99,1]).tolist(),
               "bounded_above_0":bool(np.all(logp<=0)),"max_record_share":float(weights.max()),
               "log10_all_other_records_share":float(log_tail),
               "effective_number_of_contributing_records":float(1/np.square(weights).sum()),
               "max_pair_share":float(weights.sum(axis=1).max()),
               "log10_by_pair":chain_logmean}
    for name,data in {"A":logp[:4],"B":logp[4:],"first":logp[:,:96],"last":logp[:,96:],
                      "circle_cold":logp[[0,1,4,5]],"circle_hot":logp[[2,3,6,7]],
                      "arc_cold":logp[::2],"arc_hot":logp[1::2]}.items():
        statistic["log10_"+name]=logmean(data)
    maximum=np.unravel_index(np.argmax(logp),logp.shape)
    statistic["max_pair_record"]=[int(i) for i in maximum]
    return statistic


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--run")
    parser.add_argument("--workers",type=int,default=6,choices=range(1,7))
    opts=parser.parse_args()
    if opts.run:run(opts.run,opts.workers)
    a=read()
    result={"D_plane_mean":float(a[:,:,0].mean()/(3*V))}
    for k,key in enumerate(("haar","tree","aligned")):
        start=3+4*k
        logit=BETA*(a[:,:,start]-a[:,:,0])
        logp=-np.logaddexp(0.,-logit)
        components=a[:,:,start+1:start+3]-a[:,:,1:3]
        color=-np.logaddexp(0.,-components)
        collapsed=np.logaddexp(color[:,:,0],color[:,:,1])-np.log(2)
        out={"N_plane_mean":float(a[:,:,start].mean()/(3*V)),
             "end_agreement":float(a[:,:,start+3].mean()),"raw":compressed(logp),
             "checker":compressed(collapsed),"ever_raw_half":int(np.sum(logit>=0)),
             "ever_checker_half":int(np.sum(components>=0))}
        result[key]=out
        for typ in ("raw","checker"):
            v=out[typ]
            print(key,typ,"log10 mean",v["log10_sample_mean"],"median",v["median_log10"],
                  "max share",v["max_record_share"],"effective records",v["effective_number_of_contributing_records"])
        print(key,"D, N, endpoint",result["D_plane_mean"],out["N_plane_mean"],out["end_agreement"])
    logz=np.log(2*iv(1,6*BETA)/(6*BETA))
    result["deterministic_log10_checker_lower"]=float(-np.logaddexp(0,V*.5*logz)/LN10)
    result["deterministic_log10_raw_lower"]=float(-np.logaddexp(0,6*BETA*V)/LN10)
    (DIR/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    here=Path(__file__).parent
    files=[path(i) for i in range(8)]+[Path(__file__),here/"mixed_paired_free_arc_switch.cpp",
        here/"mixed_paired_sewn.cpp",here.parent/"slabs/heatbath.cpp",DIR/"results.json"]
    if (DIR/"design.md").exists():files.append(DIR/"design.md")
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (DIR/"sha256.json").write_text(json.dumps(hashes,indent=2)+"\n")


if __name__=="__main__":
    main()
