"""Absolute upper bound on thermal purity from two commuting time-slice symmetries."""
import argparse
import gzip
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np

from mixed_paired_endpoint_measure import error_bars
from mixed_paired_endpoint_measure_run import DESIGN, HERE, training

OUT=HERE/"mixed_paired_endpoint_symmetries_data"
TARGETS={"cold6":(16,256,6), "hot6":(16,256,6), "cold12":(8,120,8)}


def path(tag,i):
    return OUT/f"{tag}_{i:02d}.txt.gz"


def read(tag,i):
    a=np.loadtxt(path(tag,i))
    _,count,_=TARGETS[tag]
    assert a.shape==(count,17) and np.isfinite(a).all() and np.array_equal(a[:,0],np.arange(count))
    assert np.all(np.abs(a[:,9:])<=np.sqrt(a[:,4:5]*a[:,5:6])+1e-12)
    return a


def generate(binary, workers):
    def one(job):
        tag,i=job
        m,beta,seed,*_=DESIGN[tag]
        _,count,stride=TARGETS[tag]
        burn=(768 if i%4<2 else 1280) if m==12 else (384 if i%4<2 else 768)
        dst=path(tag,i)
        if not dst.exists():
            raw=subprocess.check_output(list(map(str,[binary,m,i,burn,count,stride,beta,seed])))
            if raw.count(b"\n")!=count+1: raise ValueError(dst)
            part=dst.with_suffix(".part")
            part.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
            part.replace(dst)
        read(tag,i)
        print(dst.name,flush=True)
    jobs=[(tag,i) for i in range(16) for tag in ("cold12","cold6","hot6") if i<TARGETS[tag][0]]
    OUT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(one,jobs))


GROUP=list(product(range(8),repeat=2))


def make_orbits():
    orbits={}
    for shift,flip in GROUP[1:]:
        key=(shift.bit_count(),flip.bit_count(),(shift&flip).bit_count())
        orbits.setdefault(key,[]).append((shift,flip))
    return orbits


def features(a,shift,flip,unit):
    out=[]
    if shift:
        d=(a[...,9]-a[...,9+shift])/np.sqrt(a[...,4]*a[...,5])
        out.append(d)
    if flip:
        p=a[...,6:9]/unit
        take=[i for i in range(3) if flip&(1<<i)]
        out.extend([p[...,take].mean(-1),np.tanh(p[...,take]).mean(-1)])
    return np.stack(out,axis=-1)


def fit_and_measure(train, held):
    unit=np.sqrt(np.mean(train[...,6:9]**2))
    moments={}
    models={}
    for key, elements in make_orbits().items():
        orbit_features=[features(train,s,f,unit) for s,f in elements]
        X=np.concatenate([x.reshape(-1,x.shape[-1]) for x in orbit_features])
        rms=np.sqrt((X**2).mean(0))
        z=X/rms
        coef=np.linalg.solve(z.T@z/len(z)+.15*np.eye(len(rms)),z.mean(0))/rms
        models[str(key)]=dict(elements=elements,coef=coef.tolist())
        for s,f in elements:
            v=np.clip(features(held,s,f,unit)@coef,-1,1)
            moments[(s,f)]=(2*v-v*v).mean(1)
    zeros=np.zeros(len(held))
    moments[(0,0)]=zeros
    def calc(indices):
        losses={g:moment[indices].mean() for g,moment in moments.items()}
        groups=dict(translation=[(s,0) for s in range(8)],center=[(0,f) for f in range(8)],joint=GROUP)
        out={name:1-np.mean([losses[g] for g in group]) for name,group in groups.items()}
        out["mean_disp"]=(held[indices,:,9]-held[indices,:,10:].mean(-1)).mean()
        out["winding"]=held[indices,:,6:9].mean()
        for key,elements in make_orbits().items():
            out[f"visible_{key}"]=np.mean([losses[g] for g in elements])
        return out
    ids=np.arange(len(held))
    return error_bars(calc(ids),[[calc(ids[ids!=i]) for i in ids]]),models


def analyze(tag):
    n,_,_=TARGETS[tag]
    a=np.stack([read(tag,i) for i in range(n)])
    mask=np.array([training(i) for i in range(n)])
    result,models=fit_and_measure(a[mask],a[~mask])
    reports={}
    held=a[~mask]
    for name,sl in [("early",slice(None,held.shape[1]//2)),("late",slice(held.shape[1]//2,None))]:
        reports[name]=fit_and_measure(a[mask],held[:,sl])[0]
    (OUT/f"{tag}_results.json").write_text(json.dumps(dict(main=result,models=models,diagnostics=reports),
                                                     indent=2,allow_nan=False)+"\n")
    print(tag,{k:(result[k]["value"],result[k]["se"]) for k in ("translation","center","joint")},flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--binary")
    ap.add_argument("--workers",type=int,default=4)
    ap.add_argument("--analyze",choices=TARGETS,nargs="+")
    args=ap.parse_args()
    if args.binary: generate(args.binary,args.workers)
    if args.analyze:
        for tag in args.analyze: analyze(tag)
