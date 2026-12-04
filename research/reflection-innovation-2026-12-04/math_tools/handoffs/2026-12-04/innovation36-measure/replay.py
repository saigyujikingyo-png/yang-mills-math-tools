"""Rebuild the Wilson observer and reproduce the paired-prefix outer fields."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess
import time

import numpy as np

HERE = Path(__file__).resolve().parent
PAIRED = HERE.parent / "paired-prefix"
RAW = HERE / "frames.npz"
import importlib.util

def upstream_replay():
    spec=importlib.util.spec_from_file_location("rest_pair_generator",HERE.parent/"rest-pair/replay.py")
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def build(folder,integrated):
    old=upstream_replay()
    for path,digest in old.SOURCES.items():
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError(f"upstream source changed: {path}")
    for source,name in ((old.DAY/"z2-color-paths/observe.cpp","z2-frozen-engine.hpp"),
                        (old.DAY/"corner-team/seed32-evidence.cpp","frozen-words.hpp")):
        head,marker,_=source.read_bytes().partition(b"int main(int argc,char** argv)")
        if not marker:
            raise ValueError(f"missing frozen header in {source}")
        (folder/name).write_bytes(b"#pragma once\n"+head)
    mode="integrate" if integrated else "observe"
    exe=folder/mode
    subprocess.run(["g++","-O3","-std=c++17","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(folder),"-I",str(old.DAY/"z2-color-paths"),str(HERE/(mode+".cpp")),
                    "-o",str(exe)],check=True)
    return exe

def verify(rows):
    with np.load(PAIRED/"source.npz",allow_pickle=False) as data:
        source=data["frames"]
    if rows.shape!=(2,32,32,27) or not np.isfinite(rows).all():
        raise ValueError("malformed fresh frame observations")
    np.testing.assert_array_equal(rows[...,23:25],source[...,-2:])
    expected=source[...,:9].reshape(2,32,32,3,3)
    raw=rows[...,14:23].reshape(2,32,32,3,3)
    delta_m=np.max(np.abs(raw[...,0]-expected[...,0]))
    delta_b=np.max(np.abs(raw[...,1]-(expected[...,1]-(17/16)*expected[...,0])))
    if max(delta_m,delta_b)>4e-13:
        raise ValueError(f"original raw source discrepancy: {delta_m} {delta_b}")
    np.testing.assert_allclose(rows[...,25:27],raw[...,0,:2],rtol=0,atol=2e-14)
    return [float(delta_m),float(delta_b)]

def verify_integrals(rows):
    with np.load(RAW,allow_pickle=False) as data:
        base=data["frames"]
    if rows.shape!=(2,32,32,16) or not np.isfinite(rows).all():
        raise ValueError("malformed integrated frame observations")
    np.testing.assert_array_equal(rows[...,14:16],base[...,23:25])
    scale=np.sqrt([4,6])[:,None,None]
    expected=np.stack((base[...,12],base[...,13],base[...,19]/scale,
                       base[...,22]/scale,base[...,25]),axis=-1)
    delta=[float(x) for x in np.abs(rows[...,[0,1,7,10,13]]-expected).max(axis=(0,1,2))]
    if max(delta)>4e-13:
        raise ValueError(f"bare intermediate measurements failed: {delta}")
    return delta

def run(folder,jobs,save,integrated):
    folder.mkdir(exist_ok=False,parents=True)
    exe=build(folder,integrated)
    keys=[(l,i) for i in range(32) for l in (6,4)]
    started=time.monotonic()
    def one(key):
        l,i=key
        payload=subprocess.check_output([str(exe),str(l),str(i),"32"])
        m=np.frombuffer(payload,dtype="<f8").reshape(32,16 if integrated else 27)
        (folder/f"outer-{l}-{i}.bin").write_bytes(payload)
        if i%8==7:
            print(l,i,round(time.monotonic()-started,1),flush=True)
        return m
    with ThreadPoolExecutor(jobs) as pool:
        result=dict(zip(keys,pool.map(one,keys)))
    rows=np.array([[result[l,i] for i in range(32)] for l in (4,6)])
    print("frame checks",(verify_integrals if integrated else verify)(rows),flush=True)
    if save is not None:
        with save.open("xb") as handle:
            np.savez_compressed(handle,frames=rows)
    else:
        path=HERE/"integrated.npz" if integrated else RAW
        with np.load(path,allow_pickle=False) as data:
            np.testing.assert_array_equal(rows,data["frames"])

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fresh_directory",type=Path)
    ap.add_argument("--jobs",type=int,default=4)
    ap.add_argument("--save",type=Path)
    ap.add_argument("--integrated",action="store_true")
    args=ap.parse_args()
    run(args.fresh_directory.resolve(),args.jobs,args.save,args.integrated)
