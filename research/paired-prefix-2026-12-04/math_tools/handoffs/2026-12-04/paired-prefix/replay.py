"""Rebuild both named observers on the same chains and check the published arrays."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess
import tempfile

import numpy as np

HERE=Path(__file__).resolve().parent
DAY=HERE.parents[1]/"2026-12-03"
TODAY=HERE.parent
NC=32
NF=32
WIDTH={"source":71,"cost":48}


def build(folder,mode):
    def header(path):
        body,sep,_=path.read_bytes().partition(b"int main(int argc,char** argv)")
        assert sep,path
        return body
    old=header(DAY/"corner-team/seed32-evidence.cpp")
    items={
        "z2-frozen-engine.hpp":header(DAY/"z2-color-paths/observe.cpp"),
        "frozen-words.hpp":old,
        "magnetic-words.hpp":old.split(b'#include "z2-frozen-engine.hpp"',1)[1],
        "six-observer.hpp":(TODAY/"joint-rectangle/observer.cpp").read_bytes(),
    }
    for name,body in items.items():
        (folder/name).write_bytes(b"#pragma once\n"+body)
    includes=[folder,DAY/"z2-color-paths",DAY/"cut-balance",DAY/"arm-plaquette"]
    cmd=["g++","-O3","-std=c++17","-ffp-contract=off","-fno-tree-vectorize"]
    for path in includes:cmd.extend(["-I",str(path)])
    exe=folder/mode
    subprocess.run(cmd+[str(HERE/(mode+".cpp")),"-o",str(exe)],check=True)
    if mode=="cost":subprocess.run([str(exe),"--check"],check=True)
    return exe


def run(folder,mode,jobs,save,spot):
    exe=build(folder,mode)
    n,f=(1,1) if spot else (NC,NF)
    expected=HERE/(mode+".npz")
    def one(key):
        side,idx=key
        b=subprocess.check_output([str(exe),str(side),str(idx),str(f)])
        ar=np.frombuffer(b,dtype="<f8").reshape(f,WIDTH[mode])
        if not np.isfinite(ar).all():raise ValueError((mode,side,idx))
        (folder/f"{side}-{idx}.bin").write_bytes(b)
        return ar
    keys=[(l,i) for i in range(n) for l in (6,4)]
    with ThreadPoolExecutor(jobs) as pool:
        data=dict(zip(keys,pool.map(one,keys)))
    arr=np.array([[data[l,i] for i in range(n)] for l in (4,6)])
    if save:
        with expected.open("xb") as stream:np.savez_compressed(stream,frames=arr)
    else:
        with np.load(expected,allow_pickle=False) as d:
            np.testing.assert_array_equal(d["frames"][:,:n,:f,:],arr)
    print(mode,arr.shape,hashlib.sha256(arr.tobytes()).hexdigest(),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=tuple(WIDTH))
    parser.add_argument("--scratch",type=Path)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--save",action="store_true")
    parser.add_argument("--spot",action="store_true")
    args=parser.parse_args()
    assert args.jobs>0 and not(args.spot and args.save)
    if args.scratch:
        folder=args.scratch.resolve(); folder.mkdir(exist_ok=False)
        run(folder,args.mode,args.jobs,args.save,args.spot)
    else:
        with tempfile.TemporaryDirectory(prefix="paired-prefix-") as name:
            run(Path(name),args.mode,args.jobs,args.save,args.spot)
