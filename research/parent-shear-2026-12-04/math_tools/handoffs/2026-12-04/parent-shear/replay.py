"""Compile the pinned Wilson engine and replay the preregistered parent or price arrays."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np

HERE=Path(__file__).resolve().parent
DAY=HERE.parents[1]/"2026-12-03"
SEEDS={"parent":739660210773981,"price":743893264819721,"confirm":748364219057639}


def build(folder,mode):
    def prefix(path):
        a,sep,_=path.read_bytes().partition(b"int main(int argc,char** argv)")
        assert sep,path
        return a
    (folder/"z2-frozen-engine.hpp").write_bytes(b"#pragma once\n"+prefix(DAY/"z2-color-paths/observe.cpp"))
    geom=prefix(DAY/"corner-team/seed32-evidence.cpp")
    (folder/"magnetic-words.hpp").write_bytes(b"#pragma once\n"+geom.split(b'#include "z2-frozen-engine.hpp"',1)[1])
    exe=folder/mode
    incl=(folder,DAY/"z2-color-paths",DAY/"cut-balance",DAY/"arm-plaquette")
    source="parent" if mode=="confirm" else mode
    run(["g++","-O3","-std=c++17","-ffp-contract=off","-fno-tree-vectorize",
         *[v for d in incl for v in ("-I",str(d))],str(HERE/(source+".cpp")),"-o",str(exe)],check=True)
    return exe


def replay(folder,mode,jobs,spot=False,save=False):
    exe=build(folder,mode)
    sides=(4,6) if mode=="parent" else (4,)
    count=1 if spot else (64 if mode=="confirm" else 32)
    frames=1 if spot else {"parent":24,"price":16,"confirm":40}[mode]
    suffix=(12,40) if mode=="price" else (34,)
    def stream(key):
        side,chain=key
        data=check_output([str(exe),str(side),str(chain),str(frames),str(SEEDS[mode])])
        a=np.frombuffer(data,"<f8").reshape(frames,*suffix)
        assert np.isfinite(a).all()
        (folder/f"{mode}-{side}-{chain}.f64").write_bytes(data)
        return a
    keys=[(s,i) for i in range(count) for s in reversed(sides)]
    with ThreadPoolExecutor(jobs) as pool:
        result=dict(zip(keys,pool.map(stream,keys)))
    a=np.array([[result[s,i] for i in range(count)] for s in sides])
    path=HERE/(mode+".npz")
    if save:
        with path.open("xb") as f:np.savez_compressed(f,frames=a)
    else:
        with np.load(path,allow_pickle=False) as archive:
            np.testing.assert_array_equal(a,archive["frames"][:,:count,:frames])
    return dict(shape=list(a.shape),sha256=sha256(a.tobytes()).hexdigest())


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("mode",choices=tuple(SEEDS))
    arg.add_argument("--jobs",type=int,default=4)
    arg.add_argument("--scratch",type=Path)
    arg.add_argument("--save",action="store_true")
    arg.add_argument("--spot",action="store_true")
    o=arg.parse_args()
    assert o.jobs>0 and not(o.save and o.spot)
    if o.scratch:
        o.scratch.mkdir(exist_ok=False)
        print(json.dumps(replay(o.scratch,o.mode,o.jobs,o.spot,o.save)))
    else:
        with TemporaryDirectory(prefix="wilson-parent-shear-") as tmp:
            print(json.dumps(replay(Path(tmp),o.mode,o.jobs,o.spot,o.save)))
