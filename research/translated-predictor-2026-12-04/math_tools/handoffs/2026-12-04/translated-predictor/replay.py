"""Reconstruct complete Wilson fields and independent conditional arms from pinned seeds."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np

HERE=Path(__file__).resolve().parent
DAY=HERE.parents[1]/"2026-12-03"


def build(folder,fixture=False):
    def header(p):
        v,sep,_=p.read_bytes().partition(b"int main(int argc,char** argv)")
        assert sep,p
        return v
    geom=header(DAY/"corner-team/seed32-evidence.cpp")
    (folder/"z2-frozen-engine.hpp").write_bytes(b"#pragma once\n"+header(DAY/"z2-color-paths/observe.cpp"))
    (folder/"magnetic-words.hpp").write_bytes(b"#pragma once\n"+geom.split(b'#include "z2-frozen-engine.hpp"',1)[1])
    incl=[folder,DAY/"z2-color-paths",DAY/"cut-balance",DAY/"arm-plaquette"]
    src="fixture.cpp" if fixture else "observe.cpp"
    exe=folder/("fixture" if fixture else "measure")
    run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
         *[v for d in incl for v in ("-I",str(d))],str(HERE/src),"-o",str(exe)],check=True)
    return exe


def replay(folder,jobs,spot=False,save=False):
    exe=build(folder)
    count,frames=(1,1) if spot else (24,16)
    def one(key):
        l,i=key
        raw=check_output([str(exe),str(l),str(i),str(frames)])
        a=np.frombuffer(raw,"<f8").reshape(frames,12,98)
        assert np.isfinite(a).all()
        (folder/f"{l}-{i}.f64").write_bytes(raw)
        return a
    keys=[(l,i) for i in range(count) for l in (6,4)]
    with ThreadPoolExecutor(jobs) as pool:
        result=dict(zip(keys,pool.map(one,keys)))
    a=np.array([[result[l,i] for i in range(count)] for l in (4,6)])
    out=HERE/"arms.npz"
    if save:
        with out.open("xb") as f:np.savez_compressed(f,arms=a)
    else:
        with np.load(out,allow_pickle=False) as old:np.testing.assert_array_equal(a,old["arms"][:,:count,:frames])
    return dict(shape=list(a.shape),sha256=sha256(a.tobytes()).hexdigest())


if __name__=="__main__":
    import json
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--jobs",type=int,default=6)
    arg.add_argument("--save",action="store_true")
    arg.add_argument("--spot",action="store_true")
    arg.add_argument("--scratch",type=Path)
    flags=arg.parse_args()
    assert flags.jobs>0 and not(flags.spot and flags.save)
    if flags.scratch:
        flags.scratch.mkdir(exist_ok=False)
        print(json.dumps(replay(flags.scratch,flags.jobs,flags.spot,flags.save)))
    else:
        with TemporaryDirectory(prefix="translated-predictor-") as name:
            print(json.dumps(replay(Path(name),flags.jobs,flags.spot,flags.save)))
