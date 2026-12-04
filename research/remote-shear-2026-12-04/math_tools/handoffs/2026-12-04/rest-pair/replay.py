"""Build the observer from pinned Wilson sources and regenerate its independent chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
DAY = HERE.parents[1] / "2026-12-03"
ROOT = DAY.parents[2]
SOURCES = {
    DAY/"z2-color-paths/observe.cpp":"330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d",
    DAY/"corner-team/seed32-evidence.cpp":"5112f2345a952617737ac46bbc4e712cb39696115effb2b035e58d690556ebe9",
    ROOT/"scalar/mixed_paired_free_arc_boundary.cpp":"b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    ROOT/"slabs/heatbath.cpp":"15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
}

def build(work, hybrid=False, prefix=False):
    for f, pin in SOURCES.items():
        if sha256(f.read_bytes()).hexdigest()!=pin:
            raise ValueError(f"Input mismatch: {f.name}")
    for path, header in [(DAY/"z2-color-paths/observe.cpp","z2-frozen-engine.hpp"),
                         (DAY/"corner-team/seed32-evidence.cpp","frozen-words.hpp")]:
        pre, marker, _ = path.read_bytes().partition(b"int main(int argc,char** argv)")
        assert marker
        (work/header).write_bytes(b"#pragma once\n"+pre)
    name="prefix" if prefix else "hybrid" if hybrid else "mirror"
    if hybrid and not prefix:
        src=HERE.parent/"joint-rectangle/observer.cpp"
        text=src.read_bytes()
        assert sha256(text).hexdigest()=="9a919b7162ffbed64ea0a51c6341585090f1a2324432eaaed955353a0d7e32c3"
        (work/"six-observer.hpp").write_bytes(text)
    exe=work/name
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(work),"-I",str(DAY/"z2-color-paths"),str(HERE/(name+".cpp")),
                    "-o",str(exe)],check=True)
    return exe

def run(work,jobs,save,hybrid=False,validation=False,prefix=False):
    work.mkdir(exist_ok=True,parents=True)
    exe=build(work,hybrid or validation,prefix)
    n,frames,columns=(24,32,69) if hybrid else (16,16,93)
    if validation:n,frames,columns=48,48,69
    if prefix:n,frames,columns=48,48,9
    def one(key):
        side,i=key
        data=subprocess.check_output([str(exe),str(side),str(i),str(frames)]+(["validation"] if validation else []))
        mat=np.frombuffer(data,dtype="<f8").reshape(frames,columns)
        assert np.isfinite(mat).all()
        (work/f"L{side}-{i}.bin").write_bytes(data)
        return mat
    keys=[(s,i) for i in range(n) for s in (6,4)]
    with ThreadPoolExecutor(jobs) as pool:
        rows=dict(zip(keys,pool.map(one,keys)))
    array=np.array([[rows[s,i] for i in range(n)] for s in (4,6)])
    if save is not None:
        with save.open("xb") as f:
            np.savez_compressed(f,frames=array)
    else:
        name="prefix.npz" if prefix else "final.npz" if validation else "joint.npz" if hybrid else "frames.npz"
        pin=np.load(HERE/name,allow_pickle=False)["frames"]
        np.testing.assert_array_equal(array,pin)
    print(array.shape,sha256(array.tobytes()).hexdigest())

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("scratch",type=Path)
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--save",type=Path)
    p.add_argument("--hybrid",action="store_true")
    p.add_argument("--validation",action="store_true")
    p.add_argument("--prefix",action="store_true")
    args=p.parse_args()
    run(args.scratch.resolve(),args.jobs,args.save,args.hybrid,args.validation,args.prefix)
