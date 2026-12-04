"""Build from frozen source, then generate or replay the independent Wilson cohorts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
from pathlib import Path
import subprocess

import numpy as np

HERE=Path(__file__).resolve().parent


def compiler(where,side):
    path=HERE.parent/"third-shear-gate/replay.py"
    spec=importlib.util.spec_from_file_location("upstream_cost",path)
    previous=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(previous)
    for name,digest in previous.PINS.items():
        assert sha256(name.read_bytes()).hexdigest()==digest,name
    previous.build(where,side)
    source=(HERE.parent/"old-plane-strata/sample.cpp").read_text()
    header,marker,_=source.partition("int main(int argc,char** argv)")
    assert marker and header.count("Two volume_magnet(")==1
    (where/"old-plane-lib.hpp").write_text(header)
    exe=where/"bent"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(where),"-I",str(previous.PREVIOUS),"-I",str(previous.ENGINE),
                    str(HERE/"sample.cpp"),"-o",str(exe)],check=True)
    fixture=np.fromstring(subprocess.check_output([str(exe),"--fixture"]).decode(),sep=" ")
    with np.load(HERE.parent/"innovation36-measure/frames.npz",allow_pickle=False) as old:
        np.testing.assert_array_equal(fixture[:2],old["frames"][int(side==6),0,0,23:25])
    assert len(fixture)==4 and np.max(fixture[2:])<2e-13
    return exe


def replay(where,jobs,save,subset):
    where.mkdir(parents=True,exist_ok=False)
    exes={s:compiler(where/str(s),s) for s in (4,6)}
    ids=(0,31) if subset else range(32)
    keys=[(s,i) for i in ids for s in (6,4)]
    def run(key):
        s,i=key
        raw=subprocess.check_output([str(exes[s]),str(i)])
        a=np.frombuffer(raw,dtype="<f8").reshape(20,12,82)
        assert np.isfinite(a).all()
        (where/f"{s}-{i:02}.bin").write_bytes(raw)
        return a
    with ThreadPoolExecutor(jobs) as pool:
        result=dict(zip(keys,pool.map(run,keys)))
    a=np.array([[result[s,i] for i in ids] for s in (4,6)])
    if save:
        if subset:raise ValueError("partial confirmation archive")
        with save.open("xb") as out:np.savez_compressed(out,cuts=a)
    else:
        with np.load(HERE/"raw.npz",allow_pickle=False) as z:np.testing.assert_array_equal(a,z["cuts"][:,list(ids)])
    print(a.shape,sha256(a.tobytes()).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fresh",type=Path);p.add_argument("--save",type=Path)
    p.add_argument("--jobs",type=int,default=4);p.add_argument("--subset",action="store_true")
    args=p.parse_args();replay(args.fresh.resolve(),args.jobs,args.save,args.subset)
