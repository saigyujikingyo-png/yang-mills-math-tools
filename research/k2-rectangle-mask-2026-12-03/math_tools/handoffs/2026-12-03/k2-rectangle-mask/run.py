"""Independent signed Wilson rectangle response, raw and two-sided slab estimators."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
UPSTREAM=ROOT/"scalar/shear_propagated_inner.cpp"
DESIGN=json.loads((HERE/"design.json").read_text())
INPUTS=[UPSTREAM, ROOT/"scalar/mixed_paired_free_arc_boundary.cpp", ROOT/"slabs/heatbath.cpp",
        HERE/"design.json", HERE/"measure.cpp"]


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def hashes():
    return {str(p.relative_to(ROOT)):digest(p) for p in INPUTS}


def build(folder):
    assert digest(UPSTREAM)=="aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
    prefix,sep,_=UPSTREAM.read_text().partition("    // A source i steps")
    assert sep
    (folder/"k2-geometry.hpp").write_text(prefix+"};\n}\n")
    exe=folder/"rectangle"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(folder),"-I",str(UPSTREAM.parent),str(HERE/"measure.cpp"),
                    "-o",str(exe)],check=True)
    return exe


def one(exe,part,index):
    d=DESIGN[part]
    args=[str(index)]+[str(d[k]) for k in ("frames","warm","stride","draws","outer","inner")]
    data=np.loadtxt(BytesIO(subprocess.check_output([str(exe),*args])),delimiter=",")
    assert data.shape==(d["frames"],24) and np.isfinite(data).all()
    assert (data[:,0]==index).all() and np.array_equal(data[:,1],np.arange(len(data)))
    return data[:,2:]


def load(part):
    with np.load(HERE/(part+".npz"),allow_pickle=False) as z:
        assert json.loads(str(z["inputs"]))==hashes()
        a=z["frames"]
    d=DESIGN[part]
    assert a.shape==(d["chains"],d["frames"],22)
    return a


def matrix(row,start):
    a,b,c=row[start:start+3]
    return np.array([[a,b],[b,c]])


def cost(row,penalty=10):
    G=matrix(row,4)
    H=matrix(row,7)
    return np.block([[G+matrix(row,penalty),2*H],[2*H,2*G]])


def fit():
    row=load("pilot").mean(axis=(0,1))
    K=cost(row)
    assert np.linalg.eigvalsh(K)[0]>0
    direction=np.linalg.solve(K+.02*np.diag(np.diag(K)),np.r_[row[2:4],0.,0.])
    integer=np.rint(1024*direction/np.abs(direction[:2]).sum()).astype(int)
    return dict(pilot_sha256=digest(HERE/"pilot.npz"),design=digest(HERE/"design.json"),
                coefficients_over_1024=integer.tolist(),pilot_response=row[2:4].tolist())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["pilot","keep","fit","replay","fixture"])
    parser.add_argument("--jobs",type=int,default=6)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--all",action="store_true")
    a=parser.parse_args()
    if a.mode=="fit":
        result=json.dumps(fit(),indent=2)+"\n"
        if a.out:a.out.write_text(result)
        else: print(result,end="")
        return
    with TemporaryDirectory() as td:
        exe=build(Path(td))
        if a.mode=="fixture":
            from fixture import check
            print(json.dumps(check(exe),indent=2))
            return
        if a.mode=="replay":
            for part in ("pilot","keep"):
                old=load(part)
                indices=range(len(old)) if a.all else [0,len(old)-1]
                with ThreadPoolExecutor(a.jobs) as pool:
                    for i,r in zip(indices,pool.map(lambda n:one(exe,part,n),indices)):
                        assert np.array_equal(r,old[i]),(part,i)
                print(part,len(indices),"matched chains")
            return
        if a.mode=="keep":
            assert fit()==json.loads((HERE/"frozen.json").read_text())
        d=DESIGN[a.mode]
        with ThreadPoolExecutor(a.jobs) as pool:
            frames=np.stack(list(pool.map(lambda n:one(exe,a.mode,n),range(d["chains"]))))
        archive=a.out or HERE/(a.mode+".npz")
        np.savez_compressed(archive,frames=frames,inputs=json.dumps(hashes(),sort_keys=True))
        print(archive,digest(archive))


if __name__=="__main__":
    main()
