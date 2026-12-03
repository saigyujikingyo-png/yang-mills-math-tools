"""Extend the archived k=2 observer. Only explicit --create writes an archive."""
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
OLD=HERE.parent/"k2-rectangle-mask"
SRC=ROOT/"scalar"
DESIGN=json.loads((HERE/"design.json").read_text())
TRI=np.triu_indices(3)
BASE=[0,1,3,4]+[a+k for a in (6,12,18,24,30,36) for k in (0,1,3)]


def digest(p):return sha256(p.read_bytes()).hexdigest()


def build(path):
    src=SRC/"shear_propagated_inner.cpp"
    assert digest(src)=="aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
    prefix,sep,_=src.read_text().partition("    // A source i steps")
    assert sep
    (path/"k2-geometry.hpp").write_text(prefix+"};\n}\n")
    exe=path/"measure"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(path),"-I",str(SRC),str(HERE/"product.cpp"),"-o",str(exe)],check=True)
    return exe


def matrix(x,i):
    u=np.zeros((3,3))
    u[TRI]=x[i:i+6]
    return u+np.triu(u,1).T


def old_pilot():
    p=OLD/"pilot.npz"
    assert digest(p)=="352d1225227df7a342acfc87efd10595acfa374cbb1a1a03667aa64ce77eeca6"
    with np.load(p,allow_pickle=False) as z:return z["frames"]


def load(part):
    p=HERE/(part+".npz")
    with np.load(p,allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"product.cpp")
        a=z["frames"]
    d=DESIGN[part]
    assert a.shape==(d["chains"],d["frames"],78) and np.isfinite(a).all()
    if part=="pilot":
        assert np.array_equal(a[:,:,BASE],old_pilot())
    return a


def lock():
    g=matrix(load("pilot").mean(axis=(0,1)),6)
    w=np.r_[-np.linalg.solve(g[:2,:2],g[:2,2]),1.]
    return dict(coefficients_over_1048576=np.rint(w*2**20).astype(int).tolist(),
        hashes={s:digest(HERE/s) for s in ("product.cpp","design.json","pilot.npz","sample.py")})


def one(exe,part,i):
    d=DESIGN[part]
    args=[str(i)]+[str(d[k]) for k in ("frames","warm","stride","draws","outer","inner")]
    a=np.loadtxt(BytesIO(subprocess.check_output([str(exe),*args])),delimiter=",")
    assert a.shape==(d["frames"],80) and (a[:,0]==i).all()
    assert np.array_equal(a[:,1],np.arange(len(a))) and np.isfinite(a).all()
    return a[:,2:]


def sample(part,jobs,create=False,smoke=False):
    if part=="validation":
        assert json.loads((HERE/"frozen.json").read_text())==lock()
    old=old_pilot() if part=="pilot" else None
    if not create and not smoke:ref=load(part)
    ids=range(1 if smoke else DESIGN[part]["chains"])
    with TemporaryDirectory() as t:
        exe=build(Path(t))
        def task(i):
            x=one(exe,part,i)
            if old is not None:
                assert np.array_equal(x[:,BASE],old[i]),(i,abs(x[:,BASE]-old[i]).max())
            if not create and not smoke:assert np.array_equal(ref[i],x),i
            print(part,i,"matched" if not create else "generated",flush=True)
            return x
        with ThreadPoolExecutor(jobs) as pool:
            rows=np.stack(list(pool.map(task,ids)))
    if create and not smoke:
        with (HERE/(part+".npz")).open("xb") as fp:
            np.savez_compressed(fp,frames=rows,observer=digest(HERE/"product.cpp"))
        assert np.array_equal(load(part),rows)
    print(part,rows.shape,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=["pilot","validation","freeze","replay"])
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--create",action="store_true")
    p.add_argument("--smoke",action="store_true")
    a=p.parse_args()
    if a.mode=="freeze":
        d=lock()
        print(json.dumps(d,indent=2))
        if a.create:
            with (HERE/"frozen.json").open("x") as f:f.write(json.dumps(d,indent=2)+"\n")
    elif a.mode=="replay":
        assert not a.create
        for part in ("pilot","validation"):sample(part,a.jobs,False,a.smoke)
    else:
        sample(a.mode,a.jobs,a.create,a.smoke)
