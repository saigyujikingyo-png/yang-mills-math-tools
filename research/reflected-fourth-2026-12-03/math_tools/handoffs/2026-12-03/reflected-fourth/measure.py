"""Re-use the two original outer archives only. All builds are temporary."""
import json,subprocess
from io import BytesIO
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
SRC=ROOT/"scalar"
OLD=HERE.parent/"joint-field"
D=json.loads((HERE/"design.json").read_text())
CFG=json.loads((OLD/"bridge-design.json").read_text())["validation"]


def digest(p):return sha256(p.read_bytes()).hexdigest()


def compile0(tmp,L):
    head=(SRC/"shear_propagated_inner.cpp").read_text().split("\nint main(")[0]
    decl="constexpr int side=4, volume=64, width=4;"
    assert head.count(decl)==1
    (tmp/"physical-transfer.hpp").write_text(head.replace(decl,"constexpr int side=YM_PHYSICAL_SIDE, volume=side*side*side, width=4;"))
    (tmp/"original-bridge.hpp").write_text((SRC/"shear_r1_bridge.cpp").read_text().split("\nint main(")[0])
    exe=tmp/"measure"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off","-fno-tree-vectorize",
        "-DYM_PHYSICAL_SIDE="+str(L),"-I",str(tmp),"-I",str(SRC),str(HERE/"moment.cpp"),"-o",str(exe)],check=True)
    return exe


def ref():
    p=OLD/"bridge-validation.npz"
    assert digest(p)==D["old"]
    with np.load(p,allow_pickle=False) as z:return z["frames"]


def read():
    with np.load(HERE/"moments.npz",allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"moment.cpp")
        a=z["frames"]
    assert a.shape==(2,48,64,149) and np.isfinite(a).all()
    assert np.array_equal(a[:,:,:,:16],ref()[:,:,:,0])
    assert np.max(abs(a[:,:,:,15]-a[:,:,:,16:25].reshape(*a.shape[:3],3,3).trace(axis1=-1,axis2=-2)/3))<1e-13
    for k in range(6):
        for q in (60+15*k,67+15*k):
            assert np.max(abs(a[...,q:q+6].sum(-1)-a[...,q+6]))<1e-11
            assert np.max(abs(a[...,q+3]))<1e-12
    return a


def sample(workers,create=False,smoke=False):
    old=ref()
    check=None if create or smoke else read()
    with TemporaryDirectory() as p:
        exe={}
        for L in (4,6):
            target=Path(p)/str(L);target.mkdir()
            exe[L]=compile0(target,L)
        def run(key):
            i,j=key; L=(4,6)[j]; n=2 if smoke else CFG["frames"]
            cmd=[exe[L],*map(str,[i,n,CFG["warmup"],CFG["stride"],CFG["outer_seed"],D["inner_seed"]])]
            data=np.loadtxt(BytesIO(subprocess.check_output(cmd)),delimiter=",",ndmin=2)
            assert data.shape==(n,151) and np.isfinite(data).all() and (data[:,0]==i).all()
            assert np.array_equal(data[:,1],np.arange(n))
            a=data[:,2:]
            assert np.array_equal(a[:,:16],old[j,i,:n,0]),(L,i,abs(a[:,:16]-old[j,i,:n,0]).max())
            if check is not None:assert np.array_equal(a,check[j,i]),(L,i)
            print(L,i,"old 16 matched",flush=True)
            return a
        keys=[(i,j) for i in range(1 if smoke else CFG["chains"]) for j in range(2)]
        with ThreadPoolExecutor(workers) as pool:rows=list(pool.map(run,keys))
    frames=np.stack((rows[::2],rows[1::2]))
    if create and not smoke:
        with (HERE/"moments.npz").open("xb") as f:np.savez_compressed(f,frames=frames,observer=digest(HERE/"moment.cpp"))
        assert np.array_equal(read(),frames)
    print(frames.shape,flush=True)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--create",action="store_true")
    p.add_argument("--smoke",action="store_true")
    args=p.parse_args()
    sample(args.jobs,args.create,args.smoke)
