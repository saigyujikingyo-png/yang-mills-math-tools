"""Restore all oriented short pairs by replaying the original raw outer streams."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json,subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from measure import HERE,OLD,SRC,digest

def old_frames():
    path=OLD/"validation.npz"
    assert digest(path)=="2927ad22ecd72af3415c1fdef9566086e1e8588e17e1c9cbd11a58f261630e0b"
    with np.load(path,allow_pickle=False) as z:return z["frames"]


def build(folder):
    parent=SRC/"shear_propagated_inner.cpp"
    assert digest(parent)=="aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
    source=parent.read_text()
    start=source.index("    // A source i steps")
    end=source.index("    std::array<Row,2> observe",start)
    (folder/"joint-frozen-k2.hpp").write_text(source[:start]+'#include "shear_ordered_arm_row.inc"\n'+source[end:source.index("\nint main(")])
    src=(SRC/"shear_joint_field.cpp").read_text()
    line="for(const auto& row:measured) for(double t:row) std::cout<<','<<t;"
    assert src.count(line)==1
    inject="""
        for(double t:measured[0]) std::cout<<','<<t;
        const auto s=geometry.measure(field);
        if(fixture)for(const auto& a:s)for(const auto& b:a)for(double v:b)std::cout<<','<<v;
        for(int n=0;n<=4;n++)for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            double p=0;
            for(int t=0;t<nt;t++)p+=s[t][i][1]*s[(t+n)%nt][j][1];
            std::cout<<','<<p*volume/(4096*nt);
        }
    """
    (folder/"cyclic.cpp").write_text(src.replace(line,inject))
    exe=folder/"short"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off","-fno-tree-vectorize",
                    "-DYM_PROPAGATION_ORDER=2","-I",str(SRC),"-I",str(folder),str(folder/"cyclic.cpp"),"-o",str(exe)],check=True)
    return exe


def fixture(exe):
    import sys
    sys.path.insert(0,str(SRC))
    from shear_cyclic_gain import cut_pairs
    out=np.fromstring(subprocess.check_output([exe,"--fixture"]).decode(),sep=",")
    field=out[21:-45].reshape(32,3,3)
    direct=out[-45:].reshape(5,3,3)
    short=np.mean([cut_pairs(field,64,i) for i in range(4)],axis=0)
    err=np.max(abs(short-direct[2:].mean(axis=(1,2))))
    assert err<1.e-15
    print("short cut check",err,flush=True)


def read():
    with np.load(HERE/"cyclic.npz",allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"cyclic.py")
        a=z["frames"]
    assert a.shape==(192,96,5,3,3) and np.isfinite(a).all()
    old=old_frames()
    assert np.max(abs(a[:,:,2:4].trace(axis1=-1,axis2=-2)*4096/3-old[:,:,0,[6,9]]))<1e-11
    return a


def sample(workers,create=False,fixtures=False):
    design=json.loads((OLD/"design.json").read_text())["validation"]
    old=old_frames()
    baseline=None if create else read()
    with TemporaryDirectory() as q:
        exe=build(Path(q));fixture(exe)
        if fixtures:return
        def one(i):
            args=[i,design["frames"],design["warmup"],design["stride"],1,design["outer_seed"],design["inner_seed"]]
            x=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=",")
            assert x.shape==(96,66) and (x[:,0]==i).all() and np.array_equal(x[:,1],np.arange(96))
            assert np.array_equal(x[:,2:21],old[i,:,0]),(i,abs(x[:,2:21]-old[i,:,0]).max())
            r=x[:,21:].reshape(96,5,3,3)
            if baseline is not None:assert np.array_equal(r,baseline[i]),i
            if i%8==0:print("old raw 19 matched",i,flush=True)
            return r
        with ThreadPoolExecutor(workers) as pool:rows=np.stack(list(pool.map(one,range(design["chains"]))))
    if create:
        with (HERE/"cyclic.npz").open("xb") as f:np.savez_compressed(f,frames=rows,observer=digest(HERE/"cyclic.py"))
        assert np.array_equal(rows,read())
    print(rows.shape,flush=True)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--create",action="store_true")
    p.add_argument("--fixture",action="store_true")
    args=p.parse_args()
    sample(args.jobs,args.create,args.fixture)
