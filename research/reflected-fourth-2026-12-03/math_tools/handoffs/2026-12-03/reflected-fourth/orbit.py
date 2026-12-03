"""Recover the entire matrix of three-by-three square products, without refitting."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from measure import HERE,SRC,CFG,D,digest,read as raw


def build(tmp,L):
    head=(SRC/"shear_propagated_inner.cpp").read_text().split("\nint main(")[0]
    (tmp/"physical-transfer.hpp").write_text(head.replace("constexpr int side=4, volume=64, width=4;",
                                             "constexpr int side=YM_PHYSICAL_SIDE, volume=side*side*side, width=4;"))
    (tmp/"original-bridge.hpp").write_text((SRC/"shear_r1_bridge.cpp").read_text().split("\nint main(")[0])
    src=(HERE/"moment.cpp").read_text()
    anchor="const auto& t=lag?v:u;"
    assert src.count(anchor)==1
    src=src.replace("6*(1+2*7)>;","6*(1+2*7)+108>;")
    src=src.replace(anchor,anchor+"""
                for(int i=0;i<3;i++)for(int j=0;j<3;j++)
                    row[149+18*k+9*lag+3*i+j]+=s[3][i]*t[3][j]/6;""")
    (tmp/"extra.cpp").write_text(src)
    exe=tmp/"extra"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off","-fno-tree-vectorize",
        "-DYM_PHYSICAL_SIDE="+str(L),"-I",str(tmp),"-I",str(SRC),str(tmp/"extra.cpp"),"-o",str(exe)],check=True)
    return exe


def read():
    with np.load(HERE/"orbit.npz",allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"orbit.py")
        x=z["frames"]
    assert x.shape==(2,48,64,6,2,3,3) and np.isfinite(x).all()
    a=raw()
    for k in range(6):
        for m in range(2):
            err=x[:,:,:,k,m].trace(axis1=-1,axis2=-2)/3-a[...,66+15*k+7*m]
            assert abs(err).max()<1e-11
    return x


def sample(workers,create=False):
    first=raw()
    prior=None if create else read()
    with TemporaryDirectory() as p:
        exe={}
        for L in (4,6):
            target=Path(p)/str(L);target.mkdir()
            exe[L]=build(target,L)
        def run(key):
            i,j=key;L=(4,6)[j]
            args=[i,CFG["frames"],CFG["warmup"],CFG["stride"],CFG["outer_seed"],D["inner_seed"]]
            a=np.loadtxt(BytesIO(subprocess.check_output([exe[L],*map(str,args)])),delimiter=",")
            assert a.shape==(64,259) and (a[:,0]==i).all() and np.array_equal(a[:,1],np.arange(64))
            assert np.array_equal(a[:,2:151],first[j,i]),(j,i)
            x=a[:,151:].reshape(64,6,2,3,3)
            if prior is not None:assert np.array_equal(x,prior[j,i])
            if i%4==0:print("matched all 149 rows",L,i,flush=True)
            return x
        keys=[(i,j) for i in range(48) for j in (0,1)]
        with ThreadPoolExecutor(workers) as pool:series=list(pool.map(run,keys))
    frames=np.stack((series[::2],series[1::2]))
    if create:
        with (HERE/"orbit.npz").open("xb") as f:np.savez_compressed(f,frames=frames,observer=digest(HERE/"orbit.py"))
        assert np.array_equal(read(),frames)
    print(frames.shape,flush=True)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--create",action="store_true")
    args=p.parse_args()
    sample(args.jobs,args.create)
