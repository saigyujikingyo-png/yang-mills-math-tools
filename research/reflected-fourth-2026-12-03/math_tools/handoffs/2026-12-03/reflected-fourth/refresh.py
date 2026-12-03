"""Post-hoc W diagnostic only. Reuse old cuts, change both inner streams once."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from measure import HERE,SRC,CFG,digest,read

SEED=7611304905311137


def build(tmp,L):
    head=(SRC/"shear_propagated_inner.cpp").read_text().split("\nint main(")[0]
    (tmp/"physical-transfer.hpp").write_text(head.replace("constexpr int side=4, volume=64, width=4;",
                                             "constexpr int side=YM_PHYSICAL_SIDE, volume=side*side*side, width=4;"))
    (tmp/"original-bridge.hpp").write_text((SRC/"shear_r1_bridge.cpp").read_text().split("\nint main(")[0])
    src=(HERE/"moment.cpp").read_text()
    i=src.index("        auto d=arm.read")
    j=src.index("    return row;",i)
    src=src[:i]+"""
        for(int step=0;step<11;step++)for(int k=0;k<3;k++){
            row[16+step]+=a[step][k]*b[step][k]/18;
            row[27+step]+=a[0][k]*b[step][k]/18;
            row[38+step]+=a[step][k]*b[0][k]/18;
        }
        auto l=mean(b),r=mean(a);
        for(int k=0;k<3;k++){
            row[49]+=l[k]*r[k]/18;
            row[50]+=bar(l)*bar(r)/18;
        }
    }
"""+src[j:]
    src=src.replace("for(int c=0;c<ntfull;c++){","for(int c=0;c<0;c++){")
    src=src.replace("for(double x:row)std::cout<<','<<x;","for(int j=0;j<51;j++)std::cout<<','<<row[j];")
    assert "arm.read(field,wrap0(c-8)" not in src
    (tmp/"refresh.cpp").write_text(src)
    exe=tmp/"refresh"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off","-fno-tree-vectorize",
        "-DYM_PHYSICAL_SIDE="+str(L),"-I",str(tmp),"-I",str(SRC),str(tmp/"refresh.cpp"),"-o",str(exe)],check=True)
    return exe


def load():
    with np.load(HERE/"refresh.npz",allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"refresh.py")
        x=z["frames"]
    assert x.shape==(2,48,64,35) and np.isfinite(x).all()
    assert np.array_equal(x[...,0],x[...,11]) and np.array_equal(x[...,0],x[...,22])
    return x


def sample(workers,create=False):
    first=read()
    prior=None if create else load()
    with TemporaryDirectory() as p:
        exe={}
        for L in (4,6):
            target=Path(p)/str(L);target.mkdir()
            exe[L]=build(target,L)
        def run(key):
            i,j=key;L=(4,6)[j]
            args=[i,CFG["frames"],CFG["warmup"],CFG["stride"],CFG["outer_seed"],SEED]
            a=np.loadtxt(BytesIO(subprocess.check_output([exe[L],*map(str,args)])),delimiter=",")
            assert a.shape==(64,53) and (a[:,0]==i).all() and np.array_equal(a[:,1],np.arange(64))
            assert np.array_equal(a[:,2:18],first[j,i,:,:16]),(j,i)
            x=a[:,18:]
            if prior is not None:assert np.array_equal(x,prior[j,i])
            if i%8==0:print("refresh",L,i,flush=True)
            return x
        keys=[(i,j) for i in range(48) for j in (0,1)]
        with ThreadPoolExecutor(workers) as pool:series=list(pool.map(run,keys))
    frames=np.stack((series[::2],series[1::2]))
    if create:
        with (HERE/"refresh.npz").open("xb") as f:np.savez_compressed(f,frames=frames,observer=digest(HERE/"refresh.py"))
        assert np.array_equal(load(),frames)
    print(frames.shape,flush=True)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--create",action="store_true")
    args=p.parse_args()
    sample(args.jobs,args.create)
