"""Post-hoc extension. Require the frozen unweighted and hit rows to match first."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from sample import HERE,DESIGN,SRC,build,digest
from tangent import read,mat,q
from fixture import adj,at


def expanded(path):
    # Insert the projection on the four-dimensional family of tall pins.
    src=(HERE/"tangent.cpp").read_text()
    assert src.count("double,6>")==1 and src.count("Triple z{")==1
    src=src.replace("double,6>","double,8>")
    code="""
                Q uv=mul(u,v),a0=mul(u,ptu),a1=mul(pv,v),l{};
                for(int k0=0;k0<4;k0++)l[k0]=t[k0]-a0[k0]-a1[k0]+p*uv[k0];
                double x0=dot(l,uv);
                double floor0=pp-dot(pv,pv)-dot(ptu,ptu)+p*p-.5*dot(l,l)+x0*x0/6;
                out[6]+=4*floor0/(6*n);
                out[7]+=4*floor0/(6*n*h);
                """
    s=path/"wide.cpp"
    s.write_text(src.replace("Triple z{",code+"Triple z{"))
    exe=path/"wide"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(path),"-I",str(SRC),str(s),"-o",str(exe)],check=True)
    return exe


def spin(field):
    # Direct independent computation as the traceless symmetric imaginary block.
    U=mat(field)
    out=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        def link(d):return U[...,d,:,:]
        arms=[]
        for d in (i,j):
            arms.append(link(d)@at(link(k),d)@adj(at(link(d),k)))
            arms.append(at(adj(link(d))@link(k)@at(link(d),k),d,-1))
        a=np.stack(arms,-3)
        b=at(a,k)
        u=link(k)[...,None,:,:]
        v=at(u,k)
        l=q(adj(u)@a)[...,1:]
        r=q(b@adj(v))[...,1:]
        A=np.einsum("...fi,...fj,f->...ij",l,r,[1,1,-1,-1])
        d0=(A+A.swapaxes(-1,-2))/2-np.trace(A,axis1=-2,axis2=-1)[...,None,None]*np.eye(3)/3
        val=(d0*d0).sum((-1,-2))
        pin=q(a).sum(-2)
        rate=.2402907280+.019*np.maximum(0,(pin*pin).sum(-1)-1/64-1e-9)
        miss=(1-rate)*(1-at(rate,k))
        h=1-.5*(at(miss,0)+at(miss,0,-1))
        out.append(2*np.array([val.mean(),(val/h).mean()]))
    return np.mean(out,0)


def report():
    with np.load(HERE/"wide.npz",allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"wide.py")
        x=z["frames"]
    assert x.shape==(80,72,2) and (x>0).all()
    avg=x.mean(1)
    return dict(mean=avg.mean(0).tolist(),se=(avg.std(0,ddof=1)/np.sqrt(len(avg))).tolist())


def run(jobs,create=False,replay=False,fixtures=False):
    if replay or fixtures or create:
        with TemporaryDirectory() as p:
            path=Path(p)
            original=build(path)
            exe=expanded(path)
            if fixtures:
                for seed in ("9187931","77120909","144193819"):
                    args=["-1","1","2","1","1",seed,"3527011"]
                    data=subprocess.check_output([str(original),*args]).decode().splitlines()
                    field=np.loadtxt(data[:-1],delimiter=",").reshape(32,4,4,4,4,4)
                    actual=np.fromstring(subprocess.check_output([str(exe),*args]).decode(),sep=",")[-2:]
                    err=abs(spin(field)-actual).max()
                    print("spin fixture",seed,err,flush=True)
                    assert err<1e-10
            if replay or create:
                d=DESIGN["validation"]
                ref=read()
                def one(i):
                    args=[str(i)]+[str(d[k]) for k in ("frames","warm","stride","draws","outer","inner")]
                    rows=np.loadtxt(BytesIO(subprocess.check_output([str(exe),*args])),delimiter=",")
                    assert rows.shape==(72,10) and np.array_equal(rows[:,2:8],ref[i]),i
                    assert (rows[:,0]==i).all() and np.array_equal(rows[:,1],np.arange(72))
                    if i%8==0:print("spin replay",i,flush=True)
                    return rows[:,8:]
                with ThreadPoolExecutor(jobs) as pool:
                    data=np.stack(list(pool.map(one,range(d["chains"]))))
                if create:
                    with (HERE/"wide.npz").open("xb") as f:
                        np.savez_compressed(f,frames=data,observer=digest(HERE/"wide.py"))
                else:
                    with np.load(HERE/"wide.npz",allow_pickle=False) as z:
                        assert np.array_equal(data,z["frames"])
    result=report()
    if create:
        with (HERE/"wide.json").open("x") as f:print(json.dumps(result,indent=2),file=f)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    for flag in ("create","fixture","replay"):p.add_argument("--"+flag,action="store_true")
    args=p.parse_args()
    run(args.jobs,args.create,args.replay,args.fixture)
