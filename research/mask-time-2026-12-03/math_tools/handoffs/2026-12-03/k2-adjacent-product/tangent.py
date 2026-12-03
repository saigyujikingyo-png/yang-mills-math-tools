"""Post-freeze lower rows for the same fields. No new confidence level."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import subprocess
import numpy as np
from sample import HERE,DESIGN,SRC,digest,lock,build
from fixture import adj,at


def compile0(path):
    original=build(path)
    exe=path/"tangent"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(path),"-I",str(SRC),str(HERE/"tangent.cpp"),"-o",str(exe)],check=True)
    return original,exe


def mat(x):
    a,b,c,d=np.moveaxis(x,-1,0)
    return np.stack((a+1j*b,c+1j*d,-c+1j*d,a-1j*b),-1).reshape(x.shape[:-1]+(2,2))


def q(m):
    return np.stack([m[...,0,0].real,m[...,0,0].imag,m[...,0,1].real,m[...,0,1].imag],-1)


def direct(field):
    U=mat(field)
    basis=mat(np.eye(4))
    tensor=q(basis[:,None]@basis[None,:])
    out=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        def link(d):return U[...,d,:,:]
        arms=[]
        for d in (i,j):
            arms.append(link(d)@at(link(k),d)@adj(at(link(d),k)))
            arms.append(at(adj(link(d))@link(k)@at(link(d),k),d,-1))
        a=np.stack(arms,-3)
        b=at(a,k)
        sign=np.array([1.,1.,-1.,-1.])
        t=np.einsum("...fi,f->...i",q(a@b),sign)
        R=np.einsum("...k,ijk->...ij",t,tensor)
        Q=np.einsum("...fi,...fj,f->...ij",q(a),q(b),sign)
        u=field[...,k,:]
        A=np.eye(4)-np.einsum("...i,...j->...ij",u,u)
        B=at(A,k)
        r=A@R@B
        p=A@Q@B
        vals=np.stack([(r*r).sum((-1,-2)),(r*p).sum((-1,-2)),(p*p).sum((-1,-2))],-1)
        pin=q(a).sum(-2)
        rate=.2402907280+.019*np.maximum(0,(pin*pin).sum(-1)-1/64-1e-9)
        miss=(1-rate)*(1-at(rate,k))
        h=1-.5*(at(miss,0)+at(miss,0,-1))
        out.append(2*np.concatenate((vals,vals/h[...,None]),-1).reshape(-1,6).mean(0))
    return np.mean(out,0)


def fixture(original,exe):
    for seed in ("9187931","77120909","144193819"):
        args=["-1","1","2","1","1",seed,"3527011"]
        data=subprocess.check_output([str(original),*args]).decode().splitlines()
        field=np.loadtxt(data[:-1],delimiter=",").reshape(32,4,4,4,4,4)
        actual=np.fromstring(subprocess.check_output([str(exe),*args]).decode(),sep=",")[2:]
        err=abs(direct(field)-actual).max()
        print("tangent fixture",seed,err,flush=True)
        assert err<1e-10


def read():
    with np.load(HERE/"tangent.npz",allow_pickle=False) as z:
        assert str(z["observer"])==digest(HERE/"tangent.cpp")
        data=z["frames"]
    assert data.shape==(80,72,6) and np.isfinite(data).all()
    return data


def report():
    rows=read().mean(axis=1)
    b=lock()["coefficients_over_1048576"][1]/2**20
    result={}
    for label,cols in zip(("raw","hit"),(rows[:,:3],rows[:,3:])):
        assert np.all(cols[:,0]*cols[:,2]>cols[:,1]**2)
        a,t,c=cols.mean(axis=0)
        def val(x):return x[...,2]-x[...,1]**2/x[...,0]
        m=val(cols.mean(axis=0))
        jack=val((cols.sum(axis=0)-cols)/(len(cols)-1))
        frozen=cols@np.array([b*b,2*b,1])
        result[label]=dict(gram=[[a,t],[t,c]],minimizing_R=-t/a,minimum=m,
            delete_chain_se=float(jack.std(ddof=0)*np.sqrt(len(jack)-1)),
            frozen=float(frozen.mean()),frozen_se=float(frozen.std(ddof=1)/np.sqrt(len(cols))))
    return result


def run(jobs,create=False,replay=False,fixtures=False):
    if replay or fixtures or create:
        with TemporaryDirectory() as p:
            original,exe=compile0(Path(p))
            if fixtures:fixture(original,exe)
            if create or replay:
                d=DESIGN["validation"]
                ref=None if create else read()
                def one(i):
                    args=[str(i)]+[str(d[k]) for k in ("frames","warm","stride","draws","outer","inner")]
                    x=np.loadtxt(BytesIO(subprocess.check_output([str(exe),*args])),delimiter=",")
                    assert x.shape==(72,8) and (x[:,0]==i).all() and np.array_equal(x[:,1],np.arange(72))
                    if ref is not None:assert np.array_equal(ref[i],x[:,2:]),i
                    if i%8==0:print("outer tangent",i,flush=True)
                    return x[:,2:]
                with ThreadPoolExecutor(jobs) as pool:
                    data=np.stack(list(pool.map(one,range(d["chains"]))))
                if create:
                    with (HERE/"tangent.npz").open("xb") as f:
                        np.savez_compressed(f,frames=data,observer=digest(HERE/"tangent.cpp"))
    result=report()
    if create:
        with (HERE/"tangent.json").open("x") as f:print(json.dumps(result,indent=2),file=f)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    for flag in ("create","fixture","replay"):p.add_argument("--"+flag,action="store_true")
    args=p.parse_args()
    run(args.jobs,args.create,args.replay,args.fixture)
