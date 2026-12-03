"""Grow the r1 magnetic ruler in a separate training batch, then evaluate once on held chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json
from math import sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t

from replay import HERE, ENGINE, build, digest


def run_case(binary, split, side, index):
    result = subprocess.check_output([str(binary), split, str(side), str(index)])
    data = np.loadtxt(BytesIO(result), delimiter=",")
    assert data.shape == (96, 22) and (data[:, 0] == index).all()
    assert np.array_equal(data[:, 1], np.arange(96)) and np.isfinite(data).all()
    return data[:, 2:]


def sources():
    return {str(p.relative_to(HERE.parents[3])): digest(p)
            for p in [*ENGINE, HERE/"growing.cpp", HERE/"r1-design.json"]}


def read(split):
    name = HERE/f"r1-{split}.npz"
    with np.load(name, allow_pickle=False) as f:
        assert json.loads(str(f["source_hashes"])) == sources()
        frames=f["frames"]
    assert frames.shape == (2, 32 if split=="train" else 96, 96, 20)
    return frames.mean(axis=2)


def train():
    coefs = {}
    for side, raw in zip((4,6), read("train")):
        j=raw[:,:5]
        cov=np.cov(j,rowvar=False)
        fitted=np.linalg.solve(cov+.04*np.diag(np.diag(cov)),j.mean(axis=0))
        integer=np.rint(256*fitted/np.abs(fitted).sum()).astype(int)
        assert abs(integer).sum()>0
        coefs[str(side)]=integer.tolist()
    return dict(training=digest(HERE/"r1-train.npz"),by_side=coefs)


def report():
    rulers=json.loads((HERE/"r1-rulers.json").read_text())
    assert train()==rulers
    out={}
    beta=2.299188
    critical=float(t.isf(.005,95))
    for side,raw in zip((4,6),read("keep")):
        integer=rulers["by_side"][str(side)]
        w=np.array(integer)/np.abs(integer).sum()
        a,b=np.triu_indices(5)
        g=w[a]*w[b]*np.where(a==b,1.,2.)
        j=raw[:,:5]@w
        cost=raw[:,5:]@g
        assert min(cost)>0
        bound=6+2*np.abs(w)@np.arange(5)+12*beta
        amp=(.43**33+.43**36)*np.array([side**3*(6+4/64)*bound/2,bound**2/2])+1e-9
        sj=j.std(ddof=1)/sqrt(len(j));sc=cost.std(ddof=1)/sqrt(len(cost))
        lo=j.mean()-critical*sj-amp[0];hi=cost.mean()+critical*sc+amp[1]
        out[str(side)]=dict(integer=integer,mean_J=j.mean(),se_J=sj,lower_J=lo,
            mean_cost=cost.mean(),upper_cost=hi,thermal_fp_padding=amp.tolist(),
            Bx_lower=max(0.,lo)**2/hi, held_word_response_means=raw[:,:5].mean(axis=0).tolist())
    return dict(train=rulers["training"],keep=digest(HERE/"r1-keep.npz"),critical=critical,boxes=out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["train","keep","fit","report","cold","fixture"])
    p.add_argument("--jobs",type=int,default=12)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if args.mode in ("fit","report"):
        output=json.dumps(train() if args.mode=="fit" else report(),indent=2)+"\n"
        if args.out:args.out.write_text(output)
        else:print(output,end="")
        return
    with TemporaryDirectory() as tmp:
        if args.mode=="fixture":
            binary=build(Path(tmp),HERE/"growing_fixture.cpp")
            subprocess.run([str(binary)],check=True)
            return
        binary=build(Path(tmp),HERE/"growing.cpp")
        if args.mode=="cold":
            for split,box,idx in [("train",0,31),("keep",1,94)]:
                with np.load(HERE/f"r1-{split}.npz",allow_pickle=False) as f:
                    result=run_case(binary,split,(4,6)[box],idx)
                    assert np.array_equal(result,f["frames"][box,idx])
            print("Cold replay matched 3,840 growing-ruler frame entries.")
            return
        if args.mode=="keep":
            assert train()==json.loads((HERE/"r1-rulers.json").read_text())
        split=args.mode
        n=32 if split=="train" else 96
        jobs=[(side,i) for i in range(n) for side in (4,6)]
        data=np.empty((2,n,96,20))
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for (side,i),r in zip(jobs,pool.map(lambda job:run_case(binary,split,*job),jobs)):
                data[(4,6).index(side),i]=r
        archive=args.out or HERE/f"r1-{split}.npz"
        np.savez_compressed(archive,frames=data,source_hashes=json.dumps(sources(),sort_keys=True))
        print(archive,digest(archive))


if __name__=="__main__":
    main()
