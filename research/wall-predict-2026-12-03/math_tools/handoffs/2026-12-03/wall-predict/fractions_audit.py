"""Separate paired W-cA1 rows, retaining both inner streams on the same cuts."""
from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
import numpy as np
from axes import HERE, FILES, sha256, paired, stat

REF = "reflected-fourth/refresh.npz"
EXTRA = "6dc7da21b090a3d3f48b1848c2d7cb34558405b2ed1646856bcc315db0de8cbf"


def load(root,filename):
    p = root/filename
    assert sha256(p.read_bytes()).hexdigest() == (EXTRA if filename==REF else FILES[filename])
    with np.load(p,allow_pickle=False) as z:
        return z["frames"]


def reduce(root):
    x = load(root,"reflected-fourth/moments.npz")
    new = load(root,REF)
    ref = load(root,"joint-field/bridge-validation.npz")
    assert new.shape == (2,48,64,35) and (new[...,0]==new[...,11]).all()
    assert (new[...,0]==new[...,22]).all()
    assert np.array_equal(x[...,:16],ref[:,:,:,0])
    return np.stack((x[...,26],ref[...,1,15],x[...,15],x[...,55],new[...,33],
                     x[...,56],new[...,34]),-1).mean(axis=2)


def table(data):
    out = {}
    for j,(L,N,p,r,c) in enumerate(((4,8,".583473007",".420","1.88"),(6,6,".675653956",".256",".82"))):
        p,r,c = Q(p),Q(r),Q(c)
        assert (1+r*r)/(1+r)**2<p and r**7<(c/4)**N
        A,base,raw,u,v,u_alt,v_alt = data[j].T
        z = dict(A1=stat(A),first_minus_second=stat(u-v),alt_first_minus_second=stat(u_alt-v_alt),
                 fraction_margins=[str(p-(1+r*r)/(1+r)**2),str((c/4)**N-r**7)],tests={})
        for name,w in (("original",base),("raw",raw),("inner_1",u),("inner_2",v)):
            vals = {}
            for label,k in (("quarter",c),("half",c/2)):
                coeff = float(k)
                vals[label] = dict(coefficient=str(k),gap=stat(w-coeff*A),
                                   cost=paired(np.stack((w,A),1),np.array([1.,-coeff])))
            z["tests"][name]=vals
        out[str(L)] = z
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--sources",type=Path)
    ap.add_argument("--create",action="store_true")
    opt=ap.parse_args()
    file=HERE/"contrast_chains.npz"
    if opt.sources:
        x=reduce(opt.sources)
        if opt.create:
            with file.open("xb") as f:
                np.savez_compressed(f,data=x)
    else:
        assert not opt.create
    with np.load(file,allow_pickle=False) as z:
        data=z["data"]
    if opt.sources:
        assert np.array_equal(data,x)
    with np.load(HERE/"axis_chains.npz",allow_pickle=False) as z:
        assert abs(data[:,:,1]-z["W"]).max()<1e-17
    print(json.dumps(table(data),indent=2,allow_nan=False))
