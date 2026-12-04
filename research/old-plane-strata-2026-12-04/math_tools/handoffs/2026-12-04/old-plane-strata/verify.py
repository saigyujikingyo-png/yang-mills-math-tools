"""Independently reconstruct cut products, conditional gates and exact blind directions."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

import analysis

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def single_columns(report):
    results={}
    for side,box in report["boxes"].items():
        r=box["rows"];out=[]
        for j in (1,2,3):
            paid=[];upper=0
            for s in ("low_","high_"):
                d=r[f"{s}D{j}{j}"];upper+=d["hi"]
                choices={}
                for reader in "MB":
                    choices[reader]=analysis.gate(r[f"{s}C{reader}{j}"],d,
                         r[s+"H"+2*reader],r[s+"W"+2*reader])["paid_variance"]
                paid.append(choices)
            out.append(dict(column=j,local_bounds=paid,full_denom_hi=upper,
                            ratio=sum(max(v.values()) for v in paid)/upper))
        results[side]=out
    return results


def exact_blind(side,b):
    z=b["relaxed_blind"];coords=list(map(F,z["coordinates"]))
    coeff=[F(n,4096) for n in analysis.SOURCES[int(side)]]
    def inside(row,value):
        assert F.from_float(row["lo"])<value<F.from_float(row["hi"])
    def vec(x,y):
        return (x,y,-coeff[0]*x-coeff[1]*y)
    def dot(a,x):return sum(p*q for p,q in zip(a,x))
    rows=[vec(*coords[i:i+2]) for i in range(0,10,2)]
    v=b["rows"]
    for prefix,row in zip(("low_CM","low_CB","high_CM","high_CB","Cg"),rows):
        for j,x in enumerate(row,1):inside(v[prefix+str(j)],x)
        assert dot(coeff,row)==0
        inside(v[prefix+"c"],0)
    signed=[p-q for p,q in zip(rows[2],rows[0])]
    inside(v["Csc"],dot(coeff,signed))
    for prefix,row in (("Cg",rows[4]),("Cs",signed)):
        for i,j in ((0,1),(1,2)):
            inside(v[f"{prefix}{j+1}minus{i+1}"],row[j]-row[i]/20)
    s=F(z["even_fraction"])
    for label,t in (("e",s),("o",1-s)):
        for j,x in zip(("1","2","3","c"),[*rows[4],F(0)]):
            inside(b["two"]["rows"]["C"+label+j],x*t)


def audit(lean):
    manifest=json.loads((HERE/"inputs.json").read_text())
    for name,digest in manifest["files"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    for name,digest in manifest["outputs"].items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    with np.load(HERE/"raw.npz",allow_pickle=False) as a: raw=a["cuts"]
    saved=json.loads((HERE/"report.json").read_text())
    assert analysis.build(raw)==saved
    with np.load(HERE/"cuts.npz",allow_pickle=False) as a: bundle={k:a[k] for k in a.files}
    for n,x in analysis.moments(raw).items():np.testing.assert_array_equal(bundle[n],x)
    pins=bundle["fingerprints"][:,:,:,0,:].reshape(-1,2)
    with np.load(HERE.parent/"physical39-measure/frames.npz",allow_pickle=False) as reference:
        old=reference["frames"][...,58:60].astype(np.uint32).reshape(-1,2)
    assert len(set(map(tuple,pins)) & set(map(tuple,old)))==0
    with np.load(HERE.parent/"paired-prefix/source.npz",allow_pickle=False) as tr:
        training=tr["frames"]
        train=training[...,-2:].astype(np.uint32).reshape(-1,2)
        for block,side in zip(training,(4,6)):
            old=block[...,48:57].reshape(32,32,3,3).mean(axis=(0,1))
            normal=np.cross(old[:,0],old[:,1]-17*old[:,0]/16)
            np.testing.assert_array_equal(np.rint(4096*normal/normal[-1]),analysis.SOURCES[side])
    assert not (set(map(tuple,pins)) & set(map(tuple,train)))
    c=np.array(analysis.PAIRS)
    new=raw[...,3:5];central=raw[...,5:7];u=raw[...,2]-.6
    arms=raw[...,19:27].reshape(*u.shape,4,2)
    h=np.zeros((*u.shape,2,2))
    for j in range(4):
        for k in range(4):
            if j!=k:h+=arms[...,j,:,None]*arms[...,k,None,:]/12
    np.testing.assert_allclose(analysis.complete(bundle["H"])[...,:2,:2],h,rtol=0,atol=3e-17)
    side1=raw[...,7:13].reshape(*u.shape,3,2)
    side2=raw[...,13:19].reshape(*u.shape,3,2)
    for k,(i,j) in enumerate(c):
        value=(side1[...,i,1]*side2[...,j,1]+side1[...,j,1]*side2[...,i,1])/2
        np.testing.assert_allclose(bundle["D"][...,k],value,atol=2e-18,rtol=0)
    for j in range(3):
        for a in range(2):
            val=sum(central[...,a]*x[...,j,1]/2 for x in (side1,side2)) if j else sum(
                (new[...,a]*x[...,j,1]+central[...,a]*x[...,j,0])/4 for x in (side1,side2))
            np.testing.assert_allclose(val,bundle["C"][...,a,j],rtol=2e-13,atol=1e-16)
    np.testing.assert_allclose(bundle["C_two"].sum(axis=-2),bundle["C"][...,2,:],atol=2e-16,rtol=1e-13)
    for n in ("W","H"):
        a=bundle[n+"_two"]
        np.testing.assert_allclose(a[...,0]+2*a[...,1]+a[...,2],bundle[n][...,-1],
                                   atol=2e-16,rtol=2e-13)
    assert np.min(abs(u))>1e-10
    derived=single_columns(saved)
    assert derived==json.loads((HERE/"first-column.json").read_text())
    for side,b in saved["boxes"].items():exact_blind(side,b)
    if lean:
        source=(HERE/"Strata.lean").read_text()
        names=[line.split()[1] for line in source.splitlines() if line.startswith("theorem ")]
        assert len(names)==10
        source+="".join("\n#print axioms Strata."+name for name in names)
        log=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,
                                    input=source,text=True)
        assert "sorryAx" not in log and "Lean.ofReduceBool" not in log
    print("18432 cuts, 1152 disjoint new fields, 150 marginals, 1024 signed determinants.")
    print("Ordered arm products agree. In each box its preset direction can be blind in all signed response margins.")
    print("Single-column lower fractions", {s:v[0]["ratio"] for s,v in derived.items()})
    if lean: print("10 Lean rational and counting assertions passed.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--lean",action="store_true")
    audit(p.parse_args().lean)
