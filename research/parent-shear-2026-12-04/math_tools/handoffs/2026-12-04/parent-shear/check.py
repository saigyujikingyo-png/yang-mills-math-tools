"""Recompute the two mother boxes, independent repeat, old price, and analytic reference cases."""
import argparse
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import re
from subprocess import check_output
from tempfile import TemporaryDirectory

os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np

import audit
import controls
import maxwell_parent
import measure
import replay

HERE = Path(__file__).resolve().parent
PINS = {"DESIGN.md":"3f7bf9d77e51642d75be0ca2d46afe07fda3394adf2a43f130ec91ba7c082108",
        "CONFIRM.md":"6b7c1df4c611ac47635552c7778b754f15362992459dc41d44a52de69a42f409"}
ARRAYS = {"parent":"2cb05ec329e2576ba9c36acf15242b346baa7fc703dd8101fddb30f5181d452c",
          "price":"f8e48c5dd6edeb420cfde4a766f97279ac7e6ccba21352e9021f706f4326bbc6",
          "confirm":"68c971acdf5520dac0ec070b8bb024393927d5925c025367f1133ef2f9ec890f"}


def same(actual,expected,path=""):
    if isinstance(expected,dict):
        assert actual.keys()==expected.keys(), path
        for k in expected:
            same(actual[k],expected[k],path+"/"+k)
    elif isinstance(expected,list):
        assert len(actual)==len(expected),path
        for n,(a,b) in enumerate(zip(actual,expected,strict=True)):
            same(a,b,path+"/"+str(n))
    elif isinstance(expected,float):
        assert isclose(actual,expected,rel_tol=2e-11,abs_tol=1e-16),(path,actual,expected)
    else:
        assert actual==expected,(path,actual,expected)


def results():
    data=measure.report()
    return {"measurement":data,"matrix_recheck":audit.compare(data),
            "lattice_maxwell":maxwell_parent.certificate(),"controls":controls.report()}


def lean():
    code=(HERE/"ParentShear.lean").read_text()
    names=re.findall(r"^theorem (\w+)",code,re.M)
    assert len(names)==13
    program=code+"".join("\n#print axioms ParentShear."+term for term in names)
    log=check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,input=program,text=True)
    assert "sorryAx" not in log and "Lean.ofReduceBool" not in log
    return len(names)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",action="store_true")
    parser.add_argument("--anchor",action="store_true")
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--spot",action="store_true")
    mode.add_argument("--replay",action="store_true")
    parser.add_argument("--jobs",type=int,default=2)
    opts=parser.parse_args()
    assert opts.jobs>=1
    upstream=json.loads((HERE/"inputs.json").read_text())
    for path,digest in upstream.items():
        assert sha256((HERE.parents[3]/path).read_bytes()).hexdigest()==digest,path
    for name,digest in PINS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    identifiers=set()
    for mode,digest in ARRAYS.items():
        with np.load(HERE/(mode+".npz"),allow_pickle=False) as file:
            frames=file["frames"]
        assert sha256(frames.tobytes()).hexdigest()==digest
        tags=frames[:,:, :,0,6:8] if mode=="price" else frames[...,32:34]
        keys={tuple(row) for row in tags.reshape(-1,2)}
        assert len(keys)==int(np.prod(frames.shape[:3])) and identifiers.isdisjoint(keys)
        identifiers.update(keys)
    assert len(identifiers)==4608
    r=results()
    same(r,json.loads((HERE/"report.json").read_text()))
    m=r["measurement"]
    assert m["parent"]["boxes"]["4"]["witness"]["eta"]==0
    assert m["confirm"]["boxes"]["4"]["witness"]["eta"]>.0000603699
    assert m["parent"]["boxes"]["6"]["witness"]["eta"]>.0000523442
    assert all(v["result"]=="undecided" for v in m["price"]["verdict"])
    assert r["lattice_maxwell"]["rounded_down_millionths"]==1820
    summary={"frames":len(identifiers),"chains":160,"inputs":len(upstream),
             "lean":lean() if opts.lean else 0,"physical_wilson":False,
             "mother_lower":[m["confirm"]["boxes"]["4"]["witness"]["eta"],
                             m["parent"]["boxes"]["6"]["witness"]["eta"]],
             "price":m["price"]["H"],"independent":r["matrix_recheck"]}
    if opts.spot or opts.replay or opts.anchor:
        with TemporaryDirectory(prefix="parent-shear-cold-") as tmp:
            folder=Path(tmp)
            if opts.anchor:
                save=folder/"anchor";save.mkdir()
                summary["upstream_anchor"]=audit.anchor(save)
            if opts.spot or opts.replay:
                summary["seeds"]={}
                for kind in ARRAYS:
                    save=folder/kind;save.mkdir()
                    summary["seeds"][kind]=replay.replay(save,kind,opts.jobs,spot=opts.spot)
    print(json.dumps(summary))


if __name__=="__main__":
    main()
