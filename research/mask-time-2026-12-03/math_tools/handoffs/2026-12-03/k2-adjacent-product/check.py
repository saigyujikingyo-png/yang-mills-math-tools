"""Default read-only verification. Optional C++ builds use temporary directories."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import numpy as np
from sample import HERE,ROOT,DESIGN,lock,load,sample


def same(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for key in a:same(a[key],b[key])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):same(x,y)
    elif isinstance(a,str):assert a==b
    else:assert math.isclose(a,b,abs_tol=1e-11,rel_tol=1e-9),(a,b)


def lean():
    src=(HERE/"Product.lean").read_text()
    names=re.findall(r"^theorem (\w+)",src,re.M)
    assert len(names)==15
    src+="".join("\n#print axioms AdjacentProduct."+s for s in names)+"\n"
    p=subprocess.run(["lean","--stdin"],text=True,input=src,capture_output=True)
    assert p.returncode==0 and "sorryAx" not in p.stdout+p.stderr,p.stdout+p.stderr
    assert all("AdjacentProduct."+s in p.stdout for s in names)
    print("15 Lean arithmetic lemmas, no sorryAx")


def main():
    assert __debug__
    parser=argparse.ArgumentParser()
    for flag in ("lean","fixture","replay"):parser.add_argument("--"+flag,action="store_true")
    parser.add_argument("--jobs",type=int,default=4)
    args=parser.parse_args()
    assert args.jobs>0
    lines=(HERE/"inputs.sha256").read_text().splitlines()
    for line in lines:
        h,s=line.split("  ",1)
        assert sha256((ROOT/s).read_bytes()).hexdigest()==h,s
    print(len(lines),"input hashes checked")
    card=json.loads((HERE/"card.json").read_text())
    for s in card["notes"]+card["code"]:assert (ROOT/s).is_file(),s
    frozen=json.loads((HERE/"frozen.json").read_text())
    assert lock()==frozen and frozen["coefficients_over_1048576"]==[-1111629,-138648,1048576]
    assert load("pilot").size+load("validation").size==509184
    old=json.loads((HERE.parent/"k2-rectangle-mask"/"design.json").read_text())
    # The published lock uses the old pilot only. No held-out stream is shared.
    prev=old["keep"]
    d=DESIGN["validation"]
    for field,step in (("outer",1000003),("inner",1000000000)):
        low=d[field]
        end=prev[field]+step*prev["chains"]
        assert low>=end or low+step*d["chains"]<=prev[field]
    print("old 16896 pilot values match, new outer and inner seed ranges disjoint")
    import controls,inference,tangent,wide
    controls.run()
    r=inference.report()
    same(json.loads((HERE/"report.json").read_text()),r)
    same(json.loads((HERE/"tangent.json").read_text()),tangent.report())
    same(json.loads((HERE/"wide.json").read_text()),wide.report())
    y=r["working"]
    assert y["D_lower"]==0 and y["population_orthogonal"]["G_residual"][0]>2.98
    print("frozen j",y["response"],"cost",y["cost"],"D lower",y["D_lower"])
    print("population squared projection increment",y["population_orthogonal"]["increment_to_unmasked_central_squared_projection"])
    print("wall-dependent rectangular floor, retrospective",wide.report())
    if args.lean:lean()
    if args.fixture:
        import fixture
        fixture.run()
    if args.replay:
        for part in ("pilot","validation"):sample(part,args.jobs)
    if args.fixture or args.replay:
        tangent.run(args.jobs,replay=args.replay,fixtures=args.fixture)
        wide.run(args.jobs,replay=args.replay,fixtures=args.fixture)
    print("OK")


if __name__=="__main__":main()
