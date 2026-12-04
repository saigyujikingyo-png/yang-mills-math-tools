"""Extend the earlier rational tables and test the new signed bounds on the identical wave."""
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
WAVE=(F(1,256),-F(11,64),F(1))


def previous():
    folder=HERE.parent/"stratified-audit"
    sys.path.insert(0,str(folder))
    try:
        spec=importlib.util.spec_from_file_location("previous_extended",(folder/"extended.py"))
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    archive=json.loads((folder/"extended.json").read_text())
    history=mod.upstream()
    sources=history.sources()
    inputs=[json.loads(p.read_bytes())["boxes"] for p in mod.joint.FILES]
    for p in set(mod.joint.FILES)|set(history.FILES):
        assert sha256(p.read_bytes()).hexdigest()==archive["inputs_sha256"][str(p.relative_to(HERE.parent))]
    return mod,archive,history,sources,inputs


def certify(report):
    mod,old,history,sources,inputs=previous()
    result={}
    for side in (4,6):
        old_forms=mod.build(side,history,sources,inputs)
        last=old["volumes"][str(side)]
        coords=list(map(F,last["first_two_columns"]))
        assert mod.verify(old_forms,coords)[0]==F(last["absolute_slack"])
        r=report["boxes"][str(side)]["rows"]
        def triple(v):return [*v,-sum(a*b for a,b in zip(WAVE,v))]
        rows={"B":triple(coords[:2]),"M":triple(coords[2:4]),
              "G":triple([F(round(r["CG"+str(j)]["mean"]*1e12),10**12) for j in (1,2)])}
        rows["Q"]=[m+g for m,g in zip(rows["M"],rows["G"])]
        checks={}
        for w in "MBG":
            for j,x in enumerate(rows[w],1):checks[f"C{w}{j}"]=x
            x=sum(a*b for a,b in zip(WAVE,rows[w]));assert x==0
            checks[f"C{w}s"]=checks[f"L{w}s"]=x
        checks["CQs"]=sum(a*b for a,b in zip(WAVE,rows["Q"]))
        assert len(checks)==16
        slacks=[]
        for name,x in checks.items():
            lo,hi=(F.from_float(r[name][k]) for k in ("lo","hi"))
            assert lo<x<hi,(side,name,x,lo,hi)
            slacks.append(min(x-lo,hi-x)/(hi-lo))
        assert rows["B"][0]*rows["M"][1]-rows["B"][1]*rows["M"][0]!=0
        result[str(side)]=dict(original=last["distinct_signed_margins"],additional=len(checks),
                               unchanged_original=True,folded_minus_M=list(map(str,rows["G"])),
                               folded=list(map(str,rows["Q"])),minimum_new_relative_slack=float(min(slacks)))
    return result


if __name__=="__main__":print(json.dumps(certify(json.loads((HERE/"report.json").read_text())),indent=2))
