"""Rebuild the signed three-box tables, verify exact controls, and optionally replay the original paths."""
import argparse
from copy import deepcopy
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import numpy as np

import audit
import measure
import rescan
import rows

HERE = Path(__file__).resolve().parent
INPUTS = {
    "design.json": measure.PLAN_PIN,
    "four-step-design.json": measure.FOUR_PIN,
    "frames.npz": "f37152703b2b5cfef2f7668b1237859f91b7b5ced3c4a0bfe073bfa0bbbb83f2",
    "four-step-frames.npz":"dc3693cfe92aced1d83441aad144039adb778b3c50733bde8f806944b2f3b0fc",
    "rescan.npz":"5249e9693d03b8d8ea378a0e2fe1c41a0712014d5eed6ff05a336feaa7f50f72",
    "diagnostic-design.json":"3c71724058cc212ec63e9aa3e3e52a51726607abb7406fa509ed5f89c1c10596",
    "../physical38-audit/WILSON.md": "8a3ec96ff5d6b38bc6226d7eaf8eea65c31df65ac669cf90948b4107dfcb3f6d",
    "../strip45/wilson-inputs.zip": measure.ENGINE_PIN,
    "../endpoint-sewing.zip": "f158702351160f454a08eac2288ccff1a5806d4e0d5eb5aafb83fb7c9e6c1b0f"
}


def check_upstream(replay):
    with ZipFile(HERE.parent/"endpoint-sewing.zip") as z:
        entries = z.namelist()
        assert len(entries)==len(set(entries))==59 and z.testzip() is None
        assert all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts for n in entries)
        source = "math_tools/handoffs/2026-12-04/strip45/wilson-inputs.zip"
        assert z.read(source)==measure.ENGINE.read_bytes()
        if replay:
            with tempfile.TemporaryDirectory() as tmp:
                z.extractall(tmp)
                subprocess.run([sys.executable,"-B","replay-all.py"],cwd=tmp,check=True)


def compare(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x: compare(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y): compare(a,b)
    elif isinstance(x,float):
        assert isclose(x,y,rel_tol=7.e-12,abs_tol=3.e-20),(x,y)
    else:
        assert x==y,(x,y)


def result():
    for name,pin in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==pin,name
    all_ids,summary=[],{"rational":audit.run(),"cohorts":{}}
    for h,path in [(1,"frames.npz"),(4,"four-step-frames.npz")]:
        with np.load(HERE/path,allow_pickle=False) as source:
            data=source["frames"]
            assert data.shape==(3,16,16,28) and data.dtype.str=="<f8"
            all_ids.append(data[:,:,:,:2].reshape(-1,2).copy())
            data_hash=sha256(data.tobytes()).hexdigest()
        table=rows.study(HERE/path,h)
        summary["cohorts"][str(h)]={"array_sha256":data_hash,"boxes":table}
    assert len(np.unique(np.concatenate(all_ids),axis=0))==1536
    summary["same_parent_diagnostic"]=rescan.study(HERE/"rescan.npz")
    # Secondary intersection, using the directly identified historical A cap only
    # for the identical four-site one-step winding source and its vacuum event.
    case=summary["cohorts"]["1"]["boxes"]["4"]["winding"]["vacuum_chains"]
    margins=deepcopy(case["margins"])
    margins["A"]["interval"][1]=min(margins["A"]["interval"][1],5.516e-6)
    fused=rows.enclose(margins,4,False,True,1)
    delta=fused["half96_heat_allowance"]
    reserve=.000020-delta
    summary["four_winding_h1_with_old_source_cap"]={
        "risk_union_upper":.052, "old_norm_sq_cap":5.516e-6,
        "near_nonadditive_cross":fused["true_nonadditive_cross"],
        "far_signed_fee":fused["half96_fee"],"absolute_old_only_reserve":reserve,
        "sufficient_old_source_rms_for_this_upper_on_old_g":reserve/sqrt(margins["old_gg"]["interval"][1])}
    return summary


def check_lean():
    code=(HERE/"LocalEndpointCross.lean").read_text()
    names=[s.split()[1] for s in code.splitlines() if s.startswith("theorem ")]
    assert len(names)==14
    code+="".join("\n#print axioms LocalEndpointCross."+n for n in names)
    log=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],input=code,text=True,cwd=HERE)
    assert "sorryAx" not in log and "Lean.ofReduceBool" not in log


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",action="store_true",help="create the result JSON once")
    p.add_argument("--lean",action="store_true")
    p.add_argument("--upstream",action="store_true")
    p.add_argument("--seeds",action="store_true",help="rebuild all 96 chains from both cohorts")
    p.add_argument("--jobs",type=int,choices=range(1,25),default=8)
    a=p.parse_args()
    check_upstream(a.upstream)
    data=result()
    target=HERE/"report.json"
    if a.record:
        with target.open("x") as dest:
            json.dump(data,dest,indent=2,allow_nan=False)
            dest.write("\n")
    else: compare(data,json.loads(target.read_text()))
    if a.lean: check_lean()
    if a.seeds:
        for h in [1,4]:
            with tempfile.TemporaryDirectory() as tmp:
                subprocess.run([sys.executable,"-B",str(HERE/"measure.py"),str(Path(tmp)/"run"),
                                "--step",str(h),"--jobs",str(a.jobs)],check=True)
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable,"-B",str(HERE/"rescan.py"),str(Path(tmp)/"run"),
                            "--jobs",str(min(a.jobs,16))],check=True)
    print("Verified both frozen designs, 1536 frames, 972 rational signed enclosures, 36 old-plane cones and the axial Maxwell table.")
