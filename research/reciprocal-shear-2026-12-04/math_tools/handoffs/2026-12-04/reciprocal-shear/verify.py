"""Replay bounds, scalar formal checks and the signed two-box data."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from math import isclose
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import numpy as np

import algebra
import cap
import measure
import rows

HERE = Path(__file__).resolve().parent
FRAMES = HERE/"frames.npz"
FRAMES_SHA = "95176c0992c5fd3f52b5a22a41eac81386ab6dd80cc87c1968df81598f5c2352"


def cap_tests():
    count=0
    for n in (8,12,16,24):
        for j in range(2,n//4+1):
            for s in (F(1,10),F(2,3),F(3,4),F(31,32)):
                x=algebra.folded(s,n,2)
                budgets={i:algebra.folded(s,n,2*i)/(1-x)*(1 if i==j else 2)
                         for i in range(2,n//4+1)}
                result=cap.sharp_cap(n,F(1),budgets,24)
                for key,val in [("extremizing_s",s),("W0",1/(1-x)),("W2",x/(1-x))]:
                    lo,hi=result[key]
                    assert lo<=val<=hi
                count+=1
    assert cap.sharp_cap(10,F(0),{2:F(2)})["W0"]==(2,2)
    assert cap.sharp_cap(10,F(2),{2:F(0)})["W2"]==(0,0)
    assert cap.sharp_cap(12,F(1),{3:F(5971968,6926689)})["W2"]==(F(10381968,6926689),)*2
    return count+3


def compare(new,old):
    if isinstance(new,dict):
        assert new.keys()==old.keys()
        for k,x in new.items():
            compare(x,old[k])
    elif isinstance(new,list):
        assert len(new)==len(old)
        for x,y in zip(new,old):
            compare(x,y)
    elif isinstance(new,float):
        assert isclose(new,old,rel_tol=5e-12,abs_tol=1e-20),(new,old)
    else:
        assert new==old,(new,old)


def main(args):
    assert sha256(FRAMES.read_bytes()).hexdigest()==FRAMES_SHA
    with ZipFile(BytesIO(measure.parent_bytes())) as archive:
        names=archive.namelist()
        assert len(names)==len(set(names))==61 and archive.testzip() is None
        assert all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts for n in names)
        with np.load(BytesIO(archive.read(measure.MEASURE+"frames.npz")),allow_pickle=False) as old:
            with np.load(FRAMES,allow_pickle=False) as ext:
                for side in (4,6):
                    prior=old[f"L{side}_N48"][:8]
                    assert ext[f"L{side}"][:,:,:prior.shape[2]].tobytes()==prior.tobytes()
        if args.upstream:
            with tempfile.TemporaryDirectory() as tmp:
                archive.extractall(tmp)
                subprocess.run([sys.executable,"-B","replay-all.py"],cwd=tmp,check=True)
    report={"exact":algebra.exact_checks(),"cap_fixtures":cap_tests(),"thermal":rows.calculate(FRAMES)}
    target=HERE/"report.json"
    if args.record:
        with target.open("x") as f:
            json.dump(report,f,indent=2,allow_nan=False)
            f.write("\n")
    else:
        compare(report,json.loads(target.read_text()))
    if args.lean:
        code=(HERE/"Reciprocal.lean").read_text()
        names=[s.split()[1] for s in code.splitlines() if s.startswith("theorem ")]
        assert len(names)==15
        text=code+"".join("\n#print axioms Reciprocal."+n for n in names)
        log=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,text=True,input=text)
        assert "sorryAx" not in log and "Lean.ofReduceBool" not in log
    if args.seeds:
        measure.reproduce(FRAMES,args.jobs)
    print("Verified central two-edge variance, reciprocal filters, folded extents and twelve signed two-box rows.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--upstream",action="store_true",help="replay the pinned round-43 reports")
    p.add_argument("--lean",action="store_true",help="check 15 rational identities")
    p.add_argument("--seeds",action="store_true",help="rerun all 16 archived chains and compare the extended frames")
    p.add_argument("--jobs",type=int,choices=range(1,9),default=4)
    p.add_argument("--record",action="store_true",help="create a missing report once")
    main(p.parse_args())
